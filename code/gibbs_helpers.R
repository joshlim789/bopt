# gibbs_helpers.R
# -------------------------------------------------------
# Helper functions for the BART data-augmentation Gibbs
# sampler described in gibbs_derivation.pdf.
#
# Three self-contained blocks mirror the three parts of
# the algorithm:
#   Part 1  -- BART sweep  (via dbarts)
#   Part 2  -- OMIT step   (sharpened treatment imputation)
#   Part 3  -- Probit step (Albert-Chib z draw + beta draw)
#
# Plus initialisation and CATE accumulation utilities.
# -------------------------------------------------------

library(dbarts)      # BART chain continuation
library(truncnorm)   # truncated normal draws
library(MASS)        # mvrnorm for beta draw


# ============================================================
# INITIALISATION HELPER: OMIT:BART SHARPENED INIT
# ============================================================

#' Compute a sharpened initial treatment vector using OMIT:BART.
#'
#' Fits separate BART models on CC treated / control units, computes the
#' OMIT sharpened probability q_hat, and draws one complete W vector.
#' Pass the result as W_init to gibbs_init() to avoid the degenerate
#' cold-start trap that causes rogue replicates.
#'
#' @param X_train  n x p training covariates
#' @param Y_train  n training outcomes
#' @param W_train  n treatment vector with NAs for missing units
#' @param n_draws  posterior draws for each BART fit (default 400)
#' @param n_skip   BART burn-in sweeps (default 100)
#' @param n_trees  number of trees (default 200)
#' @return complete W vector (no NAs); missing units drawn from q_hat
omit_bart_init <- function(X_train, Y_train, W_train,
                            n_draws = 400L, n_skip = 100L, n_trees = 200L) {
  obs_idx  <- which(!is.na(W_train))
  miss_idx <- which(is.na(W_train))
  if (length(miss_idx) == 0) return(W_train)

  X_cc <- X_train[obs_idx, , drop = FALSE]
  Y_cc <- Y_train[obs_idx]
  W_cc <- W_train[obs_idx]

  # Probit propensity on complete cases
  ps_fit <- glm(W ~ ., data = data.frame(W = W_cc, X_cc),
                family = binomial(link = "probit"))
  e_hat  <- predict(ps_fit, newdata = data.frame(X_train), type = "response")

  # Separate BART fits on treated and control CC units
  idx1 <- W_cc == 1;  idx0 <- W_cc == 0
  b1 <- dbarts::bart(x.train = X_cc[idx1, , drop = FALSE], y.train = Y_cc[idx1],
                     x.test  = X_train,
                     ndpost  = as.integer(n_draws), nskip = as.integer(n_skip),
                     ntree   = as.integer(n_trees), verbose = FALSE)
  b0 <- dbarts::bart(x.train = X_cc[idx0, , drop = FALSE], y.train = Y_cc[idx0],
                     x.test  = X_train,
                     ndpost  = as.integer(n_draws), nskip = as.integer(n_skip),
                     ntree   = as.integer(n_trees), verbose = FALSE)

  mu1       <- colMeans(b1$yhat.test)
  mu0       <- colMeans(b0$yhat.test)
  sigma_hat <- mean(c(b1$sigma, b0$sigma))

  # Sharpened OMIT probability
  q1    <- e_hat       * dnorm(Y_train, mu1, sigma_hat)
  q0    <- (1 - e_hat) * dnorm(Y_train, mu0, sigma_hat)
  denom <- q1 + q0
  q_hat <- ifelse(denom < .Machine$double.eps, e_hat, q1 / denom)

  # Clip q_hat to (0.05, 0.95) for initialisation only.
  # This prevents a degenerate t_star draw (all 0s or all 1s for a unit)
  # that would lock the chain before it starts.  The main Gibbs loop
  # runs omit_step() unclipped, so this has no effect on posterior draws.
  q_hat <- pmin(pmax(q_hat, 0.05), 0.95)

  # Draw one complete W from sharpened q_hat
  W_init <- W_train
  W_init[miss_idx] <- rbinom(length(miss_idx), 1L, q_hat[miss_idx])
  W_init
}


# ============================================================
# INITIALISATION
# ============================================================

#' Initialise the BART sampler and all chain starting values.
#'
#' @param X_train  n_train x p covariate matrix (training)
#' @param Y_train  n_train outcome vector
#' @param W_train  n_train treatment vector (NAs for missing units)
#' @param n_trees  number of BART trees
#' @param n_burnin number of BART burn-in sweeps
#' @param nu       IG prior shape for sigma^2
#' @param k        leaf prior scaling constant
#' @param Sigma_beta  (p+1) x (p+1) prior covariance for probit beta
#' @param seed     RNG seed
#'
#' @return a named list with:
#'   $sampler   -- initialised dbarts sampler object
#'   $beta      -- initial probit coefficients (p+1 vector)
#'   $z         -- initial latent probit variables (n_train vector)
#'   $t_star    -- initial complete treatment vector (no NAs)
#'   $miss_idx  -- integer indices of missing treatment units
#'   $obs_idx   -- integer indices of observed treatment units
#'   $V_bar     -- pre-computed probit posterior covariance (p+1 x p+1)
#'   $X_probit  -- design matrix with intercept for probit (n x (p+1))
gibbs_init <- function(X_train, Y_train, W_train,
                       n_trees  = 200,
                       n_burnin = 200,
                       nu       = 3,
                       k        = 2,
                       Sigma_beta,
                       seed     = 42,
                       W_init   = NULL) {
  # W_init: optional warm-start treatment vector (no NAs).
  # When supplied, ALL chain parameters are initialised from W_init:
  #   - t_star[miss_idx] = W_init[miss_idx]  (truth for missing units)
  #   - probit beta fit on all n units using W_init
  #   - BART burn-in runs with this warm t_star
  # miss_idx / obs_idx are still derived from W_train (the observed pattern).
  # W_init does NOT affect the Gibbs loop — only initialisation.

  set.seed(seed)
  n      <- nrow(X_train)
  miss_idx <- which(is.na(W_train))
  obs_idx  <- which(!is.na(W_train))

  # ---- Initial treatment and probit fit ----
  if (!is.null(W_init)) {
    # Warm start: initialise from truth.
    # Probit fit on all n units; missing units get their true treatment.
    full_df <- data.frame(W = as.integer(W_init), X_train)
    ps_fit  <- glm(W ~ ., data = full_df, family = binomial(link = "probit"))
    t_star  <- W_train
    t_star[miss_idx] <- as.integer(W_init[miss_idx])
  } else {
    # Cold start: fit probit on complete cases, draw missing from propensity.
    cc_df   <- data.frame(W = W_train[obs_idx], X_train[obs_idx, , drop = FALSE])
    ps_fit  <- glm(W ~ ., data = cc_df, family = binomial(link = "probit"))
    e_hat   <- predict(ps_fit, newdata = data.frame(X_train), type = "response")
    t_star  <- W_train
    t_star[miss_idx] <- rbinom(length(miss_idx), 1, e_hat[miss_idx])
  }
  
  # ---- Probit design matrix (intercept + covariates) ----
  X_probit <- cbind(1, X_train)
  colnames(X_probit)[1] <- "Intercept"
  
  # ---- Initial probit beta from complete-case probit ----
  beta_init <- coef(ps_fit)  # length p+1
  
  # ---- Pre-compute probit posterior covariance V_bar ----
  # V_bar = (Sigma_beta^{-1} + X_probit' X_probit)^{-1}
  # Iteration-invariant since X is fixed; compute once here.
  SigInv <- solve(Sigma_beta)
  V_bar  <- solve(SigInv + crossprod(X_probit))
  
  # ---- Initial z via Albert-Chib draw ----
  z_init <- draw_z(t_star, X_probit, beta_init)
  
  # ---- Predictor matrix for BART: covariates + treatment ----
  # Treatment enters as the last column so we can update it cheaply.
  X_bart <- cbind(X_train, W = as.numeric(t_star))
  
  # ---- Initialise dbarts sampler ----
  # NOTE: dbarts() fits a BART model and returns a mutable sampler object.
  # control settings:
  #   keepTrees = TRUE  -- needed for predict() after each sweep
  #   n.samples = 1     -- we will call run(0, 1) manually each iteration
  bart_control <- dbartsControl(
    n.trees   = n_trees,
    n.chains  = 1L,          # single chain: predict() returns (n x 1) matrix
    n.burn    = 0L,          # we handle burn-in manually
    n.samples = 1L,
    keepTrees = TRUE,
    verbose   = FALSE
  )
  
  sampler <- dbarts(Y_train ~ ., data = data.frame(X_bart),
                    control = bart_control)
  
  # Run burn-in once before the Gibbs loop
  cat(sprintf("Running %d BART burn-in sweeps...\n", n_burnin))
  sampler$run(numBurnIn = n_burnin, numSamples = 0L)
  cat("Burn-in complete.\n")
  
  list(
    sampler   = sampler,
    beta      = beta_init,
    z         = z_init,
    t_star    = t_star,
    miss_idx  = miss_idx,
    obs_idx   = obs_idx,
    V_bar     = V_bar,
    X_probit  = X_probit
  )
}


# ============================================================
# PART 1: BART SWEEP
# ============================================================

#' Perform one BART MCMC sweep and return fitted values + sigma draw.
#'
#' Internally calls sampler$run(0, 1) which does:
#'   - For each tree j: GROW/PRUNE/CHANGE/SWAP proposal (CGM98 probabilities),
#'     MH accept/reject using integrated likelihood, leaf value draw.
#'   - Inverse-Gamma draw for sigma^2.
#'
#' Before calling this, the treatment column in the sampler should already
#' reflect the current t_star (updated via update_bart_treatment() below).
#'
#' @param sampler  dbarts sampler object (modified in place)
#' @return list with:
#'   $mu_hat_1   n_train fitted values under t=1
#'   $mu_hat_0   n_train fitted values under t=0
#'   $sigma      scalar sigma draw
bart_sweep <- function(sampler, X_train) {
  # One MCMC sweep: 0 additional burn-in, 1 posterior draw
  # NOTE: sampler$run() modifies the sampler in place and returns
  # a list with $train (fitted values) and $sigma.
  sweep_out <- sampler$run(numBurnIn = 0L, numSamples = 1L)
  
  sigma_draw <- as.numeric(sweep_out$sigma)
  
  # Counterfactual predictions: set treatment = 1 or 0 for all units.
  # sampler$predict() traverses the current trees without refitting.
  # NOTE: the treatment column is the last column of X_bart.
  n <- nrow(X_train)
  
  X_pred_1 <- data.frame(X_train, W = 1)
  X_pred_0 <- data.frame(X_train, W = 0)
  
  # With n.chains=1 and n.samples=1, predict() returns an (n x 1) matrix.
  # Drop to a vector by taking the single column.
  mu_hat_1 <- as.numeric(sampler$predict(X_pred_1))
  mu_hat_0 <- as.numeric(sampler$predict(X_pred_0))
  
  list(mu_hat_1 = mu_hat_1, mu_hat_0 = mu_hat_0, sigma = sigma_draw)
}

#' Update the treatment column in the dbarts sampler.
#'
#' Called after the OMIT step draws new t_star values so that the
#' next BART sweep sees the current complete data.
#'
#' @param sampler  dbarts sampler object
#' @param t_star   current complete treatment vector (no NAs)
#' @param W_col    column index of treatment in the BART predictor matrix
update_bart_treatment <- function(sampler, t_star, W_col) {
  # NOTE: dbarts setPredictor() signature:
  #   sampler$setPredictor(x = new_values, column = col_index)
  # where column is 1-based index into the predictor matrix.
  sampler$setPredictor(x = as.numeric(t_star), column = W_col)
  invisible(NULL)
}


# ============================================================
# PART 2: OMIT STEP
# ============================================================

#' Compute sharpened imputation probabilities and draw missing treatments.
#'
#' Implements equation (eq:qhat) from gibbs_derivation.pdf:
#'   q_hat_i = phi(r_i1) * Phi(x_i' beta) /
#'             [phi(r_i1) * Phi(x_i' beta) + phi(r_i0) * Phi(-x_i' beta)]
#' where r_it = (y_i - mu_hat(x_i, t)) / sigma.
#'
#' @param Y_train  full training outcome vector
#' @param X_probit probit design matrix (n x p+1, includes intercept)
#' @param mu_hat_1 BART predictions at t=1 (length n)
#' @param mu_hat_0 BART predictions at t=0 (length n)
#' @param sigma    current sigma draw
#' @param beta     current probit coefficient vector
#' @param miss_idx integer indices of missing treatment units
#' @param t_star   current treatment vector (modified in place for missing units)
#'
#' @return updated t_star vector with new draws for missing units
omit_step <- function(Y_train, X_probit, mu_hat_1, mu_hat_0,
                      sigma, beta, miss_idx, t_star) {
  
  if (length(miss_idx) == 0) return(t_star)
  
  y_m  <- Y_train[miss_idx]
  xb_m <- as.numeric(X_probit[miss_idx, , drop = FALSE] %*% beta)
  
  # Gaussian outcome likelihoods at t=1 and t=0
  lik_1 <- dnorm(y_m, mean = mu_hat_1[miss_idx], sd = sigma)
  lik_0 <- dnorm(y_m, mean = mu_hat_0[miss_idx], sd = sigma)
  
  # Probit propensity scores
  p_1   <- pnorm( xb_m)   # P(t* = 1 | x, beta)
  p_0   <- pnorm(-xb_m)   # P(t* = 0 | x, beta)
  
  # Sharpened probability (eq:qhat)
  numer  <- lik_1 * p_1
  denom  <- numer + lik_0 * p_0
  
  # Guard against numerical underflow: if both likelihoods collapse to 0,
  # fall back to the propensity score alone
  denom_zero <- denom < .Machine$double.eps
  q_hat <- ifelse(denom_zero, p_1, numer / denom)
  
  # Draw imputed treatments
  t_star[miss_idx] <- rbinom(length(miss_idx), 1L, q_hat)
  t_star
}


#' Clipped variant of omit_step.
#'
#' Identical to omit_step() but clips q_hat to [eps, 1-eps] before
#' the Bernoulli draw.  This prevents degenerate imputation
#' probabilities that can lock missing units into one treatment arm
#' during early burn-in, causing rogue replicates.
#'
#' Intended to be run as a *separate method* alongside the unclipped
#' version for comparison in the Monte Carlo study.
#'
#' @inheritParams omit_step
#' @param eps  clipping bound (default 0.05)
#' @return updated t_star vector
omit_step_clip <- function(Y_train, X_probit, mu_hat_1, mu_hat_0,
                           sigma, beta, miss_idx, t_star,
                           eps = 0.05) {

  if (length(miss_idx) == 0) return(t_star)

  y_m  <- Y_train[miss_idx]
  xb_m <- as.numeric(X_probit[miss_idx, , drop = FALSE] %*% beta)

  lik_1 <- dnorm(y_m, mean = mu_hat_1[miss_idx], sd = sigma)
  lik_0 <- dnorm(y_m, mean = mu_hat_0[miss_idx], sd = sigma)

  p_1   <- pnorm( xb_m)
  p_0   <- pnorm(-xb_m)

  numer  <- lik_1 * p_1
  denom  <- numer + lik_0 * p_0

  denom_zero <- denom < .Machine$double.eps
  q_hat <- ifelse(denom_zero, p_1, numer / denom)

  # Clip to [eps, 1-eps]
  q_hat <- pmin(pmax(q_hat, eps), 1 - eps)

  t_star[miss_idx] <- rbinom(length(miss_idx), 1L, q_hat)
  t_star
}


# ============================================================
# PART 3: PROBIT STEP (Albert-Chib)
# ============================================================

#' Draw latent probit variables z_i for all units.
#'
#' For units with t_i* = 1: z_i ~ TN(x_i' beta, 1; (0, Inf))
#' For units with t_i* = 0: z_i ~ TN(x_i' beta, 1; (-Inf, 0))
#'
#' Because the OMIT step has already produced a coherent t_star for
#' all units before this is called, a single pass suffices — no re-draw.
#'
#' @param t_star   complete treatment vector (no NAs)
#' @param X_probit probit design matrix (n x p+1)
#' @param beta     current probit coefficient vector
#' @return z vector (length n)
draw_z <- function(t_star, X_probit, beta) {
  n   <- length(t_star)
  xb  <- as.numeric(X_probit %*% beta)
  
  z   <- numeric(n)
  idx1 <- t_star == 1
  idx0 <- t_star == 0
  
  # Treated units: z ~ TN(xb, 1; (0, Inf))
  if (any(idx1))
    z[idx1] <- truncnorm::rtruncnorm(sum(idx1), a = 0,  b = Inf,
                                     mean = xb[idx1], sd = 1)
  # Control units: z ~ TN(xb, 1; (-Inf, 0))
  if (any(idx0))
    z[idx0] <- truncnorm::rtruncnorm(sum(idx0), a = -Inf, b = 0,
                                     mean = xb[idx0], sd = 1)
  z
}

#' Draw probit regression coefficients beta.
#'
#' Conjugate normal posterior (eq:beta_post):
#'   beta | z, X ~ N(V_bar * X' z,  V_bar)
#'   V_bar = (Sigma_beta^{-1} + X' X)^{-1}   [pre-computed in gibbs_init]
#'
#' @param z        current latent variable vector (length n)
#' @param X_probit probit design matrix (n x p+1)
#' @param V_bar    posterior covariance (pre-computed, p+1 x p+1)
#' @return beta draw (length p+1)
draw_beta <- function(z, X_probit, V_bar) {
  beta_bar <- as.numeric(V_bar %*% crossprod(X_probit, z))
  MASS::mvrnorm(1L, mu = beta_bar, Sigma = V_bar)
}


# ============================================================
# CATE EVALUATION
# ============================================================

#' Evaluate CATE at test points using current tree ensemble.
#'
#' Computes mu_hat(x0, 1) - mu_hat(x0, 0) via tree traversal only.
#' No refitting. Called at every post-burn-in iteration.
#'
#' @param sampler  dbarts sampler object (current tree state)
#' @param X_test   n_test x p test covariate matrix
#' @return numeric vector of length n_test
eval_cate <- function(sampler, X_test) {
  X_test_1 <- data.frame(X_test, W = 1)
  X_test_0 <- data.frame(X_test, W = 0)
  
  # With n.chains=1 and n.samples=1, predict() returns an (n_test x 1) matrix.
  # as.numeric() drops it cleanly to a vector.
  mu1 <- as.numeric(sampler$predict(X_test_1))
  mu0 <- as.numeric(sampler$predict(X_test_0))
  mu1 - mu0
}


# ============================================================
# BART ANALYSIS MODEL
# ============================================================

#' Fit BART response surface on a single completed dataset and
#' return posterior mean CATE draws at test points.
#'
#' Follows Hill (2011): fit BART on (Y ~ X, W) jointly, then
#' evaluate tau_hat(x) = mu_hat(x,1) - mu_hat(x,0) by setting
#' the treatment column counterfactually.
#'
#' @param X_train   n_train x p matrix
#' @param Y_train   n_train outcome vector
#' @param W_train   n_train complete treatment vector (no NAs)
#' @param X_test    n_test x p matrix
#' @param n_trees   number of BART trees
#' @param n_burnin  burn-in sweeps
#' @param n_draws   posterior draws to collect
#' @return list: tau_hat (posterior mean), tau_var (posterior var),
#'         ci_lower, ci_upper (2.5/97.5 quantiles)
bart_analysis <- function(X_train, Y_train, W_train, X_test,
                          n_trees  = 200,
                          n_burnin = 200,
                          n_draws  = 500) {
  
  n_test <- nrow(X_test)
  
  # Counterfactual test matrices with W fixed at 1 and 0
  test_df_1 <- data.frame(X_test, W = 1)
  test_df_0 <- data.frame(X_test, W = 0)
  
  # Use dbarts::bart() directly — it accepts x.test and returns
  # yhat.test as an (n_draws x n_test) matrix cleanly.
  # We pass both counterfactual test sets concatenated, then split.
  test_both <- rbind(test_df_1, test_df_0)
  
  fit <- dbarts::bart(
    x.train = data.frame(X_train, W = as.numeric(W_train)),
    y.train = Y_train,
    x.test  = test_both,
    ndpost  = as.integer(n_draws),
    nskip   = as.integer(n_burnin),
    ntree   = as.integer(n_trees),
    verbose = FALSE,
    keeptrees = FALSE
  )
  
  # yhat.test is (n_draws x 2*n_test)
  # first n_test columns: W=1 predictions
  # last  n_test columns: W=0 predictions
  pred1   <- fit$yhat.test[, seq_len(n_test),          drop = FALSE]
  pred0   <- fit$yhat.test[, seq_len(n_test) + n_test, drop = FALSE]
  
  # CATE draws: (n_draws x n_test)
  tau_mat  <- pred1 - pred0
  
  tau_hat  <- colMeans(tau_mat)
  tau_var  <- apply(tau_mat, 2, var)
  ci_lower <- apply(tau_mat, 2, quantile, 0.025)
  ci_upper <- apply(tau_mat, 2, quantile, 0.975)
  
  list(tau_hat  = tau_hat,
       tau_var  = tau_var,
       ci_lower = ci_lower,
       ci_upper = ci_upper)
}

#' Run BART analysis on M completed datasets and pool results.
#'
#' For each completed dataset, bart_analysis() is called and the
#' posterior mean CATEs are pooled across imputations via Rubin's
#' rules. Within-imputation variance is the posterior variance from
#' each BART fit; between-imputation variance comes from differences
#' in the pooled means. Coverage uses pooled Rubin t-intervals.
#'
#' @param completed_datasets  list of M complete W vectors
#' @param X_train, Y_train, X_test  as usual
#' @param n_trees, n_burnin, n_draws  BART settings
#' @return list: tau_hat, se, ci_lower, ci_upper, coverage_fn
bart_mi_analysis <- function(completed_datasets, X_train, Y_train, X_test,
                             n_trees  = 200,
                             n_burnin = 200,
                             n_draws  = 200) {
  M        <- length(completed_datasets)
  n_test   <- nrow(X_test)
  tau_mat  <- matrix(NA_real_, M, n_test)   # M x n_test means
  var_mat  <- matrix(NA_real_, M, n_test)   # M x n_test within-variances
  
  for (k in seq_len(M)) {
    cat(sprintf("  BART analysis: imputation %d / %d\r", k, M))
    res          <- bart_analysis(X_train, Y_train,
                                  completed_datasets[[k]],
                                  X_test,
                                  n_trees  = n_trees,
                                  n_burnin = n_burnin,
                                  n_draws  = n_draws)
    tau_mat[k, ] <- res$tau_hat
    var_mat[k, ] <- res$tau_var
  }
  cat("\n")
  
  # Rubin's rules
  tau_bar  <- colMeans(tau_mat)
  W_bar    <- colMeans(var_mat)
  B        <- apply(tau_mat, 2, var)
  T_var    <- W_bar + (1 + 1 / M) * B
  df_rubin <- (M - 1) * (1 + W_bar / ((1 + 1 / M) * B))^2
  
  list(tau_hat = tau_bar,
       se      = sqrt(T_var),
       df      = df_rubin)
}


# ============================================================
# LM OUTCOME MODEL — CONJUGATE N-IG GIBBS BLOCK
# ============================================================

#' Build the full-interaction design matrix [1, X, W, X*W].
#'
#' @param X  n x p covariate matrix
#' @param W  n treatment vector (numeric, no NAs)
#' @return n x (2p+2) matrix: intercept | X | W | X*W
build_lm_Z <- function(X, W) {
  cbind(1, X, W, X * as.numeric(W))
}

#' Conjugate N-IG posterior draw for the linear outcome model.
#'
#' Model: Y = Z beta + eps, eps ~ N(0, sigma^2 I)
#' Prior: beta | sigma^2 ~ N(0, sigma^2 * c_lm * I), sigma^2 ~ IG(a0, b0)
#'
#' Sampling order: marginal sigma^2 first (integrating out beta), then beta | sigma^2.
#'
#' @param Y    n outcome vector
#' @param Z    n x q design matrix (from build_lm_Z)
#' @param a0   IG prior shape (scalar)
#' @param b0   IG prior rate/scale (scalar)
#' @param c_lm prior variance scaling for beta (scalar, large = diffuse)
#' @return list(beta = q-vector, sigma = scalar)
lm_sweep <- function(Y, Z, a0, b0, c_lm) {
  n <- length(Y)
  q <- ncol(Z)

  ZtZ      <- crossprod(Z)
  ZtY      <- as.numeric(crossprod(Z, Y))
  V_bar    <- solve(ZtZ + diag(1 / c_lm, q))  # posterior cov (up to sigma^2)
  beta_bar <- as.numeric(V_bar %*% ZtY)         # posterior mean

  # Marginal posterior sigma^2 | Y, Z ~ IG(a_n, b_n)
  a_n <- a0 + n / 2
  b_n <- b0 + (sum(Y^2) - as.numeric(crossprod(beta_bar, ZtY))) / 2

  sigma2 <- 1 / rgamma(1L, shape = a_n, rate = b_n)
  sigma  <- sqrt(sigma2)

  # Conditional beta | sigma^2 ~ N(beta_bar, sigma^2 * V_bar)
  beta <- MASS::mvrnorm(1L, mu = beta_bar, Sigma = sigma2 * V_bar)

  list(beta = beta, sigma = sigma)
}

#' Evaluate CATE at test points from linear model coefficients.
#'
#' With Z = [1, X, W, X*W], the CATE is:
#'   tau(x) = [Z(x,1) - Z(x,0)]' beta = beta_{W} + x' beta_{XW}
#'
#' @param beta   coefficient vector of length 2p+2
#' @param X_test n_test x p matrix
#' @return numeric vector of length n_test
eval_cate_lm <- function(beta, X_test) {
  p <- ncol(X_test)
  beta_W  <- beta[p + 2L]
  beta_XW <- beta[(p + 3L):(2L * p + 2L)]
  as.numeric(beta_W + X_test %*% beta_XW)
}

#' Unit-level CATE variance from lm fit (for Rubin within-imputation variance).
#'
#' Var(tau_hat_i) = c_i' vcov c_i where c_i = [0, 0_p, 1, x_i']
#'
#' @param sigma2_hat  scalar residual variance estimate
#' @param ZtZ_inv     q x q (Z'Z)^{-1} matrix
#' @param X           n x p matrix of covariates
#' @return numeric vector of length n
lm_tau_var <- function(sigma2_hat, ZtZ_inv, X) {
  p <- ncol(X)
  n <- nrow(X)
  # Contrast matrix: n x (2p+2)
  C <- cbind(0, matrix(0, n, p), 1, X)
  rowSums((C %*% ZtZ_inv) * C) * sigma2_hat
}

# ============================================================
# DIAGNOSTICS
# ============================================================

#' Compute MSE and 95% credible interval coverage from accumulated draws.
#'
#' Coverage uses the exact empirical quantile credible interval ---
#' the 2.5th and 97.5th percentiles of the posterior draws at each
#' test point. This requires no normality assumption and is valid
#' regardless of posterior shape.
#'
#' @param tau_draws  S x n_test matrix of CATE posterior draws
#' @param tau_true   true CATE vector (length n_test)
#' @return named list: mse, coverage, tau_hat, tau_var, ci_lower, ci_upper
gibbs_diagnostics <- function(tau_draws, tau_true) {
  tau_hat   <- colMeans(tau_draws)
  tau_var   <- apply(tau_draws, 2, var)
  
  # Exact posterior credible interval via empirical quantiles
  ci_lower  <- apply(tau_draws, 2, quantile, probs = 0.025)
  ci_upper  <- apply(tau_draws, 2, quantile, probs = 0.975)
  
  mse       <- mean((tau_hat - tau_true)^2)
  coverage  <- mean(tau_true >= ci_lower & tau_true <= ci_upper)
  
  list(mse      = mse,
       coverage = coverage,
       tau_hat  = tau_hat,
       tau_var  = tau_var,
       ci_lower = ci_lower,
       ci_upper = ci_upper)
}