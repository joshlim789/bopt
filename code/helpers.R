library(MASS)
library(grf)
library(mice)
library(missForest)
library(dbarts)

#--------------------------------------------------
# Data generation
# Missingness is in W (treatment); X and Y are fully observed.
# missing_fn now receives Y so the MAR mechanism can depend on it
# (as in Feldman & Reiter 2025, eq. 31).
#--------------------------------------------------
generate_data <- function(dgp_spec, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  
  X <- MASS::mvrnorm(
    dgp_spec$n,
    mu    = rep(0, dgp_spec$p),
    Sigma = dgp_spec$Sigma
  )
  colnames(X) <- paste0("X", 1:dgp_spec$p)
  
  W     <- dgp_spec$w_fn(X)
  tau   <- dgp_spec$tau_fn(X)
  Y     <- dgp_spec$y_fn(X, W, tau)
  
  # Missingness depends on X and Y (MAR)
  R <- dgp_spec$missing_fn(X, W = W, Y = Y)
  
  W_obs         <- W
  W_obs[R == 1] <- NA
  
  list(
    X      = X,
    Y      = Y,
    W_full = W,
    W_obs  = W_obs,
    tau    = tau,
    R      = R
  )
}

#--------------------------------------------------
# Train/test split
#--------------------------------------------------
train_test_split <- function(X, Y, W, tau, prop = 0.5) {
  n   <- nrow(X)
  idx <- sample(seq_len(n), floor(prop * n))
  
  list(
    X_train   = X[idx, ],
    Y_train   = Y[idx],
    W_train   = W[idx],
    X_test    = X[-idx, ],
    Y_test    = Y[-idx],
    W_test    = W[-idx],
    tau_test  = tau[-idx],
    train_idx = idx
  )
}

#--------------------------------------------------
# Fit causal forest and predict
#--------------------------------------------------
fit_cf <- function(X_train, Y_train, W_train,
                   X_test,
                   num.trees = 2000,
                   use_ll    = FALSE) {
  cf   <- causal_forest(
    X_train, Y_train, W_train,
    num.trees = num.trees,
    honesty   = TRUE
  )
  pred <- predict(cf, X_test, estimate.variance = TRUE)
  if (!use_ll) return(pred)
  pred_ll <- predict(cf, X_test,
                     estimate.variance           = TRUE,
                     ll.lambda                   = NULL,
                     ll.weight.penalty           = FALSE,
                     linear.correction.variables = seq_len(ncol(X_test)))
  list(cf = pred, ll = pred_ll)
}

#--------------------------------------------------
# Standard MI of W + causal forest
#
# useY = FALSE : impute W from X only          ("Naive MI" in the paper)
# useY = TRUE  : impute W from X + Y           (richer MICE imputation)
#
# X is always included (fully observed, predictive of W).
# This uses off-the-shelf MICE — not the structured OMIT factorisation.
# mice_method: "logreg" (logistic regression, parametric Bernoulli draws)
#              "rf"     (random forest, nonparametric; uses ranger internally)
#--------------------------------------------------
mi_causal_forest <- function(X_train, X_test,
                             Y_train, Y_test,
                             W_train,
                             m           = 5,
                             num.trees   = 2000,
                             useY        = FALSE,
                             mice_method = "logreg") {
  
  if (useY) {
    imp_data_train <- as.data.frame(cbind(X_train, Y = Y_train, W = W_train))
  } else {
    imp_data_train <- as.data.frame(cbind(X_train, W = W_train))
  }
  
  # W is binary: logreg draws from Bernoulli(p_hat) — proper MI.
  # rf uses ranger classification; also respects binary structure but
  # imputes via predicted class probabilities rather than a parametric model.
  # Named method vector: chosen method for W, "" for fully-observed columns.
  mice_methods        <- setNames(rep("", ncol(imp_data_train)),
                                  colnames(imp_data_train))
  mice_methods["W"]   <- mice_method
  
  # rf method requires W to be a factor
  if (mice_method == "rf") {
    imp_data_train[["W"]] <- factor(imp_data_train[["W"]], levels = c(0, 1))
  }
  
  imp_train <- mice(imp_data_train, m = m, method = mice_methods, printFlag = FALSE)
  
  tau_hat    <- matrix(NA, nrow(X_test), m)
  var_hat    <- matrix(NA, nrow(X_test), m)
  tau_hat_ll <- matrix(NA, nrow(X_test), m)
  var_hat_ll <- matrix(NA, nrow(X_test), m)
  
  for (k in 1:m) {
    train_k   <- complete(imp_train, k)
    W_train_k <- train_k[["W"]]
    # rf method stores W as factor; coerce back to numeric for causal_forest
    if (is.factor(W_train_k)) W_train_k <- as.integer(as.character(W_train_k))
    
    cf_k   <- causal_forest(
      X_train, Y_train, W_train_k,
      num.trees = num.trees,
      honesty   = TRUE
    )
    pred_k <- predict(cf_k, X_test, estimate.variance = TRUE)
    pred_ll_k <- predict(cf_k, X_test,
                         estimate.variance           = TRUE,
                         ll.lambda                   = NULL,
                         ll.weight.penalty           = FALSE,
                         linear.correction.variables = seq_len(ncol(X_test)))
    
    tau_hat[, k]    <- pred_k$predictions
    var_hat[, k]    <- pred_k$variance.estimates
    tau_hat_ll[, k] <- pred_ll_k$predictions
    var_hat_ll[, k] <- pred_ll_k$variance.estimates
  }
  
  # Rubin combining: standard CF
  tau_bar  <- rowMeans(tau_hat)
  W_bar    <- rowMeans(var_hat)
  B        <- apply(tau_hat, 1, var)
  T_var    <- W_bar + (1 + 1 / m) * B
  df_rubin <- (m - 1) * (1 + W_bar / ((1 + 1 / m) * B))^2
  
  # Rubin combining: local linear CF
  tau_bar_ll  <- rowMeans(tau_hat_ll)
  W_bar_ll    <- rowMeans(var_hat_ll)
  B_ll        <- apply(tau_hat_ll, 1, var)
  T_var_ll    <- W_bar_ll + (1 + 1 / m) * B_ll
  df_rubin_ll <- (m - 1) * (1 + W_bar_ll / ((1 + 1 / m) * B_ll))^2
  
  list(tau_hat    = tau_bar,    se    = sqrt(T_var),    df    = df_rubin,
       tau_hat_ll = tau_bar_ll, se_ll = sqrt(T_var_ll), df_ll = df_rubin_ll,
       tau_hat_mat = tau_hat)
}

#--------------------------------------------------
# OMIT: Outcome-Assisted Multiple Imputation of Treatments
# (Feldman & Reiter 2025, Section 3.3)
#
# Algorithm:
#   1. Fit propensity model e(x) = P(W=1|X) on complete cases
#   2. Fit outcome model f(y | x, w) on complete cases
#   3. For each missing unit i:
#        q̃_1 = ê_i * f̂(y_i | x_i, w=1)
#        q̃_0 = (1-ê_i) * f̂(y_i | x_i, w=0)
#        q̂_i = q̃_1 / (q̃_1 + q̃_0)       <- sharpened probability
#   4. For each imputation m: W*_i ~ Bernoulli(q̂_i)
#   5. Fit causal forest on each completed dataset; Rubin-pool CATEs
#
# outcome_model: "lm"    uses linear regression with all X + W interactions
#                         (OMIT:lm in the paper)
#                "correct" uses the correctly specified model:
#                         y ~ X1 + X2^2 + W*X2^2
#                         (OMIT:Correct in the paper; requires beta_y, sigma_y)
#                "bart"   uses two BART regressions on complete cases —
#                         one with W=1, one with W=0 — and averages posterior
#                         samples for point estimates of mu1 and mu0.
#                         Residual SD is estimated from the pooled posterior.
#                         (OMIT:BART in the paper; uses dbarts under defaults)
#--------------------------------------------------
omit_causal_forest <- function(X_train, X_test,
                               Y_train,
                               W_train,           # may contain NAs
                               m             = 5,
                               num.trees     = 2000,
                               outcome_model = "lm",
                               beta_y        = NULL,
                               sigma_y       = NULL) {
  
  # ---- Step 1: identify complete cases in training set ----
  cc      <- !is.na(W_train)
  X_cc    <- X_train[cc, ]
  Y_cc    <- Y_train[cc]
  W_cc    <- W_train[cc]
  
  df_cc   <- as.data.frame(cbind(X_cc, Y = Y_cc, W = W_cc))
  
  # ---- Step 2: propensity model (probit on X2, as in paper) ----
  ps_fit  <- glm(W ~ X2, data = df_cc, family = binomial(link = "probit"))
  e_hat   <- predict(ps_fit,
                     newdata = as.data.frame(X_train),
                     type    = "response")
  
  # ---- Step 3: outcome model ----
  if (outcome_model == "lm") {
    # OMIT:lm — linear model with all main effects + W interactions
    # Equivalent to y ~ . * W in the complete-case data frame
    out_fit <- lm(Y ~ . * W, data = df_cc)
    sigma_hat <- summary(out_fit)$sigma
    
    df1 <- as.data.frame(cbind(X_train, W = 1))
    df0 <- as.data.frame(cbind(X_train, W = 0))
    
    mu1_hat <- predict(out_fit, newdata = df1)
    mu0_hat <- predict(out_fit, newdata = df0)
    
  } else if (outcome_model == "correct") {
    # OMIT:Correct — uses the true model structure:
    # y | W=1 ~ N(2 + x1 + beta_y*x2^2, sigma^2)
    # y | W=0 ~ N(1 + x1 +        x2^2, sigma^2)
    stopifnot(!is.null(beta_y), !is.null(sigma_y))
    
    mu1_hat   <- 2 + X_train[, "X1"] + beta_y * X_train[, "X2"]^2
    mu0_hat   <- 1 + X_train[, "X1"] +          X_train[, "X2"]^2
    sigma_hat <- sigma_y
    
  } else if (outcome_model == "bart") {
    # OMIT:BART — two separate BART regressions on complete cases.
    # Fit Y ~ X separately for treated (W=1) and control (W=0) complete cases,
    # then predict E[Y(1)|X] and E[Y(0)|X] for all training units.
    # Following the paper's supplement: average ndpost=800 posterior draws
    # for point estimates; pool posterior sigma draws for sigma_hat.
    
    X_cc1 <- X_cc[W_cc == 1, , drop = FALSE]
    Y_cc1 <- Y_cc[W_cc == 1]
    X_cc0 <- X_cc[W_cc == 0, , drop = FALSE]
    Y_cc0 <- Y_cc[W_cc == 0]
    
    bart1 <- bart(
      x.train = X_cc1,
      y.train = Y_cc1,
      x.test  = X_train,
      ndpost  = 800,
      nskip   = 100,
      ntree   = 200,
      verbose = FALSE
    )
    bart0 <- bart(
      x.train = X_cc0,
      y.train = Y_cc0,
      x.test  = X_train,
      ndpost  = 800,
      nskip   = 100,
      ntree   = 200,
      verbose = FALSE
    )
    
    mu1_hat   <- colMeans(bart1$yhat.test)   # E[Y(1) | X] for all training units
    mu0_hat   <- colMeans(bart0$yhat.test)   # E[Y(0) | X] for all training units
    sigma_hat <- mean(c(bart1$sigma, bart0$sigma))  # pooled posterior residual SD
    
  } else {
    stop("outcome_model must be 'lm', 'correct', or 'bart'")
  }
  
  # ---- Step 4: sharpened imputation probabilities ----
  q_tilde_1 <- e_hat * dnorm(Y_train, mean = mu1_hat, sd = sigma_hat)
  q_tilde_0 <- (1 - e_hat) * dnorm(Y_train, mean = mu0_hat, sd = sigma_hat)
  q_hat     <- q_tilde_1 / (q_tilde_1 + q_tilde_0)
  
  # Only apply to units with missing W
  miss_idx  <- which(is.na(W_train))
  
  # ---- Step 5: generate M imputed datasets and fit causal forests ----
  tau_hat    <- matrix(NA, nrow(X_test), m)
  var_hat    <- matrix(NA, nrow(X_test), m)
  tau_hat_ll <- matrix(NA, nrow(X_test), m)
  var_hat_ll <- matrix(NA, nrow(X_test), m)
  
  for (k in 1:m) {
    W_train_k         <- W_train
    W_train_k[miss_idx] <- rbinom(
      length(miss_idx), 1, q_hat[miss_idx]
    )
    
    cf_k   <- causal_forest(
      X_train, Y_train, W_train_k,
      num.trees = num.trees,
      honesty   = TRUE
    )
    pred_k <- predict(cf_k, X_test, estimate.variance = TRUE)
    pred_ll_k <- predict(cf_k, X_test,
                         estimate.variance           = TRUE,
                         ll.lambda                   = NULL,
                         ll.weight.penalty           = FALSE,
                         linear.correction.variables = seq_len(ncol(X_test)))
    
    tau_hat[, k]    <- pred_k$predictions
    var_hat[, k]    <- pred_k$variance.estimates
    tau_hat_ll[, k] <- pred_ll_k$predictions
    var_hat_ll[, k] <- pred_ll_k$variance.estimates
  }
  
  # Rubin combining: standard CF
  tau_bar  <- rowMeans(tau_hat)
  W_bar    <- rowMeans(var_hat)
  B        <- apply(tau_hat, 1, var)
  T_var    <- W_bar + (1 + 1 / m) * B
  df_rubin <- (m - 1) * (1 + W_bar / ((1 + 1 / m) * B))^2
  
  # Rubin combining: local linear CF
  tau_bar_ll  <- rowMeans(tau_hat_ll)
  W_bar_ll    <- rowMeans(var_hat_ll)
  B_ll        <- apply(tau_hat_ll, 1, var)
  T_var_ll    <- W_bar_ll + (1 + 1 / m) * B_ll
  df_rubin_ll <- (m - 1) * (1 + W_bar_ll / ((1 + 1 / m) * B_ll))^2
  
  list(tau_hat    = tau_bar,    se    = sqrt(T_var),    df    = df_rubin,
       tau_hat_ll = tau_bar_ll, se_ll = sqrt(T_var_ll), df_ll = df_rubin_ll,
       tau_hat_mat = tau_hat)
}


#--------------------------------------------------
# missForest imputation of W + causal forest
#
# useY = FALSE : impute W from X only
#                (incongenial: imputation model ignores Y,
#                 analysis model implicitly uses it)
# useY = TRUE  : impute W from X + Y
#                (congenial: both imputation and analysis
#                 models share the same variable set)
#
# missForest fits a classification RF on W (as factor)
# using all other columns as predictors. It returns a
# single completed dataset per call, so we run it m times
# with different seeds to obtain between-imputation variance
# for Rubin pooling.
#
# Key contrast with MICE/OMIT:
#   - Nonparametric: no linearity or link-function assumptions
#   - Iterative: cycles through all variables until convergence
#   - Captures X2^2 and other nonlinearities automatically
#   - Single imputation per run (not stochastic draws from a
#     posterior), so "multiple" imputation is achieved by
#     re-running with different seeds
#--------------------------------------------------
missforest_causal_forest <- function(X_train, X_test,
                                     Y_train,
                                     W_train,       # may contain NAs
                                     m         = 5,
                                     num.trees = 2000,
                                     useY      = FALSE) {
  
  miss_idx <- which(is.na(W_train))
  
  # W must be a factor for missForest to run classification
  W_factor <- factor(W_train, levels = c(0, 1))
  
  if (useY) {
    imp_df <- data.frame(X_train, Y = Y_train, W = W_factor)
  } else {
    imp_df <- data.frame(X_train, W = W_factor)
  }
  
  tau_hat    <- matrix(NA, nrow(X_test), m)
  var_hat    <- matrix(NA, nrow(X_test), m)
  tau_hat_ll <- matrix(NA, nrow(X_test), m)
  var_hat_ll <- matrix(NA, nrow(X_test), m)
  
  for (k in 1:m) {
    set.seed(1000 + k)   # different seed each run => between-imputation variance
    
    mf       <- missForest(imp_df, verbose = FALSE)
    W_imp_k  <- as.integer(as.character(mf$ximp[["W"]]))
    
    cf_k   <- causal_forest(
      X_train, Y_train, W_imp_k,
      num.trees = num.trees,
      honesty   = TRUE
    )
    pred_k <- predict(cf_k, X_test, estimate.variance = TRUE)
    pred_ll_k <- predict(cf_k, X_test,
                         estimate.variance           = TRUE,
                         ll.lambda                   = NULL,
                         ll.weight.penalty           = FALSE,
                         linear.correction.variables = seq_len(ncol(X_test)))
    
    tau_hat[, k]    <- pred_k$predictions
    var_hat[, k]    <- pred_k$variance.estimates
    tau_hat_ll[, k] <- pred_ll_k$predictions
    var_hat_ll[, k] <- pred_ll_k$variance.estimates
  }
  
  # Rubin combining: standard CF
  tau_bar  <- rowMeans(tau_hat)
  W_bar    <- rowMeans(var_hat)
  B        <- apply(tau_hat, 1, var)
  T_var    <- W_bar + (1 + 1 / m) * B
  df_rubin <- (m - 1) * (1 + W_bar / ((1 + 1 / m) * B))^2
  
  # Rubin combining: local linear CF
  tau_bar_ll  <- rowMeans(tau_hat_ll)
  W_bar_ll    <- rowMeans(var_hat_ll)
  B_ll        <- apply(tau_hat_ll, 1, var)
  T_var_ll    <- W_bar_ll + (1 + 1 / m) * B_ll
  df_rubin_ll <- (m - 1) * (1 + W_bar_ll / ((1 + 1 / m) * B_ll))^2
  
  list(tau_hat    = tau_bar,    se    = sqrt(T_var),    df    = df_rubin,
       tau_hat_ll = tau_bar_ll, se_ll = sqrt(T_var_ll), df_ll = df_rubin_ll,
       tau_hat_mat = tau_hat)
}


#--------------------------------------------------
# Diagnostics
#--------------------------------------------------
cate_mse <- function(tau_hat, tau_true) {
  mean((tau_hat - tau_true)^2)
}

#--------------------------------------------------
# Coverage: fraction of test units where the true CATE
# falls inside the estimated CI. Well-calibrated methods
# should achieve approximately the nominal level.
#--------------------------------------------------
cate_coverage <- function(tau_hat, se, tau_true,
                          level = 0.95, df = Inf) {
  # df = Inf  => standard normal critical value (oracle, CC)
  # df = vector of Rubin dof, one per test unit (MI methods)
  # Using t rather than z matters most when m is moderate and
  # between-imputation variance is non-trivial relative to within.
  crit  <- qt(1 - (1 - level) / 2, df = df)
  lower <- tau_hat - crit * se
  upper <- tau_hat + crit * se
  mean(tau_true >= lower & tau_true <= upper)
}

#--------------------------------------------------
# Plot CATE recovery along X2
# (X2 is the key covariate in this DGP)
#--------------------------------------------------
plot_cate_recovery <- function(
    X2,
    tau_true,
    tau_hat,
    main     = "",
    col_true = "black",
    col_hat  = "blue"
) {
  ord <- order(X2)
  plot(
    X2[ord], tau_true[ord],
    type = "l", lwd = 2, col = col_true,
    ylim = range(c(tau_true, tau_hat)),
    xlab = "X2", ylab = "CATE",
    main = main
  )
  lines(X2[ord], tau_hat[ord], col = col_hat, lwd = 2)
  legend("topleft",
         legend = c("True CATE", "Estimated CATE"),
         col    = c(col_true, col_hat),
         lwd    = 2, bty = "n")
}

#--------------------------------------------------
# Plot CATE recovery with oracle benchmark (multi-method)
#--------------------------------------------------
plot_cate_with_oracle <- function(
    X2,
    tau_true,
    tau_oracle,
    estimates,
    labels,
    main = ""
) {
  stopifnot(length(estimates) == length(labels))
  cols <- c("blue", "red", "darkgreen", "purple", "orange")
  ord  <- order(X2)
  ylim <- range(tau_true, tau_oracle, unlist(estimates))
  
  plot(X2[ord], tau_true[ord],
       type = "l", lwd = 3, col = "black",
       ylim = ylim, xlab = "X2", ylab = "CATE", main = main)
  lines(X2[ord], tau_oracle[ord], col = "gray40", lwd = 3, lty = 2)
  
  for (i in seq_along(estimates)) {
    lines(X2[ord], estimates[[i]][ord],
          col = cols[i], lwd = 2)
  }
  
  legend("topleft",
         legend = c("True CATE", "Oracle CF", labels),
         col    = c("black", "gray40", cols[seq_along(labels)]),
         lwd    = c(3, 3, rep(2, length(labels))),
         lty    = c(1, 2, rep(1, length(labels))),
         bty    = "n")
}

#--------------------------------------------------
# Write DGP + MSE summary
#--------------------------------------------------
write_dgp_and_mse_summary <- function(file, dgp_spec, mses, coverages = NULL) {
  con <- file(file, open = "wt")
  on.exit(close(con))
  
  writeLines("==== Data Generating Process ====\n", con)
  writeLines(sprintf("beta_y    : %s", dgp_spec$beta_y),    con)
  writeLines(sprintf("sigma_y   : %s", dgp_spec$sigma_y),   con)
  writeLines(sprintf("miss_prop : %s", dgp_spec$miss_prop),  con)
  writeLines("\ntau_fn:\n",    con); writeLines(deparse(dgp_spec$tau_fn),    con)
  writeLines("\nw_fn:\n",      con); writeLines(deparse(dgp_spec$w_fn),      con)
  writeLines("\ny_fn:\n",      con); writeLines(deparse(dgp_spec$y_fn),      con)
  writeLines("\nmissing_fn:\n",con); writeLines(deparse(dgp_spec$missing_fn),con)
  
  writeLines("\n==== Performance (MSE) ====\n", con)
  for (nm in names(mses)) {
    writeLines(sprintf("%s : %.6f", nm, mses[[nm]]), con)
  }
  
  if (!is.null(coverages)) {
    writeLines("\n==== Coverage (95% CI) ====\n", con)
    for (nm in names(coverages)) {
      writeLines(sprintf("%s : %.4f", nm, coverages[[nm]]), con)
    }
  }
  writeLines(sprintf("\nSaved at: %s", Sys.time()), con)
}

#--------------------------------------------------
# Save everything
#--------------------------------------------------
save_simulation <- function(
    objects,
    params,
    plot_fun,
    plot_file = "cate_recovery.png",
    base_dir  = "Simulations",
    coverages = NULL
) {
  timestamp <- format(Sys.time(), "%Y-%m-%d_%H-%M-%S")
  sim_dir   <- file.path(base_dir, paste0("Simulations_", timestamp))
  obj_dir   <- file.path(sim_dir, "objects")
  dir.create(obj_dir, recursive = TRUE, showWarnings = FALSE)
  
  for (nm in names(objects)) {
    saveRDS(objects[[nm]], file = file.path(obj_dir, paste0(nm, ".rds")))
  }
  
  writeLines(
    c("Simulation parameters", "---------------------",
      paste(names(params), params, sep = " : "),
      "", paste("Saved at:", Sys.time())),
    con = file.path(sim_dir, "params.txt")
  )
  
  write_dgp_and_mse_summary(
    file      = file.path(sim_dir, "dgp_and_mse.txt"),
    dgp_spec  = objects$dgp_spec,
    mses      = objects$mses,
    coverages = coverages
  )
  
  png(filename = file.path(sim_dir, plot_file),
      width = 1800, height = 1400, res = 200)
  plot_fun()
  dev.off()

  invisible(sim_dir)
}

#--------------------------------------------------
# OMIT:Posterior:BART imputation
#
# Extends OMIT:BART by drawing (mu1, mu0, sigma, beta) from
# their respective CC posteriors for each imputation k, rather
# than fixing them at point estimates.
#
# Sources of variation per imputation k:
#   - mu1_k, mu0_k, sigma_k : k-th draw from BART posterior on CC
#   - e_hat_k = Phi(X * beta_k) : k-th Albert-Chib draw from
#                                  probit posterior on CC
#
# Returns a list of M completed W vectors, one per imputation.
#--------------------------------------------------
run_omit_posterior_bart <- function(X_train, Y_train, W_train, m,
                                    n_draws_outcome = 400L,
                                    n_skip_outcome  = 100L,
                                    n_burnin_probit = 200L,
                                    c_beta          = 10,
                                    n_trees         = 200L) {
  miss_idx <- which(is.na(W_train))
  cc       <- !is.na(W_train)
  X_cc     <- X_train[cc, , drop = FALSE]
  Y_cc     <- Y_train[cc]
  W_cc     <- W_train[cc]

  # ---- 1. BART outcome model on CC ----
  # Run once with ndpost draws; thin to M evenly-spaced draws.
  idx1 <- W_cc == 1; idx0 <- W_cc == 0
  b1 <- dbarts::bart(x.train = X_cc[idx1, , drop = FALSE], y.train = Y_cc[idx1],
                     x.test  = X_train,
                     ndpost  = n_draws_outcome, nskip = n_skip_outcome,
                     ntree   = n_trees, verbose = FALSE)
  b0 <- dbarts::bart(x.train = X_cc[idx0, , drop = FALSE], y.train = Y_cc[idx0],
                     x.test  = X_train,
                     ndpost  = n_draws_outcome, nskip = n_skip_outcome,
                     ntree   = n_trees, verbose = FALSE)
  # Thinned indices: M evenly-spaced draws from the posterior
  draw_idx <- round(seq(n_draws_outcome / m, n_draws_outcome,
                        length.out = m))

  # ---- 2. Probit Albert-Chib chain on CC (X2 only, matching OMIT:BART) ----
  X_probit_cc    <- cbind(1, X_cc[, "X2", drop = FALSE])
  X_probit_train <- cbind(1, X_train[, "X2", drop = FALSE])
  V_prior        <- diag(c_beta, ncol(X_probit_cc))
  V_bar_cc       <- solve(crossprod(X_probit_cc) + solve(V_prior))

  # Initialise beta at probit MLE on CC
  ps_fit <- glm(W ~ X2, data = data.frame(W = W_cc, X_cc),
                family = binomial(link = "probit"))
  beta <- coef(ps_fit)

  # Burn-in
  for (s in seq_len(n_burnin_probit)) {
    z    <- draw_z(W_cc, X_probit_cc, beta)
    beta <- draw_beta(z, X_probit_cc, V_bar_cc)
  }

  # Collect M beta draws (one step per imputation)
  beta_draws <- matrix(NA_real_, m, length(beta))
  for (k in seq_len(m)) {
    z    <- draw_z(W_cc, X_probit_cc, beta)
    beta <- draw_beta(z, X_probit_cc, V_bar_cc)
    beta_draws[k, ] <- beta
  }

  # ---- 3. For each k: compute q_i^(k) and draw t_i^(k) ----
  lapply(seq_len(m), function(k) {
    dk      <- draw_idx[k]
    mu1_k   <- b1$yhat.test[dk, ]
    mu0_k   <- b0$yhat.test[dk, ]
    sigma_k <- (b1$sigma[dk] + b0$sigma[dk]) / 2

    e_hat_k <- as.numeric(pnorm(X_probit_train %*% beta_draws[k, ]))

    q1    <- e_hat_k       * dnorm(Y_train, mu1_k, sigma_k)
    q0    <- (1 - e_hat_k) * dnorm(Y_train, mu0_k, sigma_k)
    denom <- q1 + q0
    q_hat <- ifelse(denom < .Machine$double.eps, e_hat_k, q1 / denom)
    q_hat <- pmin(pmax(q_hat, 0.01), 0.99)

    W_k <- W_train
    W_k[miss_idx] <- rbinom(length(miss_idx), 1L, q_hat[miss_idx])
    W_k
  })
}