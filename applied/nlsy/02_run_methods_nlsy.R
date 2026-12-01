# 02_run_methods_nlsy.R
# -------------------------------------------------------------------
# Method comparison on the full NLSY analytic sample: every merged child,
# including those with a missing outcome or missing covariates.
#
#   n = 11,551     W 25.3% missing | Y 20.1% missing | covariates up to 10.5%
#   complete on everything: 6,081 (52.6%)
#
# Three methods, all using a BART response surface as the analysis model:
#
#   Complete Case  drop any child missing anything -- fits on 6,081
#   MICE-rf        chained equations with random forests over the WHOLE
#                  data frame (covariates, treatment and outcome jointly),
#                  M completed data sets, pooled by Rubin's rules
#   BOPiT          five blocks: BART sweep, outcome augmentation, covariate
#                  augmentation, OMIT treatment step, probit step
#
# ESTIMAND. The CATE is evaluated on the fixed subset of children whose
# covariates are fully observed, for every method. Covariates are what the
# CATE is a function of, so a unit with imputed covariates has a different
# conditioning profile under each method and the methods would be estimating
# different things. Restricting the evaluation set -- but NOT the fitting
# set -- keeps the estimand common while still letting BOPiT and MICE use
# the incomplete rows that Complete Case throws away. That contrast is the
# point of the comparison.
#
# Usage (from applied/nlsy/):
#   Rscript 02_run_methods_nlsy.R --quick
#   Rscript 02_run_methods_nlsy.R --seed 1
#   Rscript 02_run_methods_nlsy.R --seed 1 --chain-fix          # MAR, chain fixed
#   Rscript 02_run_methods_nlsy.R --seed 1 --icin --chain-fix   # ICIN indicators
#
# --icin       ICIN probit models for the missingness indicators of W, Y, birth
#              weight, breastfed and AFQT (notes/icin_nlsy_spec.tex): Block 2
#              becomes MH, Blocks 3-4 gain indicator factors, new Block 6.
# --chain-fix  Block 3 also multiplies in the models of the incomplete
#              columns after j that contain x_j (the covariate chain).
# Without either flag the run is identical to the original analysis.
# -------------------------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)
get_arg  <- function(f, d) { i <- which(args == f); if (!length(i)) d else args[i+1] }
has_flag <- function(f) f %in% args

quick    <- has_flag("--quick")
seed_arg <- as.integer(get_arg("--seed", "1"))
M        <- as.integer(get_arg("--M", if (quick) "3" else "20"))
n_iter   <- as.integer(get_arg("--n-iter", if (quick) "150" else "3000"))
n_burnin <- as.integer(get_arg("--n-burnin", if (quick) "50" else "1000"))
outdir   <- get_arg("--outdir", "../results_nlsy")
icin      <- has_flag("--icin")
chain_fix <- has_flag("--chain-fix")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

suppressPackageStartupMessages({ library(dbarts); library(truncnorm); library(MASS) })
source("../../code/gibbs_helpers.R")
source("../../semisynthetic/gibbs_x_block.R")
if (icin || chain_fix) source("icin_blocks.R")
set.seed(seed_arg)

n_trees <- 200L
n_bart_draws <- if (quick) 100L else 400L
n_bart_skip  <- if (quick) 50L  else 200L

# ---- data ------------------------------------------------------------
d <- readRDS(get_arg("--data", "../data/processed/nlsy_full.rds"))   # --data: test files only
X <- as.matrix(data.frame(
  sex        = as.numeric(d$child_sex == 1),
  race_hisp  = as.numeric(d$child_race == 1),
  race_black = as.numeric(d$child_race == 2),
  bweight    = as.numeric(scale(d$birth_weight)),
  afqt       = as.numeric(scale(d$afqt)),
  mom_age    = as.numeric(scale(d$mom_age_birth)),
  mom_coll   = as.numeric(d$mom_college),
  breastfed  = as.numeric(d$breastfed)))
Y <- as.numeric(d$piat_math)
W <- as.integer(d$W)
n <- nrow(X); p <- ncol(X)

miss_w <- which(is.na(W)); miss_y <- which(is.na(Y))
x_miss <- lapply(seq_len(p), function(j) which(is.na(X[, j])))
names(x_miss) <- colnames(X)
x_cols <- which(vapply(x_miss, length, integer(1)) > 0)
# a column is treated as binary if its observed values are all 0/1
is_bin <- vapply(seq_len(p), function(j)
  all(stats::na.omit(X[, j]) %in% c(0, 1)), logical(1))

cc_idx <- which(!is.na(W) & !is.na(Y) & stats::complete.cases(X))
test_idx <- which(stats::complete.cases(X))     # common estimand set
X_test <- X[test_idx, , drop = FALSE]; n_test <- length(test_idx)

cat(sprintf("n = %d | W miss %.1f%% | Y miss %.1f%% | complete %.1f%%\n",
            n, 100*mean(is.na(W)), 100*mean(is.na(Y)), 100*length(cc_idx)/n))
cat(sprintf("covariates with missingness: %s\n",
            paste(sprintf("%s %.1f%%", names(x_miss)[x_cols],
                          100*lengths(x_miss)[x_cols]/n), collapse = ", ")))
cat(sprintf("CATE evaluated at %d children with complete covariates\n\n", n_test))

both <- rbind(data.frame(X_test, W = 1), data.frame(X_test, W = 0))

run_bart <- function(Xtr, Wtr, Ytr, idx) {
  fit <- dbarts::bart(
    x.train = data.frame(Xtr[idx, , drop = FALSE], W = as.numeric(Wtr[idx])),
    y.train = Ytr[idx], x.test = both,
    ndpost = n_bart_draws, nskip = n_bart_skip, ntree = n_trees,
    verbose = FALSE, keeptrees = FALSE)
  fit$yhat.test[, seq_len(n_test), drop = FALSE] -
    fit$yhat.test[, seq_len(n_test) + n_test, drop = FALSE]
}

# Number of posterior draws retained per method for downstream plotting.
# Per-unit intervals describe uncertainty about an INDIVIDUAL child's CATE,
# which is far wider than uncertainty about a binned average -- so a figure
# that plots bin means cannot band them with per-unit intervals. Keeping a
# thinned draw matrix lets the aggregator recompute any summary (bin means,
# subgroup contrasts) with its own correct uncertainty.
N_KEEP <- 200L

thin_draws <- function(draws, keep = N_KEEP) {
  i <- unique(round(seq(1, nrow(draws), length.out = min(keep, nrow(draws)))))
  draws[i, , drop = FALSE]
}

#' Posterior summary from a (draws x units) matrix.
summarise <- function(draws) {
  ate_draws <- rowMeans(draws)
  list(tau_hat = colMeans(draws),
       ci_lo = apply(draws, 2, quantile, 0.025),
       ci_hi = apply(draws, 2, quantile, 0.975),
       ate = mean(ate_draws), ate_se = sd(ate_draws),
       draws = thin_draws(draws))
}

#' Rubin's rules, applied separately to each unit AND to the ATE.
#'
#' The two need different within-imputation terms and conflating them is a
#' live trap: for a single unit the within term is that unit's posterior
#' variance, but for the ATE it is the variance OF THE MEAN, which is far
#' smaller because unit draws are correlated through the shared trees.
#' Using the per-unit variances for the ATE inflates its SE several-fold.
pool_mi <- function(tau_mat, var_mat, ate_var, draws_stack = NULL) {
  tau_hat <- colMeans(tau_mat)
  B_unit  <- apply(tau_mat, 2, var)
  W_unit  <- colMeans(var_mat)
  T_unit  <- W_unit + (1 + 1/M) * B_unit
  df      <- (M - 1) * (1 + W_unit / ((1 + 1/M) * B_unit))^2
  crit    <- qt(0.975, df = pmax(df, 1))

  ate_m <- rowMeans(tau_mat)
  B_ate <- var(ate_m); W_ate <- mean(ate_var)
  T_ate <- W_ate + (1 + 1/M) * B_ate
  list(tau_hat = tau_hat, ci_lo = tau_hat - crit*sqrt(T_unit),
       ci_hi = tau_hat + crit*sqrt(T_unit),
       ate = mean(ate_m), ate_se = sqrt(T_ate),
       fmi = (1 + 1/M) * B_ate / T_ate,
       # Draws stacked ACROSS imputations, so their spread carries both the
       # within- and between-imputation components. With M = 20 this is a
       # close approximation to Rubin for any functional of the draws.
       draws = draws_stack)
}

results <- list(); timing <- list()
stamp <- function(k, r, t0) {
  results[[k]] <<- r; timing[[k]] <<- (proc.time() - t0)[["elapsed"]]
  cat(sprintf("  ATE %7.3f  (SE %.3f)  [%.0f sec]%s\n", r$ate, r$ate_se,
      timing[[k]], if (!is.null(r$fmi)) sprintf("  FMI %.2f", r$fmi) else ""))
}

# ---- 1. complete case ------------------------------------------------
cat(sprintf("Complete case (n = %d)...\n", length(cc_idx))); t0 <- proc.time()
stamp("cc", summarise(run_bart(X, W, Y, cc_idx)), t0)

# ---- 2. MICE-rf over the whole data frame ----------------------------
if (!has_flag("--skip-mice")) {
  suppressPackageStartupMessages(library(mice))
  cat("MICE-rf (covariates, treatment and outcome jointly)...\n"); t0 <- proc.time()
  imp_df <- data.frame(X, W = factor(W, levels = c(0, 1)), Y = Y)
  meth <- setNames(rep("", ncol(imp_df)), colnames(imp_df))
  for (nm in colnames(imp_df)) if (anyNA(imp_df[[nm]])) meth[[nm]] <- "rf"
  cat(sprintf("  imputing: %s\n",
              paste(names(meth)[nzchar(meth)], collapse = ", ")))
  imp <- mice::mice(imp_df, m = M, method = meth, printFlag = FALSE)

  tm <- matrix(NA_real_, M, n_test); vm <- matrix(NA_real_, M, n_test)
  va <- numeric(M); per_k <- max(1L, N_KEEP %/% M); stack <- vector("list", M)
  # Imputed values themselves, for the diagnostics in 07_*.R.
  mice_W <- matrix(NA_integer_, M, length(miss_w))
  mice_Y <- matrix(NA_real_,    M, length(miss_y))
  for (k in seq_len(M)) {
    cm <- mice::complete(imp, k)
    Xk <- as.matrix(cm[, colnames(X)])
    dr <- run_bart(Xk, as.integer(as.character(cm$W)), cm$Y, seq_len(n))
    tm[k, ] <- colMeans(dr); vm[k, ] <- apply(dr, 2, var); va[k] <- var(rowMeans(dr))
    stack[[k]] <- thin_draws(dr, per_k)
    mice_W[k, ] <- as.integer(as.character(cm$W))[miss_w]
    mice_Y[k, ] <- cm$Y[miss_y]
  }
  stamp("mice_rf", pool_mi(tm, vm, va, do.call(rbind, stack)), t0)
}

# ---- 3. BOPiT --------------------------------------------------------
cat("BOPiT (five blocks)...\n"); t0 <- proc.time()
set.seed(seed_arg + 1000L)
Sigma_beta <- diag(10, p + 1L); SigInv <- solve(Sigma_beta)

# Initialisation from complete-case fits: sharpened q for the treatment,
# arm-specific means for the outcome, conditional means for covariates.
X_init <- X
for (j in x_cols) {
  obs_j <- !is.na(X[, j])
  X_init[!obs_j, j] <- if (is_bin[j]) rbinom(sum(!obs_j), 1L, mean(X[obs_j, j]))
                       else mean(X[obs_j, j])
}
fit_idx <- which(!is.na(W) & !is.na(Y))
ps0 <- glm(W ~ ., data = data.frame(W = W[!is.na(W)],
                                    X_init[!is.na(W), , drop = FALSE]),
           family = binomial(link = "probit"))
e0 <- predict(ps0, newdata = as.data.frame(X_init), type = "response")
b1 <- dbarts::bart(x.train = X_init[fit_idx[W[fit_idx] == 1], , drop = FALSE],
                   y.train = Y[fit_idx[W[fit_idx] == 1]], x.test = X_init,
                   ndpost = n_bart_draws, nskip = n_bart_skip, ntree = n_trees,
                   verbose = FALSE)
b0 <- dbarts::bart(x.train = X_init[fit_idx[W[fit_idx] == 0], , drop = FALSE],
                   y.train = Y[fit_idx[W[fit_idx] == 0]], x.test = X_init,
                   ndpost = n_bart_draws, nskip = n_bart_skip, ntree = n_trees,
                   verbose = FALSE)
mu1 <- colMeans(b1$yhat.test); mu0 <- colMeans(b0$yhat.test)
sig <- mean(c(b1$sigma, b0$sigma))
q1 <- e0 * dnorm(Y, mu1, sig); q0 <- (1 - e0) * dnorm(Y, mu0, sig)
den <- q1 + q0
q_init <- ifelse(is.na(Y) | den < .Machine$double.eps, e0, q1 / den)
W_init <- W
W_init[miss_w] <- rbinom(length(miss_w), 1L,
                         pmin(pmax(q_init[miss_w], 0.05), 0.95))
Y_init <- Y
if (length(miss_y)) {
  mu_i <- ifelse(W_init == 1, mu1, mu0)
  Y_init[miss_y] <- mu_i[miss_y] + rnorm(length(miss_y), 0, sig)
}

g <- gibbs_init(X_train = X_init, Y_train = Y_init, W_train = W,
                n_trees = n_trees, n_burnin = 200L, nu = 3, k = 2,
                Sigma_beta = Sigma_beta, seed = seed_arg + 1000L,
                W_init = W_init)
sampler <- g$sampler; beta <- g$beta; t_star <- g$t_star
V_bar <- g$V_bar; X_prob <- g$X_probit; W_col <- p + 1L
X_cur <- X_init; Y_cur <- Y_init; cov_gamma <- vector("list", p)

# ---- ICIN indicator models and covariate-chain parameters (flags only) ----
ind_models <- c("bweight", "breastfed", "afqt")      # sex, mom_coll: unmodelled
if (icin) {
  ystd  <- c(mean(Y, na.rm = TRUE), sd(Y, na.rm = TRUE))
  R_x   <- lapply(setNames(ind_models, ind_models),
                  function(nm) as.integer(!is.na(X[, nm])))
  specs <- ind_specs(as.integer(!is.na(W)), as.integer(!is.na(Y)), R_x,
                     setNames(match(ind_models, colnames(X)), ind_models))
  ytil0 <- (Y_cur - ystd[1]) / ystd[2]
  psis  <- lapply(specs, function(sp) ind_init(sp, X_cur, t_star, ytil0))
  which_y <- c("w", ind_models)       # models containing y  (Block 2)
  which_w <- c("y", ind_models)       # models containing w  (Block 4)
  psi_draws <- lapply(psis, function(v) matrix(NA_real_, 0, length(v)))
  y_acc <- 0L; y_tot <- 0L
} else {
  specs <- NULL; psis <- NULL; ystd <- NULL
}
cov_par <- vector("list", p)
if (chain_fix) for (k in x_cols) cov_par[[k]] <- if (is_bin[k])
  list(gamma = cov_model_update_binary(X_cur, k, NULL, incomplete = x_cols)$gamma) else
  cov_model_update_continuous_g(X_cur, k, incomplete = x_cols)[c("gamma", "sigma")]

tau_draws <- matrix(NA_real_, n_iter, n_test)
mh_acc <- 0L; mh_tot <- 0L; trace_flip <- numeric(n_iter + n_burnin)

# Imputation draws. Every post-burn-in sweep is a completed data set, so the
# diagnostics get a genuine posterior for each imputed value rather than the
# M point values a sequential imputation would supply. Thinned to N_KEEP to
# keep the saved object a sensible size.
keep_at <- unique(round(seq(n_burnin + 1L, n_burnin + n_iter, length.out = N_KEEP)))
kpos <- setNames(seq_along(keep_at), keep_at)
imp_W <- matrix(NA_integer_, length(keep_at), length(miss_w))
imp_Y <- matrix(NA_real_,    length(keep_at), length(miss_y))
imp_X <- lapply(x_cols, function(j) matrix(NA_real_, length(keep_at), length(x_miss[[j]])))
names(imp_X) <- colnames(X)[x_cols]
beta_draws <- matrix(NA_real_, length(keep_at), p + 1L)

# POSTERIOR PREDICTIVE REPLICATES on the OBSERVED units. At each retained
# sweep we re-draw the values we actually know, exactly as the sampler would
# have imputed them had they been missing, and keep them for comparison with
# the truth. Unlike the stratified comparison, this check does not rest on
# MAR: it only ever compares the model against data in hand.
#
#   Y_rep  outcome drawn from the current surface for units with Y observed
#   q_obs  the sharpened P(W = 1) the OMIT step would have used for units
#          with W observed; comparing it to the realised W is a calibration
#          check on the imputation mechanism itself
obs_y_idx <- setdiff(seq_len(n), miss_y)
obs_w_idx <- setdiff(seq_len(n), miss_w)
Y_rep <- matrix(NA_real_, length(keep_at), length(obs_y_idx))
q_obs <- matrix(NA_real_, length(keep_at), length(obs_w_idx))
# Trace of the whole imputed treated count, not just the flip rate -- this is
# what would flatline in an absorbing state.
trace_nW <- numeric(n_iter + n_burnin)

for (s in seq_len(n_burnin + n_iter)) {
  if (s %% 500 == 0) cat(sprintf("    iter %d / %d\n", s, n_burnin + n_iter))
  t_prev <- t_star
  update_bart_treatment(sampler, t_star, W_col)
  bout <- bart_sweep(sampler, X_cur)
  mu_1 <- bout$mu_hat_1; mu_0 <- bout$mu_hat_0

  if (length(miss_y)) {                                   # outcome block
    mu_c <- ifelse(t_star == 1, mu_1, mu_0)
    if (icin) {
      yb <- y_block_icin(Y_cur, miss_y, mu_c, bout$sigma, specs, psis, which_y,
                         X_cur, t_star, ystd)
      Y_cur <- yb$Y_cur
      y_acc <- y_acc + yb$n_accept; y_tot <- y_tot + length(miss_y)
    } else {
      Y_cur[miss_y] <- mu_c[miss_y] + rnorm(length(miss_y), 0, bout$sigma)
    }
    sampler$setResponse(Y_cur)
  }

  for (j in x_cols) {                                     # covariate blocks
    extra <- NULL
    if (icin || chain_fix) {
      own <- colnames(X)[j]
      extra <- x_extra_logf(j, X_cur, t_star, Y_cur, specs, psis,
                            if (icin) setdiff(names(specs), own) else character(0),
                            ystd, chain_fix, x_cols, is_bin, cov_par)
    }
    if (is_bin[j]) {
      cm <- cov_model_update_binary(X_cur, j, cov_gamma[[j]], incomplete = x_cols)
      cov_gamma[[j]] <- cm$gamma
      if (chain_fix) cov_par[[j]] <- list(gamma = cm$gamma)
      xb <- if (is.null(extra))
        x_block_binary(sampler, X_cur, j, x_miss[[j]], t_star, Y_cur,
                       X_prob, beta, bout$sigma, cm$p, mu_1, mu_0) else
        x_block_binary_extra(sampler, X_cur, j, x_miss[[j]], t_star, Y_cur,
                             X_prob, beta, bout$sigma, cm$p, mu_1, mu_0, extra)
    } else {
      cm <- if (chain_fix) cov_model_update_continuous_g(X_cur, j, incomplete = x_cols)
            else cov_model_update_continuous(X_cur, j, incomplete = x_cols)
      if (chain_fix) cov_par[[j]] <- list(gamma = cm$gamma, sigma = cm$sigma)
      xb <- if (is.null(extra))
        x_block_continuous(sampler, X_cur, j, x_miss[[j]], t_star, Y_cur,
                           X_prob, beta, bout$sigma, cm$mu, cm$sd, mu_1, mu_0) else
        x_block_continuous_extra(sampler, X_cur, j, x_miss[[j]], t_star, Y_cur,
                                 X_prob, beta, bout$sigma, cm$mu, cm$sd, mu_1, mu_0,
                                 extra)
      mh_acc <- mh_acc + xb$n_accept; mh_tot <- mh_tot + length(x_miss[[j]])
    }
    X_cur <- xb$X_cur; X_prob <- xb$X_probit
    mu_1 <- xb$mu_hat_1; mu_0 <- xb$mu_hat_0
    V_bar <- recompute_V_bar(X_prob, SigInv)
  }

  t_star <- if (icin)
    omit_step_icin(Y_cur, X_prob, mu_1, mu_0, bout$sigma, beta, miss_w, t_star,
                   specs, psis, which_w, X_cur, ystd) else
    omit_step(Y_cur, X_prob, mu_1, mu_0, bout$sigma, beta, miss_w, t_star)
  z    <- draw_z(t_star, X_prob, beta)
  beta <- draw_beta(z, X_prob, V_bar)

  if (icin) {                                             # Block 6: indicators
    ytil <- (Y_cur - ystd[1]) / ystd[2]
    for (k in names(specs))
      psis[[k]] <- ind_update(specs[[k]], psis[[k]], X_cur, t_star, ytil)
  }

  trace_flip[s] <- mean(t_star[miss_w] != t_prev[miss_w])
  trace_nW[s]   <- sum(t_star[miss_w])
  if (s > n_burnin) tau_draws[s - n_burnin, ] <- eval_cate(sampler, X_test)
  if (!is.na(kpos[as.character(s)])) {
    r <- kpos[as.character(s)]
    imp_W[r, ] <- t_star[miss_w]
    if (length(miss_y)) imp_Y[r, ] <- Y_cur[miss_y]
    for (j in x_cols) imp_X[[colnames(X)[j]]][r, ] <- X_cur[x_miss[[j]], j]
    beta_draws[r, ] <- beta
    if (icin) for (k in names(psis)) psi_draws[[k]] <- rbind(psi_draws[[k]], psis[[k]])

    mu_c <- ifelse(t_star == 1, mu_1, mu_0)
    Y_rep[r, ] <- rnorm(length(obs_y_idx), mu_c[obs_y_idx], bout$sigma)

    # Same construction as omit_step(), evaluated at the observed-W units.
    xb <- as.numeric(X_prob[obs_w_idx, , drop = FALSE] %*% beta)
    l1 <- dnorm(Y_cur[obs_w_idx], mu_1[obs_w_idx], bout$sigma) * pnorm(xb)
    l0 <- dnorm(Y_cur[obs_w_idx], mu_0[obs_w_idx], bout$sigma) * pnorm(-xb)
    den <- l1 + l0
    q_obs[r, ] <- ifelse(den < .Machine$double.eps, pnorm(xb), l1 / den)
  }
}
stamp("bopit", summarise(tau_draws), t0)
cat(sprintf("  mixing: flip rate %.3f | MH acceptance %.3f\n",
            mean(trace_flip[(n_burnin+1):(n_burnin+n_iter)]),
            if (mh_tot > 0) mh_acc/mh_tot else NA_real_))
if (icin) {
  cat(sprintf("  ICIN: outcome MH acceptance %.3f\n", y_acc / max(y_tot, 1L)))
  for (k in names(psi_draws)) {
    pm <- colMeans(psi_draws[[k]])
    cat(sprintf("  psi_%s: %s\n", k, paste(sprintf("%+.2f", pm), collapse = " ")))
  }
}

# ---- output ----------------------------------------------------------
imputations <- list(
  miss_w = miss_w, miss_y = miss_y, x_miss = x_miss[x_cols],
  bopit = list(W = imp_W, Y = imp_Y, X = imp_X, beta = beta_draws,
               trace_nW = trace_nW, trace_flip = trace_flip,
               n_burnin = n_burnin,
               Y_rep = Y_rep, obs_y_idx = obs_y_idx,
               q_obs = q_obs, obs_w_idx = obs_w_idx),
  mice = if (exists("mice_W")) list(W = mice_W, Y = mice_Y) else NULL,
  observed = list(W = W, Y = Y, X = X))

saveRDS(list(results = results, timing = timing, n = n, n_test = n_test,
             imputations = imputations,
             n_cc = length(cc_idx), test_idx = test_idx,
             frac_miss_w = mean(is.na(W)), frac_miss_y = mean(is.na(Y)),
             afqt = d$afqt[test_idx], covs = colnames(X),
             mh_accept = if (mh_tot > 0) mh_acc/mh_tot else NA_real_,
             flip_rate = mean(trace_flip[(n_burnin+1):(n_burnin+n_iter)]),
             icin = if (icin) list(psi_draws = psi_draws, specs_cols = lapply(specs,
                      function(sp) colnames(ind_design(sp, X_cur[1:2, , drop = FALSE],
                                                       t_star[1:2], c(0, 0)))),
                      y_accept = y_acc / max(y_tot, 1L)) else NULL,
             settings = list(M = M, n_iter = n_iter, n_burnin = n_burnin,
                             quick = quick, seed = seed_arg,
                             icin = icin, chain_fix = chain_fix)),
        file.path(outdir, sprintf("nlsy_methods_seed%d%s%s%s.rds", seed_arg,
                                  if (icin) "_icin" else "",
                                  if (chain_fix) "_chain" else "",
                                  if (quick) "_quick" else "")))

lab <- c(cc = "Complete Case", mice_rf = "MICE-rf", bopit = "BOPiT")
cat("\n"); cat(sprintf("%-16s %9s %9s\n", "Method", "ATE", "(SE)"))
cat(strrep("-", 36), "\n")
for (k in names(lab)) if (!is.null(results[[k]]))
  cat(sprintf("%-16s %9.3f %9.3f\n", lab[k], results[[k]]$ate, results[[k]]$ate_se))
cat(sprintf("\nn = %d fitted (CC: %d), CATE at %d complete-covariate children.\n",
            n, length(cc_idx), n_test))
