# run_replicate.R
# -------------------------------------------------------
# Single Monte Carlo replicate for the BART analysis
# model comparison. Called by the SLURM array job with:
#
#   Rscript run_replicate.R --seed <int> --outdir <path>
#
# The paper's Sec. 4 design (n = 500 training units) uses the split-sample
# test set (test_idx = 501:1000) and needs both flags:
#   --test-set ../data/test_set_n500_split_2026-04-01.rds --paper-n500
#
# Each replicate:
#   1. Loads the fixed canonical test set (test_set.rds)
#   2. Draws fresh training data using --seed
#   3. Runs all 8 methods (BART analysis model throughout)
#   4. Saves a tiny .rds with only mses + coverages
#
# Methods:
#   oracle, cc, omit_lm, omit_correct, omit_bart,
#   gibbs_bart, mice_rf_noY, mice_rf_withY
#
# Output per replicate (~1-2 KB):
#   <outdir>/rep_<seed>.rds
#     list(seed, mses, coverages)
# -------------------------------------------------------

suppressPackageStartupMessages({
  library(methods)
})

# -------------------------------------------------------
# Parse command-line arguments
# -------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)

get_arg <- function(flag, default = NULL) {
  idx <- which(args == flag)
  if (length(idx) == 0) {
    if (is.null(default)) stop(sprintf("Required argument %s missing", flag))
    return(default)
  }
  args[idx + 1]
}

seed   <- as.integer(get_arg("--seed"))
outdir <- get_arg("--outdir", "results")
# Optional: also write diag_<seed>.rds (per-sweep traces of the cold and
# sharpened chains) in the format aggregate_diag.R reads
diag_outdir <- get_arg("--diag-outdir", "")
test_set_path <- get_arg("--test-set", "../data/test_set.rds")
paper_n500    <- "--paper-n500" %in% args
if (nzchar(diag_outdir)) dir.create(diag_outdir, recursive = TRUE, showWarnings = FALSE)

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# Skip if already completed (allows safe resubmission)
out_file <- file.path(outdir, sprintf("rep_%04d.rds", seed))
if (file.exists(out_file)) {
  cat(sprintf("[seed=%d] Already exists, skipping.\n", seed))
  quit(save = "no", status = 0)
}

cat(sprintf("[seed=%d] Starting replicate\n", seed))
t_start <- proc.time()

# -------------------------------------------------------
# Load shared code and fixed test set
# -------------------------------------------------------
source("helpers.R")
source("model_spec.R")
source("gibbs_helpers.R")
source("gibbs_spec.R")

# test_set.rds lives one level up in data/
test_set <- readRDS(test_set_path)
X_test   <- test_set$X_test
tau_test <- test_set$tau_test

# -------------------------------------------------------
# Draw fresh training data for this replicate
# -------------------------------------------------------
set.seed(seed)
data   <- generate_data(dgp_spec, seed = seed)

X      <- data$X
Y      <- data$Y
W_full <- data$W_full
W_obs  <- data$W_obs

# Training split: use all non-test units as training.
# We identify training units as those whose row indices do
# not appear in the fixed test set.
# The test set is a separate draw (generate_test_set.R), so every unit of this
# replicate's draw is a training unit. A test_set.rds carrying test_idx is the
# old split-sample file, which halves training to n = 500: refuse it unless
# --paper-n500 asks for that design (the paper's Sec. 4).
if (!is.null(test_set$test_idx) && !paper_n500)
  stop("test_set.rds has test_idx (old split-sample file); regenerate it ",
       "with generate_test_set.R --force, or pass --paper-n500")
all_idx   <- seq_len(nrow(X))
train_idx <- setdiff(all_idx, test_set$test_idx)

X_train  <- X[train_idx, , drop = FALSE]
Y_train  <- Y[train_idx]
W_train  <- W_obs[train_idx]    # contains NAs
W_full_train <- W_full[train_idx]

miss_rate <- mean(is.na(W_train))
cat(sprintf("[seed=%d] Train n=%d  Miss rate=%.1f%%\n",
            seed, length(train_idx), 100 * miss_rate))

# -------------------------------------------------------
# BART settings (from gibbs_spec.R)
# -------------------------------------------------------
n_draws_bart  <- 200L
n_burnin_bart <- 200L

# -------------------------------------------------------
# Imputation helpers (self-contained, no external state)
# -------------------------------------------------------

run_omit_impute <- function(outcome_model) {
  miss_idx <- which(is.na(W_train))
  cc       <- !is.na(W_train)
  X_cc <- X_train[cc, ]; Y_cc <- Y_train[cc]; W_cc <- W_train[cc]
  df_cc <- as.data.frame(cbind(X_cc, Y = Y_cc, W = W_cc))

  ps_fit <- glm(W ~ X2, data = df_cc, family = binomial(link = "probit"))
  e_hat  <- predict(ps_fit, newdata = as.data.frame(X_train), type = "response")

  if (outcome_model == "lm") {
    out_fit   <- lm(Y ~ . * W, data = df_cc)
    sigma_hat <- summary(out_fit)$sigma
    mu1 <- predict(out_fit, newdata = as.data.frame(cbind(X_train, W = 1)))
    mu0 <- predict(out_fit, newdata = as.data.frame(cbind(X_train, W = 0)))

  } else if (outcome_model == "correct") {
    mu1       <- 2 + X_train[, "X1"] + beta_y * X_train[, "X2"]^2
    mu0       <- 1 + X_train[, "X1"] +          X_train[, "X2"]^2
    sigma_hat <- sigma_y

  } else if (outcome_model == "bart") {
    X_cc1 <- X_cc[W_cc == 1, , drop = FALSE]; Y_cc1 <- Y_cc[W_cc == 1]
    X_cc0 <- X_cc[W_cc == 0, , drop = FALSE]; Y_cc0 <- Y_cc[W_cc == 0]
    b1 <- dbarts::bart(x.train = X_cc1, y.train = Y_cc1,
                       x.test  = X_train, ndpost = 400, nskip = 100,
                       ntree = 200, verbose = FALSE)
    b0 <- dbarts::bart(x.train = X_cc0, y.train = Y_cc0,
                       x.test  = X_train, ndpost = 400, nskip = 100,
                       ntree = 200, verbose = FALSE)
    mu1       <- colMeans(b1$yhat.test)
    mu0       <- colMeans(b0$yhat.test)
    sigma_hat <- mean(c(b1$sigma, b0$sigma))
  }

  q1    <- e_hat * dnorm(Y_train, mu1, sigma_hat)
  q0    <- (1 - e_hat) * dnorm(Y_train, mu0, sigma_hat)
  q_hat <- q1 / (q1 + q0)
  q_hat[is.nan(q_hat)] <- e_hat[is.nan(q_hat)]

  lapply(seq_len(m), function(k) {
    W_k <- W_train
    W_k[miss_idx] <- rbinom(length(miss_idx), 1L, q_hat[miss_idx])
    W_k
  })
}

run_mice_impute <- function(useY) {
  library(mice)
  miss_idx <- which(is.na(W_train))
  imp_df <- if (useY) {
    as.data.frame(cbind(X_train, Y = Y_train, W = W_train))
  } else {
    as.data.frame(cbind(X_train, W = W_train))
  }
  imp_df[["W"]] <- factor(imp_df[["W"]], levels = c(0, 1))
  meth <- setNames(rep("", ncol(imp_df)), colnames(imp_df))
  meth[["W"]] <- "rf"
  imp <- mice(imp_df, m = m, method = meth, printFlag = FALSE)
  lapply(seq_len(m), function(k) {
    comp <- complete(imp, k)
    W_k  <- W_train
    W_k[miss_idx] <- as.integer(as.character(comp[["W"]]))[miss_idx]
    W_k
  })
}

# -------------------------------------------------------
# BART analysis on a single completed dataset
# -------------------------------------------------------
run_bart <- function(W_complete, X_tr = X_train, Y_tr = Y_train) {
  n_test <- nrow(X_test)
  test_both <- rbind(data.frame(X_test, W = 1),
                     data.frame(X_test, W = 0))
  fit <- dbarts::bart(
    x.train   = data.frame(X_tr, W = as.numeric(W_complete)),
    y.train   = Y_tr,
    x.test    = test_both,
    ndpost    = n_draws_bart,
    nskip     = n_burnin_bart,
    ntree     = n_trees,
    verbose   = FALSE,
    keeptrees = FALSE
  )
  pred1   <- fit$yhat.test[, seq_len(n_test),          drop = FALSE]
  pred0   <- fit$yhat.test[, seq_len(n_test) + n_test, drop = FALSE]
  pred1 - pred0   # n_draws x n_test CATE draw matrix
}

# -------------------------------------------------------
# Pool M BART fits via Rubin's rules -> mse + coverage
# -------------------------------------------------------
pool_bart_mi <- function(W_list) {
  M       <- length(W_list)
  n_test  <- nrow(X_test)
  tau_bar_mat <- matrix(NA_real_, M, n_test)
  var_mat     <- matrix(NA_real_, M, n_test)

  for (k in seq_len(M)) {
    draws         <- run_bart(W_list[[k]])
    tau_bar_mat[k, ] <- colMeans(draws)
    var_mat[k, ]     <- apply(draws, 2, var)
  }

  tau_hat  <- colMeans(tau_bar_mat)
  W_bar    <- colMeans(var_mat)
  B        <- apply(tau_bar_mat, 2, var)
  T_var    <- W_bar + (1 + 1 / M) * B
  df_rubin <- (M - 1) * (1 + W_bar / ((1 + 1 / M) * B))^2

  mse      <- mean((tau_hat - tau_test)^2)
  coverage <- cate_coverage(tau_hat, sqrt(T_var), tau_test, df = df_rubin)
  c(mse = mse, coverage = coverage)
}

# Single BART fit -> mse + coverage via empirical quantiles
single_bart_result <- function(W_complete, X_tr = X_train, Y_tr = Y_train) {
  draws    <- run_bart(W_complete, X_tr, Y_tr)
  tau_hat  <- colMeans(draws)
  ci_lower <- apply(draws, 2, quantile, 0.025)
  ci_upper <- apply(draws, 2, quantile, 0.975)
  mse      <- mean((tau_hat - tau_test)^2)
  coverage <- mean(tau_test >= ci_lower & tau_test <= ci_upper)
  c(mse = mse, coverage = coverage)
}

# -------------------------------------------------------
# Run all methods
# -------------------------------------------------------

# 1. Oracle
cat(sprintf("[seed=%d] Oracle\n", seed))
res_oracle <- single_bart_result(W_full_train,
                                  X_tr = X_train,
                                  Y_tr = Y_train)

# 2. Complete Case
cat(sprintf("[seed=%d] Complete Case\n", seed))
cc_idx <- !is.na(W_train)
res_cc <- single_bart_result(W_train[cc_idx],
                              X_tr = X_train[cc_idx, ],
                              Y_tr = Y_train[cc_idx])

# 3. OMIT:lm
cat(sprintf("[seed=%d] OMIT:lm\n", seed))
res_omit_lm <- pool_bart_mi(run_omit_impute("lm"))

# 4. OMIT:Correct
cat(sprintf("[seed=%d] OMIT:Correct\n", seed))
res_omit_correct <- pool_bart_mi(run_omit_impute("correct"))

# 5. OMIT:BART
cat(sprintf("[seed=%d] OMIT:BART\n", seed))
res_omit_bart <- pool_bart_mi(run_omit_impute("bart"))

# 6. Gibbs:BART  (missing treatments — existing method)
cat(sprintf("[seed=%d] Gibbs:BART\n", seed))
set.seed(seed + 1000L)
gibbs_obj  <- gibbs_init(
  X_train    = X_train,
  Y_train    = Y_train,
  W_train    = W_train,
  n_trees    = n_trees,
  n_burnin   = n_burnin,
  nu         = nu_bart,
  k          = k_bart,
  Sigma_beta = Sigma_beta,
  seed       = seed + 1000L
)

g_sampler  <- gibbs_obj$sampler
g_beta     <- gibbs_obj$beta
g_t_star   <- gibbs_obj$t_star
g_miss_idx <- gibbs_obj$miss_idx
g_V_bar    <- gibbs_obj$V_bar
g_X_probit <- gibbs_obj$X_probit
g_W_col    <- ncol(X_train) + 1L

tau_draws_gibbs <- matrix(NA_real_, n_iter, nrow(X_test))
n_tot <- n_gibbs_burnin + n_iter
tr_cold <- data.frame(sweep = seq_len(n_tot), count = NA_integer_, flip = NA_real_,
                      sigma = NA_real_, mean_cate = NA_real_)

for (s in seq_len(n_gibbs_burnin + n_iter)) {
  t_old <- g_t_star[g_miss_idx]
  update_bart_treatment(g_sampler, g_t_star, g_W_col)
  bout     <- bart_sweep(g_sampler, X_train)
  g_t_star <- omit_step(Y_train, g_X_probit,
                         bout$mu_hat_1, bout$mu_hat_0,
                         bout$sigma, g_beta, g_miss_idx, g_t_star)
  g_z      <- draw_z(g_t_star, g_X_probit, g_beta)
  g_beta   <- draw_beta(g_z, g_X_probit, g_V_bar)
  tr_cold$count[s] <- sum(g_t_star[g_miss_idx])
  tr_cold$flip[s]  <- mean(g_t_star[g_miss_idx] != t_old)
  tr_cold$sigma[s] <- bout$sigma
  if (s > n_gibbs_burnin) {
    tau_draws_gibbs[s - n_gibbs_burnin, ] <- eval_cate(g_sampler, X_test)
    tr_cold$mean_cate[s] <- mean(tau_draws_gibbs[s - n_gibbs_burnin, ])
  }
}

tau_hat_gibbs <- colMeans(tau_draws_gibbs)
ci_lo <- apply(tau_draws_gibbs, 2, quantile, 0.025)
ci_hi <- apply(tau_draws_gibbs, 2, quantile, 0.975)
mse_gibbs_bart      <- mean((tau_hat_gibbs - tau_test)^2)
coverage_gibbs_bart <- mean(tau_test >= ci_lo & tau_test <= ci_hi)
rm(tau_draws_gibbs); gc()

# 6a. Gibbs:BART (clipped)  — same chain structure but with
#     q_hat clipped to [0.05, 0.95] in the OMIT step.
#     Uses omit_step_clip() from gibbs_helpers.R.
#     Separate seed so the two Gibbs chains are independent.
cat(sprintf("[seed=%d] Gibbs:BART (clipped)\n", seed))
set.seed(seed + 3000L)
gibbs_clip <- gibbs_init(
  X_train    = X_train,
  Y_train    = Y_train,
  W_train    = W_train,
  n_trees    = n_trees,
  n_burnin   = n_burnin,
  nu         = nu_bart,
  k          = k_bart,
  Sigma_beta = Sigma_beta,
  seed       = seed + 3000L
)

gc_sampler  <- gibbs_clip$sampler
gc_beta     <- gibbs_clip$beta
gc_t_star   <- gibbs_clip$t_star
gc_miss_idx <- gibbs_clip$miss_idx
gc_V_bar    <- gibbs_clip$V_bar
gc_X_probit <- gibbs_clip$X_probit
gc_W_col    <- ncol(X_train) + 1L

tau_draws_clip <- matrix(NA_real_, n_iter, nrow(X_test))

for (s in seq_len(n_gibbs_burnin + n_iter)) {
  update_bart_treatment(gc_sampler, gc_t_star, gc_W_col)
  bout_c    <- bart_sweep(gc_sampler, X_train)
  gc_t_star <- omit_step_clip(Y_train, gc_X_probit,
                               bout_c$mu_hat_1, bout_c$mu_hat_0,
                               bout_c$sigma, gc_beta, gc_miss_idx, gc_t_star)
  gc_z      <- draw_z(gc_t_star, gc_X_probit, gc_beta)
  gc_beta   <- draw_beta(gc_z, gc_X_probit, gc_V_bar)
  if (s > n_gibbs_burnin)
    tau_draws_clip[s - n_gibbs_burnin, ] <- eval_cate(gc_sampler, X_test)
}

tau_hat_clip <- colMeans(tau_draws_clip)
ci_lo_clip   <- apply(tau_draws_clip, 2, quantile, 0.025)
ci_hi_clip   <- apply(tau_draws_clip, 2, quantile, 0.975)
mse_gibbs_clip      <- mean((tau_hat_clip - tau_test)^2)
coverage_gibbs_clip <- mean(tau_test >= ci_lo_clip & tau_test <= ci_hi_clip)
rm(tau_draws_clip); gc()

# 6b. Gibbs:Oracle  (complete W — no imputation step)
# Identical sampler but W_train is fully observed.
# The OMIT step is skipped: t_star never changes from W_full_train.
# This gives the Gibbs ceiling analogous to the BART oracle above.
cat(sprintf("[seed=%d] Gibbs:Oracle\n", seed))
set.seed(seed + 2000L)

# Initialise with full W — no missing treatments
gibbs_obj_ora <- gibbs_init(
  X_train    = X_train,
  Y_train    = Y_train,
  W_train    = W_full_train,   # complete — no NAs
  n_trees    = n_trees,
  n_burnin   = n_burnin,
  nu         = nu_bart,
  k          = k_bart,
  Sigma_beta = Sigma_beta,
  seed       = seed + 2000L
)

go_sampler  <- gibbs_obj_ora$sampler
go_beta     <- gibbs_obj_ora$beta
go_t_star   <- gibbs_obj_ora$t_star   # = W_full_train, no NAs
go_V_bar    <- gibbs_obj_ora$V_bar
go_X_probit <- gibbs_obj_ora$X_probit
go_W_col    <- ncol(X_train) + 1L

tau_draws_ora <- matrix(NA_real_, n_iter, nrow(X_test))

for (s in seq_len(n_gibbs_burnin + n_iter)) {
  # Part 1: BART sweep — t_star is fixed at W_full_train throughout
  update_bart_treatment(go_sampler, go_t_star, go_W_col)
  bout_ora <- bart_sweep(go_sampler, X_train)

  # Part 2: Skip OMIT step — no missing treatments to impute

  # Part 3: Probit update (maintains conjugate beta draws)
  go_z    <- draw_z(go_t_star, go_X_probit, go_beta)
  go_beta <- draw_beta(go_z, go_X_probit, go_V_bar)

  if (s > n_gibbs_burnin)
    tau_draws_ora[s - n_gibbs_burnin, ] <- eval_cate(go_sampler, X_test)
}

tau_hat_ora <- colMeans(tau_draws_ora)
ci_lo_ora   <- apply(tau_draws_ora, 2, quantile, 0.025)
ci_hi_ora   <- apply(tau_draws_ora, 2, quantile, 0.975)
mse_gibbs_oracle      <- mean((tau_hat_ora - tau_test)^2)
coverage_gibbs_oracle <- mean(tau_test >= ci_lo_ora & tau_test <= ci_hi_ora)
rm(tau_draws_ora); gc()

# 6c. Gibbs:BART (warm) -- all parameters initialised at truth
#
# Diagnostic for the rogue-replicate problem. W_init = W_full_train so:
#   - t_star[miss_idx] starts at the true treatment values
#   - probit beta is fit on all n units (not just complete cases)
#   - BART burn-in runs with a warm, correct t_star
# The Gibbs loop then runs the standard omit_step (unclipped).
# If rogues disappear  -> pure initialisation problem.
# If rogues persist    -> structural flaw in the OMIT step itself.
cat(sprintf("[seed=%d] Gibbs:BART (warm)\n", seed))
set.seed(seed + 4000L)
gibbs_warm <- gibbs_init(
  X_train    = X_train,
  Y_train    = Y_train,
  W_train    = W_train,
  n_trees    = n_trees,
  n_burnin   = n_burnin,
  nu         = nu_bart,
  k          = k_bart,
  Sigma_beta = Sigma_beta,
  seed       = seed + 4000L,
  W_init     = W_full_train        # warm start: all parameters at truth
)

gw_sampler  <- gibbs_warm$sampler
gw_beta     <- gibbs_warm$beta
gw_t_star   <- gibbs_warm$t_star
gw_miss_idx <- gibbs_warm$miss_idx
gw_V_bar    <- gibbs_warm$V_bar
gw_X_probit <- gibbs_warm$X_probit
gw_W_col    <- ncol(X_train) + 1L

tau_draws_warm <- matrix(NA_real_, n_iter, nrow(X_test))

for (s in seq_len(n_gibbs_burnin + n_iter)) {
  update_bart_treatment(gw_sampler, gw_t_star, gw_W_col)
  bout_w    <- bart_sweep(gw_sampler, X_train)
  gw_t_star <- omit_step(Y_train, gw_X_probit,
                          bout_w$mu_hat_1, bout_w$mu_hat_0,
                          bout_w$sigma, gw_beta, gw_miss_idx, gw_t_star)
  gw_z      <- draw_z(gw_t_star, gw_X_probit, gw_beta)
  gw_beta   <- draw_beta(gw_z, gw_X_probit, gw_V_bar)
  if (s > n_gibbs_burnin)
    tau_draws_warm[s - n_gibbs_burnin, ] <- eval_cate(gw_sampler, X_test)
}

tau_hat_warm <- colMeans(tau_draws_warm)
ci_lo_warm   <- apply(tau_draws_warm, 2, quantile, 0.025)
ci_hi_warm   <- apply(tau_draws_warm, 2, quantile, 0.975)
mse_gibbs_warm      <- mean((tau_hat_warm - tau_test)^2)
coverage_gibbs_warm <- mean(tau_test >= ci_lo_warm & tau_test <= ci_hi_warm)
rm(tau_draws_warm); gc()

# 6d. Gibbs:BART (init) -- OMIT:BART sharpened initialisation
#
# Uses omit_bart_init() to draw a good starting t_star before gibbs_init().
# This passes W_init to gibbs_init(), so t_star, beta, and BART burn-in
# all start from the OMIT:BART sharpened values rather than a random
# draw from the CC propensity score.
# Hypothesis: this breaks the degenerate absorbing state that causes rogues.
cat(sprintf("[seed=%d] Gibbs:BART (init)\n", seed))
set.seed(seed + 5000L)
W_init_bart <- omit_bart_init(X_train, Y_train, W_train)

gibbs_init_obj <- gibbs_init(
  X_train    = X_train,
  Y_train    = Y_train,
  W_train    = W_train,
  n_trees    = n_trees,
  n_burnin   = n_burnin,
  nu         = nu_bart,
  k          = k_bart,
  Sigma_beta = Sigma_beta,
  seed       = seed + 5000L,
  W_init     = W_init_bart
)

gi_sampler  <- gibbs_init_obj$sampler
gi_beta     <- gibbs_init_obj$beta
gi_t_star   <- gibbs_init_obj$t_star
gi_miss_idx <- gibbs_init_obj$miss_idx
gi_V_bar    <- gibbs_init_obj$V_bar
gi_X_probit <- gibbs_init_obj$X_probit
gi_W_col    <- ncol(X_train) + 1L

tau_draws_ginit <- matrix(NA_real_, n_iter, nrow(X_test))
tr_init <- data.frame(sweep = seq_len(n_tot), count = NA_integer_, flip = NA_real_,
                      sigma = NA_real_, mean_cate = NA_real_)

for (s in seq_len(n_gibbs_burnin + n_iter)) {
  t_old <- gi_t_star[gi_miss_idx]
  update_bart_treatment(gi_sampler, gi_t_star, gi_W_col)
  bout_i    <- bart_sweep(gi_sampler, X_train)
  gi_t_star <- omit_step(Y_train, gi_X_probit,
                          bout_i$mu_hat_1, bout_i$mu_hat_0,
                          bout_i$sigma, gi_beta, gi_miss_idx, gi_t_star)
  gi_z      <- draw_z(gi_t_star, gi_X_probit, gi_beta)
  gi_beta   <- draw_beta(gi_z, gi_X_probit, gi_V_bar)
  tr_init$count[s] <- sum(gi_t_star[gi_miss_idx])
  tr_init$flip[s]  <- mean(gi_t_star[gi_miss_idx] != t_old)
  tr_init$sigma[s] <- bout_i$sigma
  if (s > n_gibbs_burnin) {
    tau_draws_ginit[s - n_gibbs_burnin, ] <- eval_cate(gi_sampler, X_test)
    tr_init$mean_cate[s] <- mean(tau_draws_ginit[s - n_gibbs_burnin, ])
  }
}

tau_hat_ginit <- colMeans(tau_draws_ginit)
ci_lo_ginit   <- apply(tau_draws_ginit, 2, quantile, 0.025)
ci_hi_ginit   <- apply(tau_draws_ginit, 2, quantile, 0.975)
mse_gibbs_init      <- mean((tau_hat_ginit - tau_test)^2)
coverage_gibbs_init <- mean(tau_test >= ci_lo_ginit & tau_test <= ci_hi_ginit)
rm(tau_draws_ginit); gc()

# 7. MICE rf, no Y
cat(sprintf("[seed=%d] MICE rf (no Y)\n", seed))
res_mice_noY <- pool_bart_mi(run_mice_impute(FALSE))

# 8. MICE rf, with Y
cat(sprintf("[seed=%d] MICE rf (with Y)\n", seed))
res_mice_withY <- pool_bart_mi(run_mice_impute(TRUE))

# -------------------------------------------------------
# Null baseline MSE
# -------------------------------------------------------
mse_null <- mean((mean(tau_test) - tau_test)^2)

# -------------------------------------------------------
# Collect results
# NOTE: use plain scalar assignment to avoid .mse/.coverage
# suffixes that arise from named vector extraction c(mse=val)
# -------------------------------------------------------
mses <- c(
  oracle          = res_oracle[["mse"]],
  cc              = res_cc[["mse"]],
  omit_lm         = res_omit_lm[["mse"]],
  omit_correct    = res_omit_correct[["mse"]],
  omit_bart       = res_omit_bart[["mse"]],
  gibbs_oracle    = mse_gibbs_oracle,
  gibbs_bart      = mse_gibbs_bart,
  gibbs_bart_clip = mse_gibbs_clip,
  gibbs_bart_warm = mse_gibbs_warm,
  gibbs_bart_init = mse_gibbs_init,
  mice_rf_noY     = res_mice_noY[["mse"]],
  mice_rf_withY   = res_mice_withY[["mse"]],
  null            = mse_null
)

coverages <- c(
  oracle          = res_oracle[["coverage"]],
  cc              = res_cc[["coverage"]],
  omit_lm         = res_omit_lm[["coverage"]],
  omit_correct    = res_omit_correct[["coverage"]],
  omit_bart       = res_omit_bart[["coverage"]],
  gibbs_oracle    = coverage_gibbs_oracle,
  gibbs_bart      = coverage_gibbs_bart,
  gibbs_bart_clip = coverage_gibbs_clip,
  gibbs_bart_warm = coverage_gibbs_warm,
  gibbs_bart_init = coverage_gibbs_init,
  mice_rf_noY     = res_mice_noY[["coverage"]],
  mice_rf_withY   = res_mice_withY[["coverage"]]
)

t_elapsed <- (proc.time() - t_start)["elapsed"]
cat(sprintf("[seed=%d] Done in %.1f min\n", seed, t_elapsed / 60))

saveRDS(
  list(seed = seed, mses = mses, coverages = coverages,
       miss_rate = miss_rate, n_train = length(train_idx),
       n_test = nrow(X_test), elapsed_sec = t_elapsed),
  out_file
)

if (nzchar(diag_outdir)) {
  saveRDS(
    list(seed     = seed,
         mse      = c(gibbs_bart = mse_gibbs_bart, gibbs_bart_init = mse_gibbs_init),
         coverage = c(gibbs_bart = coverage_gibbs_bart,
                      gibbs_bart_init = coverage_gibbs_init),
         trace    = list(cold = tr_cold, init = tr_init),
         n_miss   = sum(is.na(W_train)),
         n_train  = length(train_idx),
         elapsed_sec = t_elapsed),
    file.path(diag_outdir, sprintf("diag_%d.rds", seed))
  )
}
