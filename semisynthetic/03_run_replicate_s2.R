# 03_run_replicate_s2.R
# -------------------------------------------------------
# One replicate of the STAGE 2 semi-synthetic study (see DESIGN.md, 9-17).
#
#   Real X (MIMIC), synthetic (W, Y) with known tau(x). Any subset of
#   {W, Y, X} may be missing -- the 2^3 factorial. Cells are labelled
#   by a 3-character string (W, Y, X), e.g. "111" = all three missing.
#
# Stage 1's 01_run_replicate.R is deliberately left untouched so the
# published Stage-1 results stay exactly reproducible.
#
# Roster (8 methods; no drop-Y arms, see DESIGN.md 12.3):
#   oracle, cc, omit_correct, omit_bart, omit_posterior_bart,
#   mice_rf_withY, gibbs_oracle, gibbs_init
#
# Usage (from semisynthetic/):
#   Rscript 03_run_replicate_s2.R --seed 1 --cell 111
#   Flags: --outdir results_s2  --beta-tau 4  --sigma 1  --miss-prop 0.3
#          --n-iter 5000  --n-gibbs-burnin 500  --M 20
#          --x-col elixhauser        column subject to missingness
#          --mech age                mechanism driver: age | ins_medicare
#          --skip-mice  --skip-gibbs-oracle
#          --only-gibbs-oracle   run Oracle, CC and Gibbs:Oracle only and save
#                                their metrics (the long-chain Oracle for Sec. 5)
#
# Output: <outdir>/semisyn2_<cell>_seed_<N>.rds
# -------------------------------------------------------

suppressPackageStartupMessages(library(methods))

# --- args ---
args <- commandArgs(trailingOnly = TRUE)
get_arg  <- function(flag, default = NULL) {
  idx <- which(args == flag)
  if (length(idx) == 0) return(default)
  args[idx + 1]
}
has_flag <- function(flag) flag %in% args

seed_arg       <- as.integer(get_arg("--seed", "1"))
cell           <- get_arg("--cell", "111")
outdir         <- get_arg("--outdir", "results_s2")
beta_tau       <- as.numeric(get_arg("--beta-tau", "4"))
sigma_y        <- as.numeric(get_arg("--sigma", "1"))
miss_prop      <- as.numeric(get_arg("--miss-prop", "0.3"))
n_iter         <- as.integer(get_arg("--n-iter", "5000"))
n_gibbs_burnin <- as.integer(get_arg("--n-gibbs-burnin", "500"))
m              <- as.integer(get_arg("--M", "20"))
x_col_name     <- get_arg("--x-col", "elixhauser")
mech_name      <- get_arg("--mech", "age")
skip_mice      <- has_flag("--skip-mice")
skip_gibbs_ora <- has_flag("--skip-gibbs-oracle")
skip_omit      <- has_flag("--skip-omit")      # OMIT methods are not reported in Sec. 5
only_gibbs_ora <- has_flag("--only-gibbs-oracle")
if (only_gibbs_ora) { skip_omit <- TRUE; skip_mice <- TRUE; skip_gibbs_ora <- FALSE }
n_train_arg    <- as.integer(get_arg("--n-train", "2000"))

# ---- cell parsing: "WYX", each 0/1 ----
if (!grepl("^[01]{3}$", cell))
  stop("--cell must be three 0/1 characters in (W, Y, X) order, e.g. 110")
cell_chr <- strsplit(cell, "")[[1]]
miss_W   <- cell_chr[1] == "1"
miss_Y   <- cell_chr[2] == "1"
miss_X   <- cell_chr[3] == "1"

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
out_file <- file.path(outdir, sprintf("semisyn2_%s_seed_%d.rds", cell, seed_arg))
if (file.exists(out_file)) {
  cat(sprintf("[cell=%s seed=%d] Already exists, skipping.\n", cell, seed_arg))
  quit(save = "no", status = 0)
}
cat(sprintf("[cell=%s seed=%d] miss W/Y/X = %s/%s/%s | x-col=%s mech=%s\n",
            cell, seed_arg, miss_W, miss_Y, miss_X, x_col_name, mech_name))
t_start <- proc.time()

# NOTE: Stage 2 deliberately does NOT source ../code/helpers.R. That file is
# the causal-forest / MI toolkit for the original simulation study and loads
# grf and missForest at the top level -- neither of which Stage 2 calls.
# Sourcing it would make every replicate fail on any machine (or cluster
# module) without those packages, for no benefit. Verified: none of the
# functions helpers.R defines are used anywhere in this script.
source("../code/gibbs_helpers.R")
source("gibbs_x_block.R")

# -------------------------------------------------------
# Population, subsample, synthetic (W, Y)
# -------------------------------------------------------
pop <- readRDS("data/population.rds")
n_train <- n_train_arg
if (n_train > length(pop$train_pool_idx))
  stop("--n-train exceeds the training pool (", length(pop$train_pool_idx), " rows)")

set.seed(seed_arg)
train_idx <- sort(sample(pop$train_pool_idx, n_train))
X_true    <- pop$X[train_idx, , drop = FALSE]     # the truth; never shown to methods
X_test    <- pop$X[pop$test_idx, , drop = FALSE]
n_test    <- nrow(X_test)
p         <- ncol(X_true)

if (!x_col_name %in% colnames(X_true))
  stop("--x-col not a covariate: ", x_col_name)
if (!mech_name %in% colnames(X_true))
  stop("--mech not a covariate: ", mech_name)
j_x       <- match(x_col_name, colnames(X_true))
x_is_binary <- all(X_true[, j_x] %in% c(0, 1))

if (miss_X && mech_name == x_col_name)
  stop("mechanism driver and missing column coincide: that is self-masking ",
       "MNAR, not MAR (DESIGN.md 11). Use --mech ins_medicare with --x-col age.")

age_tr  <- X_true[, "age"]
elix_tr <- X_true[, "elixhauser"]
mech_tr <- X_true[, mech_name]

tau_fn    <- function(a) 1 + (beta_tau - 1) * a^2
tau_train <- tau_fn(age_tr)
tau_test  <- tau_fn(X_test[, "age"])

W_full <- rbinom(n_train, 1L, pnorm(pop$alpha_t + pop$gamma_age * age_tr))
mu0_tr <- 1 + elix_tr + age_tr^2
Y_full <- mu0_tr + tau_train * W_full + rnorm(n_train, 0, sigma_y)

# -------------------------------------------------------
# Missingness (MAR, driven by an ALWAYS-OBSERVED covariate)
# -------------------------------------------------------
calib_alpha <- function(score, target_obs)
  optimise(function(a) (mean(pnorm(a + score)) - target_obs)^2,
           interval = c(-8, 8))$minimum

draw_R <- function(slope) {                       # 1 = observed
  score <- slope * mech_tr
  a     <- calib_alpha(score, 1 - miss_prop)
  rbinom(n_train, 1L, pnorm(a + score))
}

# All three indicators are ALWAYS drawn, then masked by the cell flags.
# Two reasons, both important:
#   1. The RNG stream up to this point is then identical across cells, so a
#      given seed produces the same (X, W, Y) AND the same latent R vectors
#      everywhere. Cell 110's R_W is literally cell 100's R_W, which makes
#      the factorial a PAIRED design and sharply cuts the variance of the
#      interaction estimates that carry the Stage-2 claim.
#   2. Without it, cells consume different numbers of draws and every
#      downstream method diverges -- including Oracle, which must be
#      cell-invariant by construction.
R_W_all <- draw_R(0.75)
R_Y_all <- draw_R(0.50)
R_X_all <- draw_R(0.60)
R_W <- if (miss_W) R_W_all else rep(1L, n_train)
R_Y <- if (miss_Y) R_Y_all else rep(1L, n_train)
R_X <- if (miss_X) R_X_all else rep(1L, n_train)

W_obs <- ifelse(R_W == 1L, W_full, NA_integer_)
Y_obs <- ifelse(R_Y == 1L, Y_full, NA_real_)
X_obs <- X_true
X_obs[R_X == 0L, j_x] <- NA_real_

obs_w <- !is.na(W_obs);      miss_w_idx <- which(!obs_w)
obs_y <- !is.na(Y_obs);      miss_y_idx <- which(!obs_y)
obs_x <- !is.na(X_obs[, j_x]); miss_x_idx <- which(!obs_x)
cc_idx <- which(obs_w & obs_y & obs_x)

cat(sprintf("  miss W %.1f%% | miss Y %.1f%% | miss X %.1f%% | complete cases %.1f%%\n",
            100 * mean(!obs_w), 100 * mean(!obs_y), 100 * mean(!obs_x),
            100 * length(cc_idx) / n_train))

# -------------------------------------------------------
# Hyperparameters (match Stage 1)
# -------------------------------------------------------
n_trees       <- 200L
n_burnin_bart <- 200L
n_draws_bart  <- 200L
n_imp_draws   <- 400L        # posterior draws for the b1/b0 imputation models
n_imp_skip    <- 100L
c_beta        <- 10
k_bart        <- 2
nu_bart       <- 3
Sigma_beta    <- diag(c_beta, p + 1L)

# -------------------------------------------------------
# BART analysis helpers
# -------------------------------------------------------
run_bart <- function(X_tr, W_tr, Y_tr) {
  test_both <- rbind(data.frame(X_test, W = 1), data.frame(X_test, W = 0))
  fit <- dbarts::bart(
    x.train = data.frame(X_tr, W = as.numeric(W_tr)), y.train = Y_tr,
    x.test  = test_both, ndpost = n_draws_bart, nskip = n_burnin_bart,
    ntree = n_trees, verbose = FALSE, keeptrees = FALSE)
  fit$yhat.test[, seq_len(n_test), drop = FALSE] -
    fit$yhat.test[, seq_len(n_test) + n_test, drop = FALSE]
}

single_bart_result <- function(X_tr, W_tr, Y_tr) {
  draws <- run_bart(X_tr, W_tr, Y_tr)
  list(tau_hat = colMeans(draws),
       ci_lo   = apply(draws, 2, quantile, 0.025),
       ci_hi   = apply(draws, 2, quantile, 0.975))
}

#' Rubin pooling over M completed datasets.
#' Every Stage-2 MI method imputes rather than drops, so the analysis fit
#' always uses all n_train rows (DESIGN.md 12.3).
pool_bart_mi <- function(X_list, W_list, Y_list) {
  M           <- length(W_list)
  tau_bar_mat <- matrix(NA_real_, M, n_test)
  var_mat     <- matrix(NA_real_, M, n_test)
  for (k in seq_len(M)) {
    draws            <- run_bart(X_list[[k]], W_list[[k]], Y_list[[k]])
    tau_bar_mat[k, ] <- colMeans(draws)
    var_mat[k, ]     <- apply(draws, 2, var)
  }
  tau_hat  <- colMeans(tau_bar_mat)
  W_bar    <- colMeans(var_mat)
  B        <- apply(tau_bar_mat, 2, var)
  T_var    <- W_bar + (1 + 1 / M) * B
  df_rubin <- (M - 1) * (1 + W_bar / ((1 + 1 / M) * B))^2
  crit     <- qt(0.975, df = df_rubin)
  list(tau_hat = tau_hat,
       ci_lo   = tau_hat - crit * sqrt(T_var),
       ci_hi   = tau_hat + crit * sqrt(T_var),
       tau_hat_imputations = tau_bar_mat)
}

#' Sharpened q. Units whose Y is missing cannot be sharpened, so they fall
#' back to the propensity alone.
sharpen_q <- function(e_hat, mu1, mu0, sigma_hat, Y_vec) {
  q1    <- e_hat       * dnorm(Y_vec, mu1, sigma_hat)
  q0    <- (1 - e_hat) * dnorm(Y_vec, mu0, sigma_hat)
  denom <- q1 + q0
  ifelse(is.na(Y_vec) | denom < .Machine$double.eps, e_hat, q1 / denom)
}

draw_W_one <- function(q) {
  W_k <- W_obs
  if (length(miss_w_idx))
    W_k[miss_w_idx] <- rbinom(length(miss_w_idx), 1L, q[miss_w_idx])
  W_k
}

#' Impute missing Y from a (mu1, mu0) surface at the drawn treatment, and keep.
impute_Y_one <- function(W_k, mu1, mu0, sig) {
  Y_k <- Y_obs
  if (length(miss_y_idx)) {
    mu_k <- ifelse(W_k == 1, mu1, mu0)
    Y_k[miss_y_idx] <- mu_k[miss_y_idx] + rnorm(length(miss_y_idx), 0, sig)
  }
  Y_k
}

# =======================================================
# CUT-X PREFIX (DESIGN.md 12.1)
#   Draw M completed X from MICE-rf fitted on the X BLOCK ONLY -- W and Y
#   are not columns of the imputation data frame at all. Information may
#   flow X -> W and X -> Y downstream but never back. That one-directional
#   edge IS the cut.
# =======================================================
cat("Cut-X prefix...\n"); t0 <- proc.time()
if (miss_X) {
  suppressPackageStartupMessages(library(mice))
  imp_x  <- mice(as.data.frame(X_obs), m = m, method = "rf", printFlag = FALSE)
  X_list <- lapply(seq_len(m), function(k) as.matrix(complete(imp_x, k)))
  cat(sprintf("  %d completed X drawn (%.0f sec)\n", m,
              (proc.time() - t0)[["elapsed"]]))
} else {
  X_list <- rep(list(X_obs), m)             # no missingness: all draws identical
  cat("  X fully observed -- prefix is a no-op\n")
}
# When X is fully observed every X_k is the same matrix, so the imputation
# models below are fitted ONCE and shared, exactly as in Stage 1. When X is
# missing they are refitted per imputation so X uncertainty propagates.
n_xfit <- if (miss_X) m else 1L
x_of   <- function(k) X_list[[if (miss_X) k else 1L]]

# -------------------------------------------------------
# 1. Oracle
# -------------------------------------------------------
cat("Running Oracle (BART)...\n"); t0 <- proc.time()
# Seeded explicitly so the Oracle is byte-identical across all eight cells
# for a given replicate: it never sees missingness, so any cell-to-cell
# variation in it would be pure noise inflating the factorial baseline.
set.seed(seed_arg + 5000L)
res_oracle <- single_bart_result(X_true, W_full, Y_full)
cat(sprintf("  done (%.0f sec)\n", (proc.time() - t0)[["elapsed"]]))

# -------------------------------------------------------
# 2. Complete Case (drop units missing W, Y, or X)
# -------------------------------------------------------
cat("Running Complete Case...\n"); t0 <- proc.time()
res_cc <- single_bart_result(X_obs[cc_idx, , drop = FALSE],
                             W_obs[cc_idx], Y_obs[cc_idx])
cat(sprintf("  done (%.0f sec)\n", (proc.time() - t0)[["elapsed"]]))

# -------------------------------------------------------
# Imputation models, per completed X_k
#   Shared by OMIT:BART and OMIT:Posterior:BART (as in Stage 1), so the
#   b1/b0 fits are paid for once even though two methods consume them.
# -------------------------------------------------------
cat(sprintf("Fitting imputation models (%d X-draw%s)...\n",
            n_xfit, if (n_xfit > 1) "s" else "")); t0 <- proc.time()
imp_idx <- which(obs_w & obs_y)             # units usable to fit the b1/b0 surface

fit_imp_models <- function(X_k) {
  ps <- glm(W ~ ., data = data.frame(W = W_obs[obs_w],
                                     X_k[obs_w, , drop = FALSE]),
            family = binomial(link = "probit"))
  e  <- predict(ps, newdata = as.data.frame(X_k), type = "response")

  X_i <- X_k[imp_idx, , drop = FALSE]
  Y_i <- Y_obs[imp_idx]; W_i <- W_obs[imp_idx]
  b1 <- dbarts::bart(x.train = X_i[W_i == 1, , drop = FALSE],
                     y.train = Y_i[W_i == 1], x.test = X_k,
                     ndpost = n_imp_draws, nskip = n_imp_skip,
                     ntree = n_trees, verbose = FALSE)
  b0 <- dbarts::bart(x.train = X_i[W_i == 0, , drop = FALSE],
                     y.train = Y_i[W_i == 0], x.test = X_k,
                     ndpost = n_imp_draws, nskip = n_imp_skip,
                     ntree = n_trees, verbose = FALSE)
  list(ps_fit = ps, e_hat = e,
       mu1 = colMeans(b1$yhat.test), mu0 = colMeans(b0$yhat.test),
       sig = mean(c(b1$sigma, b0$sigma)), b1 = b1, b0 = b0)
}
imp_fits <- lapply(seq_len(n_xfit), function(k) fit_imp_models(x_of(k)))
f_of     <- function(k) imp_fits[[if (miss_X) k else 1L]]
cat(sprintf("  done (%.0f sec)\n", (proc.time() - t0)[["elapsed"]]))

# -------------------------------------------------------
# 3. OMIT:Correct  (true outcome model, evaluated at the imputed X_k)
#    Y imputed from the TRUE surface and kept -- the correctly specified
#    upper reference for the impute-and-keep family (DESIGN.md 12.2).
# -------------------------------------------------------
res_omit_correct <- res_omit_bart <- res_omit_posterior_bart <- NULL
if (!skip_omit) {
cat("Running OMIT:Correct...\n"); t0 <- proc.time()
X_l <- W_l <- Y_l <- vector("list", m)
for (k in seq_len(m)) {
  X_k  <- x_of(k)
  a_k  <- X_k[, "age"]; el_k <- X_k[, "elixhauser"]
  mu1t <- 2 + el_k + beta_tau * a_k^2
  mu0t <- 1 + el_k + a_k^2
  ps_c <- glm(W ~ age, data = data.frame(W = W_obs[obs_w], age = a_k[obs_w]),
              family = binomial(link = "probit"))
  e_c  <- pnorm(coef(ps_c)[1] + coef(ps_c)[2] * a_k)
  q_c  <- sharpen_q(e_c, mu1t, mu0t, sigma_y, Y_obs)
  W_l[[k]] <- draw_W_one(q_c)
  Y_l[[k]] <- impute_Y_one(W_l[[k]], mu1t, mu0t, sigma_y)
  X_l[[k]] <- X_k
}
res_omit_correct <- pool_bart_mi(X_l, W_l, Y_l)
cat(sprintf("  done (%.0f sec)\n", (proc.time() - t0)[["elapsed"]]))
}

# -------------------------------------------------------
# 4. OMIT:BART  (plug-in posterior-mean surface)
# -------------------------------------------------------
cat("Running OMIT:BART...\n"); t0 <- proc.time()
X_l <- W_l <- Y_l <- vector("list", m)
for (k in seq_len(m)) {
  f        <- f_of(k)
  q_k      <- sharpen_q(f$e_hat, f$mu1, f$mu0, f$sig, Y_obs)
  W_l[[k]] <- draw_W_one(q_k)
  Y_l[[k]] <- impute_Y_one(W_l[[k]], f$mu1, f$mu0, f$sig)
  X_l[[k]] <- x_of(k)
}
if (!skip_omit) res_omit_bart <- pool_bart_mi(X_l, W_l, Y_l)
q_bart_first  <- sharpen_q(f_of(1)$e_hat, f_of(1)$mu1, f_of(1)$mu0,
                           f_of(1)$sig, Y_obs)     # reused for the Gibbs init
cat(sprintf("  done (%.0f sec)\n", (proc.time() - t0)[["elapsed"]]))

# -------------------------------------------------------
# 5. OMIT:Posterior:BART
#    Fresh BART posterior draw + Albert-Chib probit draw per imputation;
#    the SAME draw dk that sharpens W also imputes that unit's Y.
# -------------------------------------------------------
if (!skip_omit) {
cat("Running OMIT:Posterior:BART...\n"); t0 <- proc.time()
probit_posterior_draws <- function(X_k, ps_fit, n_draw) {
  X_cc  <- cbind(1, X_k[obs_w, , drop = FALSE])
  W_cc  <- W_obs[obs_w]
  V_bar <- solve(crossprod(X_cc) + solve(diag(c_beta, ncol(X_cc))))
  beta  <- coef(ps_fit)
  for (s in seq_len(200L)) {                       # burn in the probit chain
    z <- draw_z(W_cc, X_cc, beta); beta <- draw_beta(z, X_cc, V_bar)
  }
  out <- matrix(NA_real_, n_draw, length(beta))
  for (kk in seq_len(n_draw)) {
    z <- draw_z(W_cc, X_cc, beta); beta <- draw_beta(z, X_cc, V_bar)
    out[kk, ] <- beta
  }
  out
}
# One probit chain per distinct X draw; m draws taken from each when X is
# fixed, one per X_k when X varies.
beta_draw_sets <- lapply(seq_len(n_xfit), function(k)
  probit_posterior_draws(x_of(k), imp_fits[[k]]$ps_fit,
                         if (miss_X) 1L else m))
draw_idx <- round(seq(n_imp_draws / m, n_imp_draws, length.out = m))

X_l <- W_l <- Y_l <- vector("list", m)
for (k in seq_len(m)) {
  f       <- f_of(k)
  X_k     <- x_of(k)
  dk      <- draw_idx[k]
  sigma_k <- (f$b1$sigma[dk] + f$b0$sigma[dk]) / 2
  beta_k  <- if (miss_X) beta_draw_sets[[k]][1, ] else beta_draw_sets[[1]][k, ]
  e_k     <- as.numeric(pnorm(cbind(1, X_k) %*% beta_k))
  mu1_k   <- f$b1$yhat.test[dk, ]
  mu0_k   <- f$b0$yhat.test[dk, ]
  q_k     <- pmin(pmax(sharpen_q(e_k, mu1_k, mu0_k, sigma_k, Y_obs), 0.01), 0.99)
  W_l[[k]] <- draw_W_one(q_k)
  Y_l[[k]] <- impute_Y_one(W_l[[k]], mu1_k, mu0_k, sigma_k)
  X_l[[k]] <- X_k
}
res_omit_posterior_bart <- pool_bart_mi(X_l, W_l, Y_l)
cat(sprintf("  done (%.0f sec)\n", (proc.time() - t0)[["elapsed"]]))
}

# -------------------------------------------------------
# 6. MICE rf, with Y  (chained equations over X, W and Y jointly)
#    The middle rung of the feedback ladder: conditions on W and Y when
#    imputing X, but through a sequence of conditional regressions with no
#    coherent joint.
# -------------------------------------------------------
res_mice_withY <- NULL
any_missing <- miss_W || miss_Y || miss_X
if (!skip_mice && any_missing) {
  suppressPackageStartupMessages(library(mice))
  cat("Running MICE rf (with Y)...\n"); t0 <- proc.time()
  imp_df <- data.frame(X_obs, W = factor(W_obs, levels = c(0, 1)), Y = Y_obs)
  meth   <- setNames(rep("", ncol(imp_df)), colnames(imp_df))
  for (nm in c(x_col_name, "W", "Y"))
    if (anyNA(imp_df[[nm]])) meth[[nm]] <- "rf"
  imp <- mice(imp_df, m = m, method = meth, printFlag = FALSE)
  X_l <- W_l <- Y_l <- vector("list", m)
  for (k in seq_len(m)) {
    comp     <- complete(imp, k)
    X_l[[k]] <- as.matrix(comp[, colnames(X_obs), drop = FALSE])
    W_l[[k]] <- as.integer(as.character(comp$W))
    Y_l[[k]] <- comp$Y
  }
  res_mice_withY <- pool_bart_mi(X_l, W_l, Y_l)
  cat(sprintf("  done (%.0f sec)\n", (proc.time() - t0)[["elapsed"]]))
} else if (!any_missing) {
  cat("Skipping MICE: nothing is missing in cell 000.\n")
}

# =======================================================
# Gibbs chain runner -- all three DA blocks
#
# Each block no-ops on an empty index set, so ONE code path serves all
# eight cells (DESIGN.md 13). Sweep order per iteration:
#   BART sweep -> Y-DA -> X-DA -> OMIT step -> probit step
# X-DA sits after the sweep (so mu, sigma are current) and before the OMIT
# step (so sharpening sees the new X), mirroring the Y block.
# =======================================================
run_gibbs_chain <- function(X_start, W_train_arg, Y_start, W_init,
                            chain_seed, do_y_da, do_x_da) {
  set.seed(chain_seed)
  obj <- gibbs_init(X_train = X_start, Y_train = Y_start,
                    W_train = W_train_arg,
                    n_trees = n_trees, n_burnin = n_burnin_bart,
                    nu = nu_bart, k = k_bart, Sigma_beta = Sigma_beta,
                    seed = chain_seed, W_init = W_init)
  sampler <- obj$sampler; beta <- obj$beta
  t_star  <- obj$t_star;  m_idx <- obj$miss_idx
  V_bar   <- obj$V_bar;   X_prob <- obj$X_probit
  W_col   <- p + 1L
  X_cur   <- X_start
  Y_cur   <- Y_start
  y_idx   <- if (do_y_da) miss_y_idx else integer(0)
  x_idx   <- if (do_x_da) miss_x_idx else integer(0)
  SigInv  <- solve(Sigma_beta)
  cov_gamma <- NULL

  tau_draws <- matrix(NA_real_, n_iter, n_test)
  t_acc <- integer(length(m_idx))
  y_acc <- numeric(length(y_idx))
  x_acc <- numeric(length(x_idx))
  mh_accept <- 0L; mh_total <- 0L
  # Per-sweep MCMC diagnostics: imputed treated
  # count and the fraction of missing treatments flipped. No RNG is drawn.
  trace_count <- integer(n_gibbs_burnin + n_iter)
  trace_flip  <- numeric(n_gibbs_burnin + n_iter)

  for (s in seq_len(n_gibbs_burnin + n_iter)) {
    if (s %% 1000 == 0)
      cat(sprintf("  Gibbs iter %d / %d\n", s, n_gibbs_burnin + n_iter))

    update_bart_treatment(sampler, t_star, W_col)
    bout <- bart_sweep(sampler, X_cur)
    mu1  <- bout$mu_hat_1; mu0 <- bout$mu_hat_0

    # ---- Y data augmentation ----
    if (length(y_idx)) {
      mu_cur <- ifelse(t_star == 1, mu1, mu0)
      Y_cur[y_idx] <- mu_cur[y_idx] + rnorm(length(y_idx), 0, bout$sigma)
      sampler$setResponse(Y_cur)
    }

    # ---- X data augmentation ----
    if (length(x_idx)) {
      if (x_is_binary) {
        cm  <- cov_model_update_binary(X_cur, j_x, cov_gamma)
        cov_gamma <- cm$gamma
        xb  <- x_block_binary(sampler, X_cur, j_x, x_idx, t_star, Y_cur,
                              X_prob, beta, bout$sigma, cm$p, mu1, mu0)
      } else {
        cm  <- cov_model_update_continuous(X_cur, j_x)
        xb  <- x_block_continuous(sampler, X_cur, j_x, x_idx, t_star, Y_cur,
                                  X_prob, beta, bout$sigma, cm$mu, cm$sd,
                                  mu1, mu0)
        mh_accept <- mh_accept + xb$n_accept
        mh_total  <- mh_total + length(x_idx)
      }
      X_cur <- xb$X_cur; X_prob <- xb$X_probit
      mu1   <- xb$mu_hat_1; mu0 <- xb$mu_hat_0
      # X moved, so the probit posterior covariance is no longer the
      # iteration-invariant quantity gibbs_init() precomputed.
      V_bar <- recompute_V_bar(X_prob, SigInv)
    }

    # ---- OMIT step, then probit step ----
    t_prev <- t_star[m_idx]
    t_star <- omit_step(Y_cur, X_prob, mu1, mu0, bout$sigma, beta, m_idx, t_star)
    trace_count[s] <- sum(t_star[m_idx])
    trace_flip[s]  <- if (length(m_idx)) mean(t_star[m_idx] != t_prev) else 0
    z      <- draw_z(t_star, X_prob, beta)
    beta   <- draw_beta(z, X_prob, V_bar)

    if (s > n_gibbs_burnin) {
      tau_draws[s - n_gibbs_burnin, ] <- eval_cate(sampler, X_test)
      if (length(m_idx)) t_acc <- t_acc + t_star[m_idx]
      if (length(y_idx)) y_acc <- y_acc + Y_cur[y_idx]
      if (length(x_idx)) x_acc <- x_acc + X_cur[x_idx, j_x]
    }
  }

  out <- list(tau_hat   = colMeans(tau_draws),
              ci_lo     = apply(tau_draws, 2, quantile, 0.025),
              ci_hi     = apply(tau_draws, 2, quantile, 0.975),
              sigma_hat = apply(tau_draws, 2, sd))
  if (length(m_idx)) out$mean_imputed_W <- t_acc / n_iter
  if (length(y_idx)) out$mean_imputed_Y <- y_acc / n_iter
  if (length(x_idx)) out$mean_imputed_X <- x_acc / n_iter
  if (mh_total > 0)  out$mh_accept_rate <- mh_accept / mh_total
  out$trace <- data.frame(sweep = seq_along(trace_count),
                          count = trace_count, flip = trace_flip)
  out
}

# -------------------------------------------------------
# 7. Gibbs:Oracle (full W, Y, X ceiling)
# -------------------------------------------------------
res_gibbs_oracle <- NULL
if (!skip_gibbs_ora) {
  cat("Running Gibbs:Oracle...\n"); t0 <- proc.time()
  res_gibbs_oracle <- run_gibbs_chain(X_true, W_full, Y_full, W_init = NULL,
                                      chain_seed = seed_arg + 2000L,
                                      do_y_da = FALSE, do_x_da = FALSE)
  cat(sprintf("  done (%.0f sec)\n", (proc.time() - t0)[["elapsed"]]))
}

if (only_gibbs_ora) {
  m4 <- function(r) c(mse      = mean((r$tau_hat - tau_test)^2),
                      coverage = mean(tau_test >= r$ci_lo & tau_test <= r$ci_hi),
                      ci_width = mean(r$ci_hi - r$ci_lo),
                      ate_bias = mean(r$tau_hat) - mean(tau_test))
  saveRDS(list(seed = seed_arg, cell = cell,
               scalar = rbind(oracle = m4(res_oracle), cc = m4(res_cc),
                              gibbs_oracle = m4(res_gibbs_oracle)),
               config = list(n_train = n_train, n_iter = n_iter,
                             n_gibbs_burnin = n_gibbs_burnin),
               elapsed_sec = (proc.time() - t_start)[["elapsed"]]),
          out_file)
  cat(sprintf("[cell=%s seed=%d] Gibbs:Oracle only. Saved %s\n", cell, seed_arg, out_file))
  quit(save = "no", status = 0)
}

# -------------------------------------------------------
# 8. Gibbs:BART (init)
#    X init: the first cut-X draw. W init: sharpened OMIT:BART q, clipped.
#    Y init: the CC surface at (x, W_init) plus noise.
# -------------------------------------------------------
cat("Running Gibbs:BART (init)...\n"); t0 <- proc.time()
gibbs_seed <- seed_arg + 1000L
set.seed(gibbs_seed)
f1     <- f_of(1)
X_init <- x_of(1)
W_init <- draw_W_one(pmin(pmax(q_bart_first, 0.05), 0.95))
Y_init <- impute_Y_one(W_init, f1$mu1, f1$mu0, f1$sig)
res_gibbs_init <- run_gibbs_chain(X_init, W_obs, Y_init, W_init = W_init,
                                  chain_seed = gibbs_seed,
                                  do_y_da = length(miss_y_idx) > 0,
                                  do_x_da = length(miss_x_idx) > 0)
cat(sprintf("  done (%.0f sec)\n", (proc.time() - t0)[["elapsed"]]))

# -------------------------------------------------------
# Metrics vs known truth + save
# -------------------------------------------------------
metrics <- function(r) {
  if (is.null(r)) return(NULL)
  c(mse      = mean((r$tau_hat - tau_test)^2),
    coverage = mean(tau_test >= r$ci_lo & tau_test <= r$ci_hi),
    ci_width = mean(r$ci_hi - r$ci_lo),
    ate_bias = mean(r$tau_hat) - mean(tau_test))
}

results <- list(oracle              = res_oracle,
                cc                  = res_cc,
                omit_correct        = res_omit_correct,
                omit_bart           = res_omit_bart,
                omit_posterior_bart = res_omit_posterior_bart,
                mice_rf_withY       = res_mice_withY,
                gibbs_oracle        = res_gibbs_oracle,
                gibbs_init          = res_gibbs_init)
results <- results[!vapply(results, is.null, logical(1))]
scalar  <- t(vapply(results, metrics, numeric(4)))

t_elapsed <- (proc.time() - t_start)[["elapsed"]]
saveRDS(list(seed        = seed_arg,
             cell        = cell,
             miss_flags  = c(W = miss_W, Y = miss_Y, X = miss_X),
             results     = results,
             scalar      = scalar,
             tau_test    = tau_test,
             age_test    = X_test[, "age"],
             diagnostics = list(
               miss_w_idx   = miss_w_idx,
               miss_y_idx   = miss_y_idx,
               miss_x_idx   = miss_x_idx,
               n_complete   = length(cc_idx),
               frac_complete = length(cc_idx) / n_train,
               W_true_miss  = W_full[miss_w_idx],
               Y_true_miss  = Y_full[miss_y_idx],
               X_true_miss  = X_true[miss_x_idx, j_x],
               age_miss_w   = age_tr[miss_w_idx],
               age_miss_y   = age_tr[miss_y_idx],
               age_miss_x   = age_tr[miss_x_idx]),
             config      = list(beta_tau = beta_tau, sigma = sigma_y,
                                miss_prop = miss_prop, n_train = n_train,
                                n_iter = n_iter,
                                n_gibbs_burnin = n_gibbs_burnin, m = m,
                                x_col = x_col_name, x_is_binary = x_is_binary,
                                mech = mech_name),
             elapsed_sec = t_elapsed),
        out_file)

cat(sprintf("\n[cell=%s seed=%d] Done in %.1f min. Saved %s\n",
            cell, seed_arg, t_elapsed / 60, out_file))
if (!is.null(res_gibbs_init$mh_accept_rate))
  cat(sprintf("X-block MH acceptance rate: %.3f\n", res_gibbs_init$mh_accept_rate))
cat("\n=== MSE / coverage / CI width / ATE bias (vs known tau) ===\n")
print(round(scalar, 4))
