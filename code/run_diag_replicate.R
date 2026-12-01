# run_diag_replicate.R
# -------------------------------------------------------
# Section 4 rerun for the MCMC-diagnostic question:
# can a rogue chain be recognised from its own output, without the Oracle?
#
#   Rscript run_diag_replicate.R --seed <int> --outdir <path>
#
# Runs ONLY the two BOPiT chains of run_replicate.R -- the cold start
# (Gibbs:BART, seed + 1000) and the sharpened start (Gibbs:BART (init),
# seed + 5000) -- and records, at every sweep, the imputed treated count
# and the fraction of missing treatments that changed (flip rate).
#
# The setup block below is copied verbatim from run_replicate.R, and each
# chain resets the RNG (set.seed) before it starts exactly as there, so the
# MSE and coverage reproduce the canonical run seed for seed. The recording
# itself draws no random numbers. Exact reproduction needs the cluster's R and
# dbarts versions; on a laptop with newer versions the chains differ. Compare against summary/n1000/mc_aggregate.rds
# (columns gibbs_bart, gibbs_bart_init) to confirm.
#
# Output: <outdir>/diag_<seed>.rds
#   list(seed, mse, coverage, trace = list(cold, init), elapsed_sec)
#   trace$<chain> = data.frame(sweep, count, flip, sigma, mean_cate) over burn-in
#   + retained sweeps; mean_cate (average CATE over the test set) is NA in burn-in.
# The existing trace plots (summary/trace_seed_*.pdf) show a rogue chain is not
# frozen: it keeps reassigning treatments but sits in a different mode, with a
# lower mean CATE and a larger residual sigma. Hence sigma and mean_cate are
# recorded too, so the two chains can be compared (Gelman-Rubin) per replicate.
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
# The paper's Sec. 4 runs used the split-sample test set (n = 500 training units)
test_set_path <- get_arg("--test-set", "../data/test_set.rds")

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# Skip if already completed (allows safe resubmission)
out_file <- file.path(outdir, sprintf("diag_%04d.rds", seed))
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
# The two BOPiT chains, with per-sweep diagnostics
# -------------------------------------------------------
run_traced_chain <- function(label, seed_offset, use_init) {
  cat(sprintf("[seed=%d] %s\n", seed, label))
  set.seed(seed + seed_offset)
  W_init_arg <- if (use_init) omit_bart_init(X_train, Y_train, W_train) else NULL
  init_args <- list(X_train = X_train, Y_train = Y_train, W_train = W_train,
                    n_trees = n_trees, n_burnin = n_burnin, nu = nu_bart,
                    k = k_bart, Sigma_beta = Sigma_beta,
                    seed = seed + seed_offset)
  if (use_init) init_args$W_init <- W_init_arg
  obj <- do.call(gibbs_init, init_args)

  sampler  <- obj$sampler
  beta     <- obj$beta
  t_star   <- obj$t_star
  miss_idx <- obj$miss_idx
  V_bar    <- obj$V_bar
  X_probit <- obj$X_probit
  W_col    <- ncol(X_train) + 1L

  n_tot     <- n_gibbs_burnin + n_iter
  count     <- integer(n_tot)
  flip      <- numeric(n_tot)
  sig       <- numeric(n_tot)
  mcate     <- rep(NA_real_, n_tot)
  tau_draws <- matrix(NA_real_, n_iter, nrow(X_test))

  for (s in seq_len(n_tot)) {
    t_old  <- t_star[miss_idx]
    update_bart_treatment(sampler, t_star, W_col)
    bout   <- bart_sweep(sampler, X_train)
    t_star <- omit_step(Y_train, X_probit,
                        bout$mu_hat_1, bout$mu_hat_0,
                        bout$sigma, beta, miss_idx, t_star)
    z      <- draw_z(t_star, X_probit, beta)
    beta   <- draw_beta(z, X_probit, V_bar)
    count[s] <- sum(t_star[miss_idx])
    flip[s]  <- mean(t_star[miss_idx] != t_old)
    sig[s]   <- bout$sigma
    if (s > n_gibbs_burnin) {
      tau_draws[s - n_gibbs_burnin, ] <- eval_cate(sampler, X_test)
      mcate[s] <- mean(tau_draws[s - n_gibbs_burnin, ])
    }
  }

  tau_hat <- colMeans(tau_draws)
  ci_lo   <- apply(tau_draws, 2, quantile, 0.025)
  ci_hi   <- apply(tau_draws, 2, quantile, 0.975)
  list(mse      = mean((tau_hat - tau_test)^2),
       coverage = mean(tau_test >= ci_lo & tau_test <= ci_hi),
       trace    = data.frame(sweep = seq_len(n_tot), count = count, flip = flip,
                         sigma = sig, mean_cate = mcate))
}

cold <- run_traced_chain("Gibbs:BART (cold start)",      1000L, use_init = FALSE)
init <- run_traced_chain("Gibbs:BART (sharpened start)", 5000L, use_init = TRUE)

t_elapsed <- (proc.time() - t_start)["elapsed"]
cat(sprintf("[seed=%d] Done in %.1f min\n", seed, t_elapsed / 60))

saveRDS(
  list(seed     = seed,
       mse      = c(gibbs_bart = cold$mse,      gibbs_bart_init = init$mse),
       coverage = c(gibbs_bart = cold$coverage, gibbs_bart_init = init$coverage),
       trace    = list(cold = cold$trace, init = init$trace),
       n_miss   = sum(is.na(W_train)),
       elapsed_sec = t_elapsed),
  out_file
)
