# icin_blocks.R
# -------------------------------------------------------------------
# ICIN missingness-indicator models for the NLSY BOPT sampler, and the
# covariate-chain correction. Specification: notes/icin_nlsy_spec.tex.
#
# Sourced by 02_run_methods_nlsy.R only when --icin or --chain-fix is set,
# after code/gibbs_helpers.R and semisynthetic/gibbs_x_block.R. Nothing in
# those two files changes, so the simulations stay byte-for-byte reproducible.
#
# INDICATOR MODELS (independent probits; each excludes its own variable):
#   r_w  | x, y~              r_y | x, w
#   r_xj | x_{-j}, w, y~      for the modelled covariate columns
# y~ = y standardised by the observed mean and SD (fixed). Sex and mother's
# college have 2 and 8 nonrespondents and are left unmodelled (their factors
# dropped, i.e. MAR), but their VALUES still enter the other models.
#
# COVARIATE CHAIN. The covariate model is
#   p(X_inc | X_comp) = prod_k p(x_k | X_comp, X_{inc, < k}),
# so a missing x_ij also appears in the models of incomplete columns k > j.
# x_block_*() in gibbs_x_block.R use only x_j's own model (exact with one
# incomplete column, as in every simulation). chain_logf() supplies the
# missing factors.
# -------------------------------------------------------------------


# ---- indicator models ------------------------------------------------

#' Build the indicator-model specifications.
#' @param R_list named list of 0/1 observation indicators (1 = observed)
#' @param cols   named integer vector: covariate column of each x indicator
#' @return list of specs: name, r, type ("w", "y" or "x"), col (for "x")
ind_specs <- function(R_w, R_y, R_x, x_model_cols) {
  sp <- list(list(name = "w", r = R_w, type = "w", col = NA_integer_),
             list(name = "y", r = R_y, type = "y", col = NA_integer_))
  for (nm in names(x_model_cols))
    sp[[length(sp) + 1L]] <- list(name = nm, r = R_x[[nm]], type = "x",
                                  col = x_model_cols[[nm]])
  names(sp) <- vapply(sp, `[[`, "", "name")
  sp
}

#' Design matrix of one indicator model for a set of rows.
#' X: rows x p covariates; t, ytil: treatment and standardised outcome.
ind_design <- function(sp, X, t, ytil) {
  switch(sp$type,
         w = cbind(1, X, ytil),
         y = cbind(1, X, t),
         x = cbind(1, X[, -sp$col, drop = FALSE], t, ytil))
}

#' Per-row log contribution log l_ik of one indicator model.
ind_loglik <- function(sp, psi, X, t, ytil, rows) {
  eta <- as.numeric(ind_design(sp, X, t, ytil) %*% psi)
  r   <- sp$r[rows]
  ifelse(r == 1, pnorm(eta, log.p = TRUE), pnorm(-eta, log.p = TRUE))
}

#' Initial coefficients: probit glm on the initialised completed data.
ind_init <- function(sp, X, t, ytil) {
  D   <- ind_design(sp, X, t, ytil)
  fit <- suppressWarnings(glm.fit(D, sp$r, family = binomial(link = "probit")))
  psi <- fit$coefficients
  psi[!is.finite(psi)] <- 0
  psi
}

#' Block 6: one Albert-Chib update of an indicator model, N(0, c_psi I) prior.
ind_update <- function(sp, psi, X, t, ytil, c_psi = 10) {
  D <- ind_design(sp, X, t, ytil)
  V <- solve(diag(1 / c_psi, ncol(D)) + crossprod(D))
  u <- draw_z(sp$r, D, psi)            # truncated normals, gibbs_helpers.R
  draw_beta(u, D, V)
}

#' Sum of log indicator factors over a set of models, for given rows.
ind_logsum <- function(specs, psis, which, X, t, ytil, rows) {
  out <- numeric(length(rows))
  for (k in which) out <- out + ind_loglik(specs[[k]], psis[[k]], X, t, ytil, rows)
  out
}


# ---- covariate chain ---------------------------------------------------

#' Continuous covariate model update that also returns its coefficients.
#' Same draw as cov_model_update_continuous() (same lm_sweep call, same RNG).
cov_model_update_continuous_g <- function(X, j, incomplete, c_lm = 100,
                                          a0 = 1, b0 = 1) {
  Z   <- cov_design(X, j, incomplete)
  fit <- lm_sweep(Y = X[, j], Z = Z, a0 = a0, b0 = b0, c_lm = c_lm)
  list(mu = as.numeric(Z %*% fit$beta), sd = fit$sigma,
       gamma = fit$beta, sigma = fit$sigma)
}

#' Log factors of the incomplete-column models AFTER j that contain x_j.
#' cov_par[[k]]: list(gamma, sigma) for continuous k, list(gamma) for binary.
chain_logf <- function(Xv, j, x_cols, is_bin, cov_par) {
  out <- numeric(nrow(Xv))
  for (k in x_cols[x_cols > j]) {
    Z   <- cov_design(Xv, k, x_cols)
    eta <- as.numeric(Z %*% cov_par[[k]]$gamma)
    out <- out + if (is_bin[k])
      ifelse(Xv[, k] == 1, pnorm(eta, log.p = TRUE), pnorm(-eta, log.p = TRUE))
    else dnorm(Xv[, k], eta, cov_par[[k]]$sigma, log = TRUE)
  }
  out
}


# ---- blocks that change ------------------------------------------------

#' Block 2 under ICIN: MH with the BART normal as independence proposal.
#' Target: N(y; mu, sigma) * prod_{k in which} l_ik(y). r_y drops out.
y_block_icin <- function(Y_cur, miss_y, mu_c, sigma, specs, psis, which,
                         X, t, ystd) {
  if (!length(miss_y)) return(list(Y_cur = Y_cur, n_accept = 0L))
  y_old <- Y_cur[miss_y]
  y_new <- mu_c[miss_y] + rnorm(length(miss_y), 0, sigma)
  Xm <- X[miss_y, , drop = FALSE]; tm <- t[miss_y]
  lr <- ind_logsum(specs, psis, which, Xm, tm, (y_new - ystd[1]) / ystd[2], miss_y) -
        ind_logsum(specs, psis, which, Xm, tm, (y_old - ystd[1]) / ystd[2], miss_y)
  acc <- log(runif(length(miss_y))) < lr
  Y_cur[miss_y[acc]] <- y_new[acc]
  list(Y_cur = Y_cur, n_accept = sum(acc))
}

#' Block 4 under ICIN: OMIT step with indicator factors at t = 1 and t = 0.
#' The r_w factor does not contain w and cancels, so `which` excludes it.
omit_step_icin <- function(Y_cur, X_probit, mu1, mu0, sigma, beta, miss_w,
                           t_star, specs, psis, which, X, ystd) {
  if (!length(miss_w)) return(t_star)
  y_m  <- Y_cur[miss_w]; Xm <- X[miss_w, , drop = FALSE]
  ytil <- (y_m - ystd[1]) / ystd[2]
  xb   <- as.numeric(X_probit[miss_w, , drop = FALSE] %*% beta)
  l1 <- dnorm(y_m, mu1[miss_w], sigma, log = TRUE) + pnorm(xb, log.p = TRUE) +
        ind_logsum(specs, psis, which, Xm, rep(1, length(miss_w)), ytil, miss_w)
  l0 <- dnorm(y_m, mu0[miss_w], sigma, log = TRUE) + pnorm(-xb, log.p = TRUE) +
        ind_logsum(specs, psis, which, Xm, rep(0, length(miss_w)), ytil, miss_w)
  mx <- pmax(l1, l0)
  q  <- exp(l1 - mx) / (exp(l1 - mx) + exp(l0 - mx))
  q[!is.finite(q)] <- pnorm(xb)[!is.finite(q)]
  t_star[miss_w] <- rbinom(length(miss_w), 1L, q)
  t_star
}

#' Extra log factor for Block 3, column j: indicator models that contain x_j
#' (every modelled indicator except x_j's own) plus the later chain factors.
#' Returns a function(rows, vals) for x_block_*_extra().
x_extra_logf <- function(j, X_cur, t_star, Y_cur, specs, psis, ind_which,
                         ystd, chain, x_cols, is_bin, cov_par) {
  function(rows, vals) {
    Xv <- X_cur[rows, , drop = FALSE]; Xv[, j] <- vals
    out <- numeric(length(rows))
    if (length(ind_which))
      out <- out + ind_logsum(specs, psis, ind_which, Xv, t_star[rows],
                              (Y_cur[rows] - ystd[1]) / ystd[2], rows)
    if (chain) out <- out + chain_logf(Xv, j, x_cols, is_bin, cov_par)
    out
  }
}


# ---- Block 3 with an extra log factor ------------------------------------
# Copies of x_block_continuous / x_block_binary (gibbs_x_block.R) with one
# addition: extra(rows, vals) is added to the log target. Kept separate so
# the original functions, used by the simulations, are untouched.

x_block_continuous_extra <- function(sampler, X_cur, j, miss_rows, t_star, Y_cur,
                                     X_probit, beta, sigma, cov_mu, cov_sd,
                                     mu_hat_1, mu_hat_0, extra) {
  n_m <- length(miss_rows)
  if (n_m == 0)
    return(list(X_cur = X_cur, X_probit = X_probit,
                mu_hat_1 = mu_hat_1, mu_hat_0 = mu_hat_0, n_accept = 0L))
  t_m <- t_star[miss_rows]; y_m <- Y_cur[miss_rows]; s_m <- 2 * t_m - 1
  x_old <- X_cur[miss_rows, j]
  x_new <- rnorm(n_m, cov_mu[miss_rows], cov_sd)

  X_prop      <- X_cur[miss_rows, , drop = FALSE]
  X_prop[, j] <- x_new
  pred_new <- predict_both_arms(sampler, X_prop)
  mu_new   <- ifelse(t_m == 1, pred_new$mu1, pred_new$mu0)
  mu_cur   <- ifelse(t_m == 1, mu_hat_1[miss_rows], mu_hat_0[miss_rows])

  Xp_cur <- X_probit[miss_rows, , drop = FALSE]
  Xp_new <- Xp_cur; Xp_new[, j + 1L] <- x_new
  xb_cur <- as.numeric(Xp_cur %*% beta); xb_new <- as.numeric(Xp_new %*% beta)

  log_r <- dnorm(y_m, mu_new, sigma, log = TRUE) + pnorm(s_m * xb_new, log.p = TRUE) -
           dnorm(y_m, mu_cur, sigma, log = TRUE) - pnorm(s_m * xb_cur, log.p = TRUE) +
           extra(miss_rows, x_new) - extra(miss_rows, x_old)
  log_r[!is.finite(log_r)] <- -Inf

  acc <- log(runif(n_m)) < log_r
  if (any(acc)) {
    rows <- miss_rows[acc]
    X_cur[rows, j]         <- x_new[acc]
    X_probit[rows, j + 1L] <- x_new[acc]
    mu_hat_1[rows] <- pred_new$mu1[acc]
    mu_hat_0[rows] <- pred_new$mu0[acc]
    sampler$setPredictor(x = X_cur[, j], column = j)
  }
  list(X_cur = X_cur, X_probit = X_probit,
       mu_hat_1 = mu_hat_1, mu_hat_0 = mu_hat_0, n_accept = sum(acc))
}

x_block_binary_extra <- function(sampler, X_cur, j, miss_rows, t_star, Y_cur,
                                 X_probit, beta, sigma, cov_p,
                                 mu_hat_1, mu_hat_0, extra) {
  n_m <- length(miss_rows)
  if (n_m == 0)
    return(list(X_cur = X_cur, X_probit = X_probit,
                mu_hat_1 = mu_hat_1, mu_hat_0 = mu_hat_0, n_accept = 0L))
  t_m <- t_star[miss_rows]; y_m <- Y_cur[miss_rows]; s_m <- 2 * t_m - 1
  ev <- function(val) {
    Xv <- X_cur[miss_rows, , drop = FALSE]; Xv[, j] <- val
    pr <- predict_both_arms(sampler, Xv)
    mu <- ifelse(t_m == 1, pr$mu1, pr$mu0)
    Xp <- X_probit[miss_rows, , drop = FALSE]; Xp[, j + 1L] <- val
    xb <- as.numeric(Xp %*% beta)
    list(log_lik = dnorm(y_m, mu, sigma, log = TRUE) + pnorm(s_m * xb, log.p = TRUE) +
                   extra(miss_rows, rep(val, n_m)),
         mu1 = pr$mu1, mu0 = pr$mu0)
  }
  e1 <- ev(1); e0 <- ev(0)
  l1 <- e1$log_lik + log(cov_p[miss_rows])
  l0 <- e0$log_lik + log(1 - cov_p[miss_rows])
  mx <- pmax(l1, l0)
  q1 <- exp(l1 - mx) / (exp(l1 - mx) + exp(l0 - mx))
  q1[!is.finite(q1)] <- cov_p[miss_rows][!is.finite(q1)]
  draw <- rbinom(n_m, 1L, q1)
  X_cur[miss_rows, j]         <- draw
  X_probit[miss_rows, j + 1L] <- draw
  mu_hat_1[miss_rows] <- ifelse(draw == 1, e1$mu1, e0$mu1)
  mu_hat_0[miss_rows] <- ifelse(draw == 1, e1$mu0, e0$mu0)
  sampler$setPredictor(x = X_cur[, j], column = j)
  list(X_cur = X_cur, X_probit = X_probit,
       mu_hat_1 = mu_hat_1, mu_hat_0 = mu_hat_0, n_accept = n_m)
}
