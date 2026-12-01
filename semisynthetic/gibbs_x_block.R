# gibbs_x_block.R
# -------------------------------------------------------
# Stage 2: the covariate data-augmentation block for the Gibbs sampler.
# See DESIGN.md section 13.
#
# Kept in semisynthetic/ rather than code/gibbs_helpers.R so that Stage 1
# and the original 1100-replicate simulation study source a byte-identical
# helper file and stay exactly reproducible.
#
# The block draws each missing covariate cell from
#
#   p(x_ij | .) proportional to
#        phi(Y_i; mu_{w_i}(x_i), sigma)      [BART outcome]
#      * Phi((2 w_i - 1) * beta' x_i)        [probit treatment]
#      * p(x_ij | x_{i,-j}, gamma, s)        [covariate model]
#
# Two cases:
#   binary x_j      -- exact two-point conditional (structurally omit_step)
#   continuous x_j  -- Metropolis-Hastings with an INDEPENDENCE proposal
#                      drawn from the covariate model, so that the proposal
#                      density cancels and the acceptance ratio is just the
#                      outcome x treatment likelihood ratio.
#
# Requires code/gibbs_helpers.R to be sourced first (uses lm_sweep()).
# -------------------------------------------------------


# ============================================================
# COVARIATE MODEL  p(x_j | x_{-j})
# ============================================================

#' Build the covariate-model design matrix for column j: [1, X_{-j}].
#'
#' @param X  n x p matrix (current complete covariates)
#' @param j  column index being modelled
#' @return n x p matrix (intercept + the other p-1 columns)
cov_design <- function(X, j, incomplete = j) {
  # Chain-rule factorisation over the INCOMPLETE columns, conditioning on every
  # COMPLETE column throughout:
  #
  #     p(X_inc | X_comp) = prod_j p(X_j | X_comp, X_{inc, < j})
  #
  # This is a valid joint distribution by construction, so the conditionals are
  # mutually compatible and the Gibbs sampler targets a well-defined posterior.
  # Specifying each p(X_j | X_{-j}) separately instead -- the MICE / fully
  # conditional specification construction -- carries no such guarantee: the
  # implied conditionals need not correspond to any joint at all.
  #
  # When only ONE column is incomplete the two constructions coincide exactly.
  # `incomplete` is then the singleton {j}, nothing precedes j, and the design
  # reduces to [1, every complete column] = [1, X_{-j}]. Every simulation in
  # this project confines covariate missingness to a single column, so none of
  # those results change.
  prec <- incomplete[incomplete < j]
  comp <- setdiff(seq_len(ncol(X)), incomplete)
  cbind(1, X[, sort(unique(c(comp, prec))), drop = FALSE])
}


#' One conjugate update of the continuous covariate model.
#'
#' Model: x_j = Z gamma + e, e ~ N(0, s^2), Z = [1, X_{-j}].
#' Conjugate normal-inverse-gamma, drawn with lm_sweep() from
#' code/gibbs_helpers.R so the prior conventions match the rest of the
#' sampler. Fit on ALL n rows using the current (partly imputed) X, which
#' is what makes this an uncut block: the imputed values feed back into
#' the covariate model, exactly as they feed the outcome and probit models.
#'
#' @param X    n x p current complete covariate matrix
#' @param j    column index
#' @param c_lm prior variance scale for gamma
#' @param a0,b0 inverse-gamma prior shape/rate for s^2
#' @return list(mu = n-vector of fitted means, sd = scalar s)
cov_model_update_continuous <- function(X, j, c_lm = 100, a0 = 1, b0 = 1,
                                        incomplete = j) {
  Z   <- cov_design(X, j, incomplete)
  fit <- lm_sweep(Y = X[, j], Z = Z, a0 = a0, b0 = b0, c_lm = c_lm)
  list(mu = as.numeric(Z %*% fit$beta), sd = fit$sigma)
}


#' One Albert-Chib update of a binary covariate model.
#'
#' Model: x_j ~ Bernoulli(Phi(Z gamma)), Z = [1, X_{-j}].
#' Reuses draw_z() / draw_beta() from code/gibbs_helpers.R, so the binary
#' covariate block is literally the same machinery as the treatment probit.
#'
#' @param X     n x p current complete covariate matrix
#' @param j     column index (must be 0/1 valued)
#' @param gamma current coefficient vector (length p); if NULL, initialised by glm
#' @param c_g   prior variance for gamma
#' @return list(p = n-vector of P(x_j = 1 | x_{-j}), gamma = updated coefficients)
cov_model_update_binary <- function(X, j, gamma = NULL, c_g = 10,
                                    incomplete = j) {
  Z <- cov_design(X, j, incomplete)
  x <- X[, j]
  if (is.null(gamma)) {
    fit   <- suppressWarnings(
      glm.fit(Z, x, family = binomial(link = "probit")))
    gamma <- fit$coefficients
    gamma[!is.finite(gamma)] <- 0
  }
  V_bar <- solve(solve(diag(c_g, ncol(Z))) + crossprod(Z))
  z     <- draw_z(x, Z, gamma)
  gamma <- draw_beta(z, Z, V_bar)
  list(p = as.numeric(pnorm(Z %*% gamma)), gamma = gamma)
}


# ============================================================
# THE X BLOCK
# ============================================================

#' Predict mu(x, w=1) and mu(x, w=0) for a subset of rows.
#'
#' Tree traversal only -- no refitting -- so cost is linear in the number
#' of rows passed, which is why the block restricts to missing rows.
#'
#' @param sampler dbarts sampler object
#' @param Xsub    n_sub x p covariate matrix
#' @return list(mu1, mu0), each length n_sub
predict_both_arms <- function(sampler, Xsub) {
  list(mu1 = as.numeric(sampler$predict(data.frame(Xsub, W = 1))),
       mu0 = as.numeric(sampler$predict(data.frame(Xsub, W = 0))))
}


#' Metropolis-Hastings update of a CONTINUOUS missing covariate column.
#'
#' Independence proposal x* ~ N(cov_mu_i, cov_sd) from the covariate model.
#' Because the proposal IS the covariate-model factor of the target, that
#' factor cancels in the Hastings ratio and the acceptance probability is
#'
#'   alpha = [ phi(Y; mu_{w}(x*),   sigma) * Phi((2w-1) beta' x*)   ]
#'         / [ phi(Y; mu_{w}(x_cur), sigma) * Phi((2w-1) beta' x_cur) ]
#'
#' No step size, nothing to tune.
#'
#' mu_hat_1 / mu_hat_0 are updated in place for accepted rows so that the
#' downstream omit_step() sees fitted values consistent with the new X.
#' Leaving them stale would silently break the coherence of the chain for
#' units that are missing BOTH X and W.
#'
#' @param sampler   dbarts sampler object (predictor column j updated in place)
#' @param X_cur     n x p current complete covariate matrix
#' @param j         column index being imputed
#' @param miss_rows integer row indices with x_ij missing
#' @param t_star    current complete treatment vector
#' @param Y_cur     current complete outcome vector
#' @param X_probit  n x (p+1) probit design matrix (intercept first)
#' @param beta      current probit coefficients
#' @param sigma     current BART residual sd
#' @param cov_mu    n-vector of covariate-model means
#' @param cov_sd    scalar covariate-model sd
#' @param mu_hat_1,mu_hat_0  current fitted values under w=1 / w=0 (length n)
#' @return list(X_cur, X_probit, mu_hat_1, mu_hat_0, n_accept)
x_block_continuous <- function(sampler, X_cur, j, miss_rows, t_star, Y_cur,
                               X_probit, beta, sigma, cov_mu, cov_sd,
                               mu_hat_1, mu_hat_0) {
  n_m <- length(miss_rows)
  if (n_m == 0)
    return(list(X_cur = X_cur, X_probit = X_probit,
                mu_hat_1 = mu_hat_1, mu_hat_0 = mu_hat_0, n_accept = 0L))

  t_m <- t_star[miss_rows]
  y_m <- Y_cur[miss_rows]
  s_m <- 2 * t_m - 1                       # +1 if treated, -1 if control

  # ---- propose from the covariate model (independence proposal) ----
  x_new <- rnorm(n_m, cov_mu[miss_rows], cov_sd)

  X_prop        <- X_cur[miss_rows, , drop = FALSE]
  X_prop[, j]   <- x_new
  pred_new      <- predict_both_arms(sampler, X_prop)
  mu_new        <- ifelse(t_m == 1, pred_new$mu1, pred_new$mu0)
  mu_cur        <- ifelse(t_m == 1, mu_hat_1[miss_rows], mu_hat_0[miss_rows])

  # ---- probit term at current and proposed x ----
  Xp_cur <- X_probit[miss_rows, , drop = FALSE]
  Xp_new <- Xp_cur
  Xp_new[, j + 1L] <- x_new                # +1: column 1 of X_probit is the intercept
  xb_cur <- as.numeric(Xp_cur %*% beta)
  xb_new <- as.numeric(Xp_new %*% beta)

  # ---- log acceptance ratio (covariate-model factor cancels) ----
  log_r <- dnorm(y_m, mu_new, sigma, log = TRUE) +
           pnorm(s_m * xb_new, log.p = TRUE) -
           dnorm(y_m, mu_cur, sigma, log = TRUE) -
           pnorm(s_m * xb_cur, log.p = TRUE)
  log_r[!is.finite(log_r)] <- -Inf

  acc <- log(runif(n_m)) < log_r
  if (any(acc)) {
    rows <- miss_rows[acc]
    X_cur[rows, j]        <- x_new[acc]
    X_probit[rows, j + 1L] <- x_new[acc]
    mu_hat_1[rows]        <- pred_new$mu1[acc]
    mu_hat_0[rows]        <- pred_new$mu0[acc]
    sampler$setPredictor(x = X_cur[, j], column = j)
  }

  list(X_cur = X_cur, X_probit = X_probit,
       mu_hat_1 = mu_hat_1, mu_hat_0 = mu_hat_0,
       n_accept = sum(acc))
}


#' Exact two-point update of a BINARY missing covariate column.
#'
#' No Metropolis needed: the support is {0, 1}, so the conditional can be
#' evaluated at both points and normalised. Structurally identical to
#' omit_step(), which does the same thing for the treatment indicator.
#'
#' @inheritParams x_block_continuous
#' @param cov_p n-vector of P(x_j = 1 | x_{-j}) from the covariate model
#' @return list(X_cur, X_probit, mu_hat_1, mu_hat_0, n_accept)
x_block_binary <- function(sampler, X_cur, j, miss_rows, t_star, Y_cur,
                           X_probit, beta, sigma, cov_p,
                           mu_hat_1, mu_hat_0) {
  n_m <- length(miss_rows)
  if (n_m == 0)
    return(list(X_cur = X_cur, X_probit = X_probit,
                mu_hat_1 = mu_hat_1, mu_hat_0 = mu_hat_0, n_accept = 0L))

  t_m <- t_star[miss_rows]
  y_m <- Y_cur[miss_rows]
  s_m <- 2 * t_m - 1

  ev <- function(val) {                     # evaluate the target at x_j = val
    Xv      <- X_cur[miss_rows, , drop = FALSE]
    Xv[, j] <- val
    pr      <- predict_both_arms(sampler, Xv)
    mu      <- ifelse(t_m == 1, pr$mu1, pr$mu0)
    Xp      <- X_probit[miss_rows, , drop = FALSE]
    Xp[, j + 1L] <- val
    xb      <- as.numeric(Xp %*% beta)
    list(log_lik = dnorm(y_m, mu, sigma, log = TRUE) +
                   pnorm(s_m * xb, log.p = TRUE),
         mu1 = pr$mu1, mu0 = pr$mu0)
  }
  e1 <- ev(1); e0 <- ev(0)

  # p1 / (p1 + p0) computed on the log scale for stability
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
       mu_hat_1 = mu_hat_1, mu_hat_0 = mu_hat_0,
       n_accept = n_m)                      # exact draw: every unit "moves"
}


#' Recompute the probit posterior covariance.
#'
#' gibbs_init() precomputes V_bar once because X is fixed there. Once a
#' covariate column is being imputed that assumption FAILS -- X_probit
#' changes every sweep -- so V_bar must be recomputed whenever X moved.
#' Cheap: a (p+1)x(p+1) solve.
#'
#' @param X_probit n x (p+1) design matrix
#' @param SigInv   inverse prior covariance
#' @return (p+1) x (p+1) posterior covariance
recompute_V_bar <- function(X_probit, SigInv) solve(SigInv + crossprod(X_probit))
