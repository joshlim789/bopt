#-----------------------------
# Simulation parameters
# Mirrors the DGP in Feldman & Reiter (2025), Section 4
#-----------------------------
# NOTE: do NOT set.seed() here; this file is sourced by every
# replicate script and would silently reset the RNG state.

n   <- 1000   # paper uses n = 1000
p   <- 10
rho <- 0.4    # paper: MVN10(0, rho = 0.4)

num.trees <- 2000
m         <- 20

# Toeplitz covariance with rho = 0.4
Sigma <- toeplitz(rho^(0:(p - 1)))

# Treatment effect heterogeneity parameter (paper varies: 1, 4, 7)
# beta_y = 1 -> homogeneous effects; > 1 -> heterogeneous
beta_y <- 4

# Outcome noise (paper varies: 1, 2, 4)
sigma_y <- 1

# Marginal missingness proportion (paper varies: ~10%, 30%, 50%)
# alpha_r = Phi^{-1}(prop) gives that marginal rate
miss_prop <- 0.3
alpha_r   <- qnorm(miss_prop)

make_dgp_spec <- function(n, p, Sigma, tau_fn, y_fn, w_fn, missing_fn,
                          beta_y, sigma_y, miss_prop) {
  list(
    n          = n,
    p          = p,
    Sigma      = Sigma,
    tau_fn     = tau_fn,
    y_fn       = y_fn,
    w_fn       = w_fn,
    missing_fn = missing_fn,
    beta_y     = beta_y,
    sigma_y    = sigma_y,
    miss_prop  = miss_prop,
    timestamp  = Sys.time()
  )
}

#-----------------------------
# CATE: tau_i = 1 + (beta_y - 1) * x2^2
# (paper eq 29-30; ATE = 1 + (beta_y - 1) * E[x2^2])
#-----------------------------
tau_fn <- function(X) {
  1 + (beta_y - 1) * X[, "X2"]^2
}

#-----------------------------
# Treatment: probit model on X2 only
# alpha_t = Phi^{-1}(0.4) => ~40% treated
# beta_t2 = 0.35
#-----------------------------
w_fn <- function(X) {
  alpha_t <- qnorm(0.4)
  p_treat  <- pnorm(alpha_t + 0.35 * X[, "X2"])
  rbinom(nrow(X), 1, p_treat)
}

#-----------------------------
# Outcome (paper eq 29-30):
#   y | t=1 ~ N(2 + x1 + beta_y * x2^2, sigma^2)
#   y | t=0 ~ N(1 + x1 +         x2^2, sigma^2)
#-----------------------------
y_fn <- function(X, W, tau) {
  mu0 <- 1 + X[, "X1"] + X[, "X2"]^2
  # tau_i = 1 + (beta_y - 1)*x2^2, so mu1 = mu0 + tau_i
  mu  <- mu0 + tau * W
  mu + rnorm(nrow(X), sd = sigma_y)
}

#-----------------------------
# MAR missingness on W (paper eq 31):
#   r | x, y ~ Bernoulli(Phi(alpha_r + beta_r2*x2 + gamma*y_std))
#   beta_r2 = 0.75, gamma = 0.1
#   y_std = (y - mean(y)) / sd(y)
#-----------------------------
missing_fn <- function(X, W = NULL, Y = NULL) {
  y_std   <- if (!is.null(Y)) (Y - mean(Y)) / sd(Y) else rep(0, nrow(X))
  logit_p <- alpha_r + 0.75 * X[, "X2"] + 0.1 * y_std
  p_miss  <- pnorm(logit_p)   # probit link
  rbinom(nrow(X), 1, p_miss)
}

dgp_spec <- make_dgp_spec(
  n          = n,
  p          = p,
  Sigma      = Sigma,
  tau_fn     = tau_fn,
  y_fn       = y_fn,
  w_fn       = w_fn,
  missing_fn = missing_fn,
  beta_y     = beta_y,
  sigma_y    = sigma_y,
  miss_prop  = miss_prop
)