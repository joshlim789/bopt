# gibbs_spec.R
# -------------------------------------------------------
# Hyperparameters and settings for the BART Gibbs sampler.
# Requires model_spec.R to be sourced first (provides
# dgp_spec, n, beta_y, sigma_y, miss_prop).
# -------------------------------------------------------

if (!exists("dgp_spec")) {
  source("helpers.R")
  source("model_spec.R")
}

# -------------------------------------------------------
# Sampler iterations
# -------------------------------------------------------
n_burnin       <- 200    # BART-only burn-in sweeps (before Gibbs loop starts)
n_gibbs_burnin <- 1000   # full Gibbs burn-in (BART+OMIT+probit, draws discarded)
                         # addresses rogue replicates caused by bad t_star init;
                         # chain has time to recover before CATE accumulation begins
n_iter         <- 20000  # post-burn-in Gibbs iterations (CATE accumulation)

# -------------------------------------------------------
# BART hyperparameters  (Chipman, George & McCulloch 2010)
# -------------------------------------------------------
n_trees  <- 200    # number of trees m in the ensemble
                   # (200 is the CGM10 default; dbarts default is also 200)

# Leaf value prior: mu_{jl} ~ N(0, sigma_mu^2)
# sigma_mu^2 = (0.5 / (k * sqrt(m)))^2
# k = 2 ensures ~95% of fitted values lie in [-0.5, 0.5] after scaling
k_bart   <- 2

# Residual variance prior: sigma^2 ~ Inv-Gamma(nu/2, nu*lambda/2)
# nu = 3 (CGM10 default)
# lambda chosen so the prior 90th percentile equals the naive sigma^2 hat
# (dbarts computes this automatically when sigmaEstimate is not set)
nu_bart  <- 3

# -------------------------------------------------------
# Probit prior: beta ~ N(0, Sigma_beta)
# A diagonal prior with variance c_beta on each coefficient.
# c_beta = 10 is weakly informative for a probit on standardised predictors.
# -------------------------------------------------------
c_beta      <- 10
Sigma_beta  <- diag(c_beta, ncol(dgp_spec$Sigma) + 1)  # p covariates + intercept
# NOTE: +1 for intercept; the probit design matrix will include a column of 1s

# -------------------------------------------------------
# Random seed for reproducibility
# -------------------------------------------------------
gibbs_seed <- 42

# -------------------------------------------------------
# Output
# -------------------------------------------------------
# Subdirectory inside Simulations/ where results are saved
gibbs_out_label <- "gibbs_bart"
