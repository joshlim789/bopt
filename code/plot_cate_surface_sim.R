# plot_cate_surface_sim.R
# -------------------------------------------------------
# Figure 1: estimated CATE surfaces under 30% MAR missing treatments.
#
# DESIGN (revised 2026-08-31 to match the elevator-pitch figure):
# sweep X2 across a grid with every other covariate held at 0, and plot what
# each method thinks tau(x) is against the truth at the same x. Better than
# the binned-test-set version it replaces:
#
#   * no binning, so no Jensen artefact -- tau-hat(x) and tau(x) are compared
#     at the same point, not a bin mean against a smooth curve;
#   * BART's step surface is visible instead of smoothed away;
#   * the Gibbs posterior gives an honest 95% credible band directly.
#
# One replicate, for illustration -- a picture of a fitted surface, not a
# Monte Carlo estimate. Aggregate performance is the MSE table.
#
# Self-contained: does NOT source helpers.R (which loads grf/missForest).
#
# Usage (from code/):
#   Rscript plot_cate_surface_sim.R
#   Rscript plot_cate_surface_sim.R --replot      # restyle from saved curves
#   Flags: --seed, --n, --n-iter, --n-gibbs-burnin, --M, --outdir
#
# Revised 2026-11-04: n defaults to 500, the training size every Sec. 4
# result actually used, and Oracle:BART is the full chain run with every
# treatment observed (same length as BOPiT), as in the paper's tables.
#
# Revised again 2026-11-04: the data are now exactly replicate <seed>'s
# training data in the Sec. 4 runs -- generate_data() draws 1,000 units with
# model_spec.R's mechanism (R = 1 means MISSING, alpha_r = qnorm(0.3), so
# treatments go missing at HIGH X2) and run_replicate.R trained on units
# 1..n. The earlier version drew n units afresh with the mechanism reversed
# (missing at low X2). Default seed 344: the replicate whose MSEs for
# Oracle:BART, complete case, OMIT:BART and BOPiT are all within 3.3
# percentile points of their medians over seeds 1-1000 (R-hat <= 1.1).
#
# Output: <outdir>/fig_cate_surface_sim.pdf
#         <outdir>/cate_surface_curves.csv
# -------------------------------------------------------

suppressPackageStartupMessages({
  library(methods); library(MASS); library(dbarts); library(truncnorm)
})

args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(f, d) { i <- which(args == f); if (!length(i)) d else args[i + 1] }

seed_arg       <- as.integer(get_arg("--seed", "344"))
n_iter         <- as.integer(get_arg("--n-iter", "2000"))
n_gibbs_burnin <- as.integer(get_arg("--n-gibbs-burnin", "300"))
M              <- as.integer(get_arg("--M", "20"))
outdir         <- get_arg("--outdir", "../summary")
replot         <- "--replot" %in% args
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
CURVES <- file.path(outdir, "cate_surface_curves.csv")

n <- as.integer(get_arg("--n", "500")); p <- 10L; rho <- 0.4
Sigma     <- toeplitz(rho^(0:(p - 1)))
beta_tau  <- 4; sigma_y <- 1; miss_prop <- 0.3
alpha_t   <- qnorm(0.4)
alpha_r   <- qnorm(miss_prop)          # P(missing), as in model_spec.R
n_draw    <- 1000L                     # replicate draw size (model_spec.R)
tau_fn    <- function(x2) 1 + (beta_tau - 1) * x2^2
n_trees <- 200L; n_burnin_bart <- 200L; n_draws_bart <- 400L
Sigma_beta <- diag(10, p + 1L)
XMIN <- -2.4; XMAX <- 2.4

if (!replot) {
  source("gibbs_helpers.R")
  # Same calls, in the same order, as helpers.R::generate_data(dgp_spec)
  set.seed(seed_arg)
  X <- MASS::mvrnorm(n_draw, mu = rep(0, p), Sigma = Sigma)
  colnames(X) <- paste0("X", seq_len(p))
  W_full <- rbinom(n_draw, 1, pnorm(alpha_t + 0.35 * X[, "X2"]))
  Y      <- 1 + X[, "X1"] + X[, "X2"]^2 + tau_fn(X[, "X2"]) * W_full +
            rnorm(n_draw, sd = sigma_y)
  Y_std  <- (Y - mean(Y)) / sd(Y)
  R      <- rbinom(n_draw, 1, pnorm(alpha_r + 0.75 * X[, "X2"] + 0.1 * Y_std))
  W_obs  <- ifelse(R == 1L, NA_integer_, W_full)
  keep   <- seq_len(n)                  # run_replicate.R trained on units 1..n
  X <- X[keep, , drop = FALSE]; W_full <- W_full[keep]; Y <- Y[keep]
  W_obs <- W_obs[keep]
  obs    <- !is.na(W_obs); miss_idx <- which(!obs)
  cat(sprintf("n = %d, missing = %.1f%%\n", n, 100 * mean(!obs)))

  x2_grid <- seq(XMIN, XMAX, length.out = 96)
  X_test  <- matrix(0, nrow = length(x2_grid), ncol = p)
  colnames(X_test) <- colnames(X)
  X_test[, "X2"] <- x2_grid
  n_test  <- nrow(X_test)
  tau_true <- tau_fn(x2_grid)

  run_bart <- function(X_tr, W_tr, Y_tr) {
    both <- rbind(data.frame(X_test, W = 1), data.frame(X_test, W = 0))
    fit <- dbarts::bart(x.train = data.frame(X_tr, W = as.numeric(W_tr)),
                        y.train = Y_tr, x.test = both,
                        ndpost = n_draws_bart, nskip = n_burnin_bart,
                        ntree = n_trees, verbose = FALSE, keeptrees = FALSE)
    fit$yhat.test[, seq_len(n_test), drop = FALSE] -
      fit$yhat.test[, seq_len(n_test) + n_test, drop = FALSE]
  }

  cat("Complete case...\n"); tau_cc <- colMeans(run_bart(X[obs, , drop = FALSE],
                                                         W_obs[obs], Y[obs]))
  cat("OMIT:BART...\n")
  ps    <- glm(W ~ ., data = data.frame(W = W_obs[obs], X[obs, , drop = FALSE]),
               family = binomial(link = "probit"))
  e_hat <- predict(ps, newdata = as.data.frame(X), type = "response")
  Xo <- X[obs, , drop = FALSE]; Yo <- Y[obs]; Wo <- W_obs[obs]
  b1 <- dbarts::bart(Xo[Wo == 1, , drop = FALSE], Yo[Wo == 1], X,
                     ndpost = 400L, nskip = 100L, ntree = n_trees, verbose = FALSE)
  b0 <- dbarts::bart(Xo[Wo == 0, , drop = FALSE], Yo[Wo == 0], X,
                     ndpost = 400L, nskip = 100L, ntree = n_trees, verbose = FALSE)
  mu1b <- colMeans(b1$yhat.test); mu0b <- colMeans(b0$yhat.test)
  sigb <- mean(c(b1$sigma, b0$sigma))
  q1 <- e_hat * dnorm(Y, mu1b, sigb); q0 <- (1 - e_hat) * dnorm(Y, mu0b, sigb)
  den <- q1 + q0
  q_bart <- ifelse(den < .Machine$double.eps, e_hat, q1 / den)
  tau_omit <- rowMeans(sapply(seq_len(M), function(k) {
    W_k <- W_obs
    W_k[miss_idx] <- rbinom(length(miss_idx), 1L, q_bart[miss_idx])
    colMeans(run_bart(X, W_k, Y))
  }))

  # Full chain; with W_tr fully observed there is nothing to impute and it is
  # Oracle:BART run for as long as BOPiT
  run_chain <- function(W_tr, W_init, chain_seed) {
    set.seed(chain_seed)
    g <- gibbs_init(X_train = X, Y_train = Y, W_train = W_tr,
                    n_trees = n_trees, n_burnin = n_burnin_bart,
                    nu = 3, k = 2, Sigma_beta = Sigma_beta,
                    seed = chain_seed, W_init = W_init)
    sampler <- g$sampler; beta <- g$beta; t_star <- g$t_star
    W_col <- p + 1L
    draws <- matrix(NA_real_, n_iter, n_test)
    for (s in seq_len(n_gibbs_burnin + n_iter)) {
      update_bart_treatment(sampler, t_star, W_col)
      bout   <- bart_sweep(sampler, X)
      if (length(g$miss_idx))
        t_star <- omit_step(Y, g$X_probit, bout$mu_hat_1, bout$mu_hat_0,
                            bout$sigma, beta, g$miss_idx, t_star)
      z      <- draw_z(t_star, g$X_probit, beta)
      beta   <- draw_beta(z, g$X_probit, g$V_bar)
      if (s > n_gibbs_burnin)
        draws[s - n_gibbs_burnin, ] <- eval_cate(sampler, X_test)
      if (s %% 500 == 0) cat(sprintf("  iter %d\n", s))
    }
    draws
  }

  cat("BOPiT (init)...\n")
  set.seed(seed_arg + 1000L)
  W_init <- W_obs
  W_init[miss_idx] <- rbinom(length(miss_idx), 1L,
                             pmin(pmax(q_bart[miss_idx], 0.05), 0.95))
  tau_draws <- run_chain(W_obs, W_init, seed_arg + 1000L)
  cat("Oracle (full chain, W observed)...\n")
  tau_oracle <- colMeans(run_chain(W_full, W_full, seed_arg + 2000L))
  curves <- data.frame(
    x2 = x2_grid, truth = tau_true, oracle = tau_oracle, cc = tau_cc,
    omit = tau_omit, gibbs = colMeans(tau_draws),
    gibbs_lo = apply(tau_draws, 2, quantile, 0.025),
    gibbs_hi = apply(tau_draws, 2, quantile, 0.975))
  write.csv(curves, CURVES, row.names = FALSE)

  cat("\nIntegrated |bias| over the grid:\n")
  for (nm in c("oracle", "cc", "omit", "gibbs"))
    cat(sprintf("  %-8s %.3f\n", nm, mean(abs(curves[[nm]] - curves$truth))))
  ts <- abs(curves$x2) > 1.5
  cat("\nMean shortfall vs truth where |X2| > 1.5:\n")
  for (nm in c("oracle", "cc", "omit", "gibbs"))
    cat(sprintf("  %-8s %+.3f\n", nm, mean(curves[[nm]][ts] - curves$truth[ts])))
} else {
  curves <- read.csv(CURVES); cat("Replotting from saved curves.\n")
}

ink  <- "#012169"; warm <- "#C84E00"; dark <- "#4A5058"
teal <- "#339898"; soft <- "#8A9099"; grey <- "#9BA1A8"

# Two panels: the full range,
# and a zoom on 0.8 <= X2 <= 2.4 where treatments are mostly missing. The
# background darkens with the probability that a treatment is missing at that
# X2 (other covariates at 0, Y-term dropped), from model_spec.R's mechanism.
pmiss <- pnorm(alpha_r + 0.75 * curves$x2)
bg    <- rgb(colorRamp(c("white", "#F2D2BC"))(pmiss) / 255)   # opaque, so no stripes
meth  <- list(oracle = list("Oracle:BART",   grey, 4, 1.9),
              cc     = list("Complete Case", dark, 2, 1.9),
              omit   = list("OMIT:BART",     teal, 3, 1.9),
              gibbs  = list("BOPT",          ink,  1, 2.6))
ZOOM  <- c(0.8, XMAX)
panel <- function(xr, yr, main) {
  plot(NA, xlim = xr, ylim = yr, xlab = expression(x[2]),
       ylab = expression(hat(tau)(x)), main = main, font.main = 1,
       cex.main = 0.95, col.main = soft, col.axis = soft, cex.axis = 0.95,
       cex.lab = 1.05)
  for (i in seq_len(nrow(curves) - 1))
    rect(curves$x2[i], yr[1], curves$x2[i + 1] + 0.01, yr[2], border = NA,   # overlap: no seams
         col = bg[i])
  polygon(c(curves$x2, rev(curves$x2)), c(curves$gibbs_lo, rev(curves$gibbs_hi)),
          col = adjustcolor(ink, alpha.f = 0.15), border = NA)
  lines(curves$x2, curves$truth, col = warm, lwd = 2.8)
  for (k in names(meth))
    lines(curves$x2, curves[[k]], col = meth[[k]][[2]], lty = meth[[k]][[3]],
          lwd = meth[[k]][[4]])
}
pdf(file.path(outdir, "fig_cate_surface_sim.pdf"), width = 8.2, height = 4.0)
par(mfrow = c(1, 2), mar = c(3.6, 3.6, 1.4, 0.8), mgp = c(2.2, 0.5, 0),
    tcl = -0.22, family = "sans", las = 1, bty = "n")
panel(range(curves$x2), c(0, 21), "Full range")
rect(ZOOM[1], 2, ZOOM[2], 19.5, border = soft, lty = 3)
panel(ZOOM, c(2, 19.5), "Where treatments are mostly missing")
legend("topleft", bty = "n", cex = 0.78, seg.len = 2,
       legend = c("Truth", sapply(meth, `[[`, 1)),
       col = c(warm, sapply(meth, `[[`, 2)), lty = c(1, sapply(meth, `[[`, 3)),
       lwd = c(2.8, sapply(meth, `[[`, 4)), text.col = c(warm, sapply(meth, `[[`, 2)))
dev.off()
cat(sprintf("\nWrote %s\n", file.path(outdir, "fig_cate_surface_sim.pdf")))
