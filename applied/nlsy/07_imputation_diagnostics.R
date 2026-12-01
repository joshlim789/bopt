# 07_imputation_diagnostics.R
# -------------------------------------------------------------------
# Diagnostics for the imputations, following the three categories of
# Abayomi, Gelman and Levy (2008): displays of the completed data,
# comparisons of observed against imputed values, and checks of the
# observed data against the model that generated the imputations.
#
# THE TRAP THIS SCRIPT IS BUILT AROUND. The obvious diagnostic --- compare
# the marginal distribution of imputed values to that of observed values ---
# is misleading under MAR, and misleading in a predictable direction. Here
# income nonresponse concentrates among younger, lower-AFQT mothers, so the
# imputed treatment rate SHOULD sit below the observed one. It does (14%
# against 23%). Marginal agreement would be evidence of a problem, not of
# success. The marginal panel is therefore always plotted beside the
# propensity-stratified version, which is the comparison MAR actually
# licenses: conditional on what drives missingness, imputed and observed
# rates should agree.
#
# Outputs (to --outdir):
#   fig_nlsy_diag_marginal.pdf   marginal vs propensity-stratified, Y only
#                                (treatment panels dropped 12 Nov 2026: the
#                                paper's Table 5 and text carry them)
#   fig_nlsy_diag_ppc.pdf        posterior predictive checks on observed data
#   fig_nlsy_diag_trace.pdf      chain traces for the imputed treatments
#   nlsy_completed_table1.csv    completed-data Table 1 by treatment arm
#   nlsy_diagnostics.txt         numerical summary
#
# Usage (from applied/nlsy/):
#   Rscript 07_imputation_diagnostics.R --outdir ../results
# -------------------------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(f, d) { i <- which(args == f); if (!length(i)) d else args[i+1] }
indir  <- get_arg("--indir",  "../results_nlsy")
outdir <- get_arg("--outdir", "../results")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

r <- readRDS(file.path(indir, "nlsy_methods_seed1.rds"))
im <- r$imputations
if (is.null(im)) stop("No imputation draws in the saved run. Re-run 02_run_methods_nlsy.R.")
W <- im$observed$W; Y <- im$observed$Y; X <- im$observed$X
mw <- im$miss_w; my <- im$miss_y
obs_w <- setdiff(seq_along(W), mw); obs_y <- setdiff(seq_along(Y), my)

ink <- "#012169"; warm <- "#C84E00"; grey <- "#8A9099"
pal <- function(a, col = ink) adjustcolor(col, alpha.f = a)
base_par <- function(...) par(mar = c(3.8, 3.8, 2.0, 0.8), mgp = c(2.3, 0.5, 0),
                              tcl = -0.22, family = "sans", las = 1, bty = "n", ...)

# Propensity from the BOPiT probit draws, averaged over the posterior.
# A missing covariate enters at the posterior mean of its imputations
# (until 6 Nov 2026 it was set to 0, i.e. the mean of a standardized
# covariate or "no" for a binary one).
Xc_bar <- X
for (v in names(im$x_miss))
  if (length(im$x_miss[[v]]))
    Xc_bar[im$x_miss[[v]], v] <- colMeans(im$bopit$X[[v]])
stopifnot(!anyNA(Xc_bar))
Xp <- cbind(1, Xc_bar)
e_hat <- pnorm(as.numeric(Xp %*% colMeans(im$bopit$beta)))

txt <- c("IMPUTATION DIAGNOSTICS", "")

# ---- 1. marginal vs propensity-stratified ----------------------------
# treatment comparisons: numbers only (reported in nlsy_diagnostics.txt and
# Table 5 of the paper), no longer plotted
rate_imp <- mean(im$bopit$W)          # over draws and units
rate_obs <- mean(W[obs_w])
br <- unique(quantile(e_hat, seq(0, 1, length.out = 9))); br[1] <- -Inf
br[length(br)] <- Inf
st <- cut(e_hat, br, labels = FALSE)
po <- tapply(W[obs_w], st[obs_w], mean)
pi_ <- tapply(colMeans(im$bopit$W), st[mw], mean)
ks <- sort(intersect(names(po), names(pi_)))

pdf(file.path(outdir, "fig_nlsy_diag_marginal.pdf"), width = 7.2, height = 2.9)
base_par(mfrow = c(1, 2))

# (a) outcome, marginal
if (length(my)) {
  do <- density(Y[obs_y]); di <- density(as.numeric(im$bopit$Y))
  plot(do, col = ink, lwd = 2, main = "", xlab = "PIAT math score",
       ylim = c(0, max(do$y, di$y) * 1.05), col.axis = grey, cex.axis = 0.9)
  lines(di, col = warm, lwd = 2, lty = 2)
  legend("topright", bty = "n", cex = 0.78, lwd = 2, lty = c(1, 2),
         col = c(ink, warm), text.col = c(ink, warm),
         legend = c("observed", "imputed"))
  title("(a) Outcome, marginal", adj = 0, cex.main = 0.95, font.main = 1)

  # (b) outcome, stratified
  mo <- tapply(Y[obs_y], st[obs_y], mean)
  mi <- tapply(colMeans(im$bopit$Y), st[my], mean)
  ks2 <- sort(intersect(names(mo), names(mi)))
  plot(as.numeric(mo[ks2]), as.numeric(mi[ks2]), pch = 19, col = ink, cex = 1.1,
       xlab = "Observed mean PIAT in stratum", ylab = "Imputed mean PIAT",
       col.axis = grey, cex.axis = 0.9)
  abline(0, 1, col = warm, lty = 2, lwd = 1.5)
  title("(b) Outcome, by propensity stratum", adj = 0, cex.main = 0.95, font.main = 1)
}
dev.off()

txt <- c(txt, "MARGINAL VERSUS STRATIFIED",
  sprintf("  observed P(treated)          %.3f", rate_obs),
  sprintf("  imputed  P(treated)          %.3f   (lower, as MAR predicts)", rate_imp),
  sprintf("  stratified corr(obs, imp)    %.3f",
          cor(as.numeric(po[ks]), as.numeric(pi_[ks]))),
  sprintf("  mean |obs - imp| by stratum  %.3f",
          mean(abs(as.numeric(po[ks]) - as.numeric(pi_[ks])))), "",
  "  octiles of e_hat (paper Table 7)",
  sprintf("  %d  %.3f-%.3f  n_obs %4d  n_imp %4d  observed %.3f  imputed %.3f",
          as.integer(ks),
          sapply(ks, function(k) min(e_hat[st == as.integer(k)])),
          sapply(ks, function(k) max(e_hat[st == as.integer(k)])),
          as.integer(table(st[obs_w])[ks]), as.integer(table(st[mw])[ks]),
          as.numeric(po[ks]), as.numeric(pi_[ks])), "")
if (length(my)) {
  yi_bar <- colMeans(im$bopit$Y)         # posterior mean of each imputed outcome
  d_st <- as.numeric(mi[ks2]) - as.numeric(mo[ks2])
  txt <- c(txt, "OUTCOME, IMPUTED VERSUS OBSERVED",
    sprintf("  observed outcomes: mean %.2f, sd %.2f (n = %d)",
            mean(Y[obs_y]), sd(Y[obs_y]), length(obs_y)),
    sprintf("  imputed outcomes, pooled over units and draws: mean %.2f, sd %.2f",
            mean(im$bopit$Y), sd(as.numeric(im$bopit$Y))),
    sprintf("  posterior means of the imputed outcomes: mean %.2f, sd %.2f",
            mean(yi_bar), sd(yi_bar)),
    sprintf("  by stratum, mean of posterior-mean imputed minus mean observed: average %.2f, max |.| %.2f, corr %.3f",
            mean(d_st), max(abs(d_st)), cor(as.numeric(mo[ks2]), as.numeric(mi[ks2]))), "")
}

# ---- 2. posterior predictive checks on OBSERVED data -----------------
# Only observed values are used here, so this check does not rest on any
# untestable assumption about the missing ones.
pdf(file.path(outdir, "fig_nlsy_diag_ppc.pdf"), width = 7.2, height = 3.0)
base_par(mfrow = c(1, 3))

tau_bar <- colMeans(r$results$bopit$draws)
resid_proxy <- NULL
if (length(obs_y)) {
  # observed outcome against the propensity, with the imputed overlaid
  plot(e_hat[obs_y], Y[obs_y], pch = 16, cex = 0.18, col = pal(.10),
       xlab = "Propensity e(x)", ylab = "PIAT math", col.axis = grey, cex.axis = 0.9)
  points(e_hat[my], colMeans(im$bopit$Y), pch = 16, cex = 0.18, col = pal(.30, warm))
  lo <- loess(Y[obs_y] ~ e_hat[obs_y]); og <- seq(min(e_hat), max(e_hat), length.out = 60)
  lines(og, predict(lo, og), col = ink, lwd = 2)
  title("Outcome vs propensity", adj = 0, cex.main = 0.92, font.main = 1)
  legend("topleft", bty = "n", cex = 0.7, pch = 16, col = c(ink, warm),
         text.col = c(ink, warm), legend = c("observed", "imputed"))

  # residual structure: observed Y minus its stratum mean, by covariate
  sm <- ave(Y[obs_y], st[obs_y], FUN = mean)
  rs <- Y[obs_y] - sm
  plot(X[obs_y, "afqt"], rs, pch = 16, cex = 0.18, col = pal(.10),
       xlab = "Mother's AFQT (standardised)", ylab = "Residual",
       col.axis = grey, cex.axis = 0.9)
  abline(h = 0, col = warm, lwd = 1.4)
  lo2 <- loess(rs ~ X[obs_y, "afqt"], na.action = na.exclude)
  ag <- seq(min(X[obs_y,"afqt"], na.rm=TRUE), max(X[obs_y,"afqt"], na.rm=TRUE), length.out = 60)
  lines(ag, predict(lo2, ag), col = ink, lwd = 2)
  title("Residuals by covariate", adj = 0, cex.main = 0.92, font.main = 1)
  resid_proxy <- rs
}
# imputed treated count: posterior, against the propensity-implied expectation
nW <- rowSums(im$bopit$W)
hist(nW, breaks = 30, col = pal(.55), border = "white", main = "",
     xlab = "Imputed treated count", ylab = "Draws", col.axis = grey, cex.axis = 0.9)
abline(v = sum(e_hat[mw]), col = warm, lwd = 2)
title("Imputed treated count", adj = 0, cex.main = 0.92, font.main = 1)
mtext("line = propensity expectation", side = 3, adj = 1, cex = 0.66, col = warm)
dev.off()

txt <- c(txt, "POSTERIOR PREDICTIVE",
  sprintf("  imputed treated count: %.0f [%.0f, %.0f] over draws",
          mean(nW), quantile(nW, .025), quantile(nW, .975)),
  sprintf("  propensity-implied expectation: %.0f", sum(e_hat[mw])), "")

# ---- 2b. posterior predictive checks: re-guessing the OBSERVED data ----
# The strongest of the three checks. Take the units whose
# values we DO observe, re-draw them from the model exactly as the sampler
# would have imputed them had they been missing, and compare. This rests on
# no untestable assumption: both sides of the comparison are in hand.
#
# For the outcome that is a distributional comparison. For the treatment it
# is sharper -- the sharpened q-hat the OMIT step would have used is a
# probability, so among observed units with q-hat near 0.3 roughly 30% should
# actually be treated. That is a calibration check on the imputation
# mechanism itself rather than on its marginal output.
bp <- im$bopit
if (!is.null(bp$Y_rep)) {
  pdf(file.path(outdir, "fig_nlsy_diag_ppc.pdf"), width = 7.2, height = 5.6)
  base_par(mfrow = c(2, 2))

  # (a) outcome: replicated vs observed densities
  yo <- Y[bp$obs_y_idx]
  do_ <- density(yo); dr_ <- density(as.numeric(bp$Y_rep))
  plot(do_, col = ink, lwd = 2, main = "", xlab = "PIAT math score",
       ylim = c(0, max(do_$y, dr_$y) * 1.05), col.axis = grey, cex.axis = 0.9)
  lines(dr_, col = warm, lwd = 2, lty = 2)
  legend("topright", bty = "n", cex = 0.78, lwd = 2, lty = c(1, 2),
         col = c(ink, warm), text.col = c(ink, warm),
         legend = c("observed", "replicated"))
  title("(a) Outcome: replicated vs observed", adj = 0, cex.main = 0.95,
        font.main = 1)

  # (b) outcome: replicated summaries against the realised value
  stat <- function(f) c(obs = f(yo), rep = apply(bp$Y_rep, 1, f))
  qs <- c(0.1, 0.25, 0.5, 0.75, 0.9)
  oq <- quantile(yo, qs); rq <- t(apply(bp$Y_rep, 1, quantile, qs))
  plot(oq, colMeans(rq), pch = 19, col = ink, cex = 1.1,
       xlab = "Observed quantile", ylab = "Replicated quantile",
       col.axis = grey, cex.axis = 0.9)
  segments(oq, apply(rq, 2, quantile, .025), oq, apply(rq, 2, quantile, .975),
           col = ink, lwd = 1.4)
  abline(0, 1, col = warm, lty = 2, lwd = 1.5)
  title("(b) Outcome quantiles, 10th-90th", adj = 0, cex.main = 0.95,
        font.main = 1)

  # (c) treatment: calibration of the sharpened q against realised W
  wo <- W[bp$obs_w_idx]; qm <- colMeans(bp$q_obs)
  cb <- unique(quantile(qm, seq(0, 1, length.out = 11))); cb[1] <- -Inf
  cb[length(cb)] <- Inf
  cg <- cut(qm, cb, labels = FALSE)
  px <- tapply(qm, cg, mean); py <- tapply(wo, cg, mean)
  nn <- tapply(wo, cg, length)
  se <- sqrt(py * (1 - py) / nn)
  plot(px, py, pch = 19, col = ink, cex = 1.1, xlim = 0:1, ylim = 0:1,
       xlab = expression(paste("Mean sharpened ", hat(q))),
       ylab = "Observed P(treated)", col.axis = grey, cex.axis = 0.9)
  segments(px, py - 1.96*se, px, py + 1.96*se, col = ink, lwd = 1.4)
  abline(0, 1, col = warm, lty = 2, lwd = 1.5)
  title("(c) Treatment: calibration", adj = 0, cex.main = 0.95, font.main = 1)

  # (d) treatment: replicated count against the realised count
  set.seed(20261106)                     # unseeded before 6 Nov 2026
  wrep <- rowSums(matrix(rbinom(length(bp$q_obs), 1L, as.numeric(bp$q_obs)),
                         nrow = nrow(bp$q_obs)))
  hist(wrep, breaks = 30, col = pal(.55), border = "white", main = "",
       xlab = "Replicated treated count", ylab = "Draws",
       col.axis = grey, cex.axis = 0.9)
  abline(v = sum(wo), col = warm, lwd = 2)
  title("(d) Treated count among observed", adj = 0, cex.main = 0.95,
        font.main = 1)
  mtext("line = realized", side = 3, adj = 1, cex = 0.68, col = warm)
  dev.off()

  cal_err <- mean(abs(as.numeric(px) - as.numeric(py)))
  ppp <- mean(wrep >= sum(wo))
  txt <- c(txt, "POSTERIOR PREDICTIVE: RE-GUESSING THE OBSERVED DATA",
    sprintf("  outcome  observed mean %.2f sd %.2f", mean(yo), sd(yo)),
    sprintf("           replicated   %.2f    %.2f",
            mean(bp$Y_rep), mean(apply(bp$Y_rep, 1, sd))),
    sprintf("           quantile agreement (max |obs-rep|): %.2f",
            max(abs(oq - colMeans(rq)))),
    sprintf("  treatment calibration: mean |q-hat - observed rate| = %.3f over 10 bins",
            cal_err),
    sprintf("           realised treated count %d; replicated %.0f [%.0f, %.0f]",
            sum(wo), mean(wrep), quantile(wrep, .025), quantile(wrep, .975)),
    sprintf("           tail probability %.2f", ppp), "")
}

# ---- 3. chain traces -------------------------------------------------
pdf(file.path(outdir, "fig_nlsy_diag_trace.pdf"), width = 7.2, height = 2.9)
base_par(mfrow = c(1, 2))
nb <- im$bopit$n_burnin
tn <- im$bopit$trace_nW; tf <- im$bopit$trace_flip
plot(seq_along(tn), tn, type = "l", col = pal(.75), lwd = 0.7,
     xlab = "Iteration", ylab = "Imputed treated count",
     col.axis = grey, cex.axis = 0.9)
abline(v = nb, col = warm, lty = 2)
title("Imputed treated count", adj = 0, cex.main = 0.92, font.main = 1)
mtext("dashed = end of burn-in", side = 3, adj = 1, cex = 0.66, col = warm)
plot(seq_along(tf), tf, type = "l", col = pal(.75), lwd = 0.7,
     xlab = "Iteration", ylab = "Fraction of treatments flipped",
     col.axis = grey, cex.axis = 0.9)
abline(v = nb, col = warm, lty = 2)
title("Per-iteration flip rate", adj = 0, cex.main = 0.92, font.main = 1)
dev.off()

post <- (nb + 1):length(tn)
txt <- c(txt, "CHAIN",
  sprintf("  imputed treated count: sd %.1f over post-burn-in draws", sd(tn[post])),
  sprintf("  flip rate: %.3f | MH acceptance: %.3f", mean(tf[post]), r$mh_accept),
  if (sd(tn[post]) < 1) "  WARNING: count is frozen -- possible absorbing state"
  else "  count is moving, so the chain is not in an absorbing state", "")

# ---- 4. completed-data Table 1 ---------------------------------------
# Treatment status uses the posterior modal imputation for children whose
# treatment was never observed.
Wc <- W; Wc[mw] <- as.integer(colMeans(im$bopit$W) > 0.5)
Yc <- Y; if (length(my)) Yc[my] <- colMeans(im$bopit$Y)
Xc <- X
for (nm in names(im$bopit$X)) Xc[im$x_miss[[nm]], nm] <- colMeans(im$bopit$X[[nm]])

vars <- c("afqt", "mom_age", "bweight", "sex", "race_black", "race_hisp",
          "mom_coll", "breastfed")
t1 <- do.call(rbind, lapply(vars, function(v) data.frame(
  variable = v,
  treated_completed = mean(Xc[Wc == 1, v]),
  control_completed = mean(Xc[Wc == 0, v]),
  treated_observed  = mean(X[W %in% 1, v], na.rm = TRUE),
  control_observed  = mean(X[W %in% 0, v], na.rm = TRUE))))
t1 <- rbind(data.frame(variable = "PIAT math",
  treated_completed = mean(Yc[Wc == 1]), control_completed = mean(Yc[Wc == 0]),
  treated_observed = mean(Y[W %in% 1], na.rm = TRUE),
  control_observed = mean(Y[W %in% 0], na.rm = TRUE)), t1)
write.csv(t1, file.path(outdir, "nlsy_completed_table1.csv"), row.names = FALSE)

txt <- c(txt, "COMPLETED-DATA TABLE 1 (completed vs observed-only means)",
  sprintf("  %-12s %9s %9s %9s %9s", "variable", "trt(comp)", "ctl(comp)",
          "trt(obs)", "ctl(obs)"),
  sprintf("  %-12s %9.2f %9.2f %9.2f %9.2f", t1$variable, t1$treated_completed,
          t1$control_completed, t1$treated_observed, t1$control_observed))

writeLines(txt, file.path(outdir, "nlsy_diagnostics.txt"))
cat(txt, sep = "\n")
cat(sprintf("\n\nWrote 3 figures + table to %s\n", outdir))
