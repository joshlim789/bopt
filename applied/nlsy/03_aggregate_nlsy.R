# 03_aggregate_nlsy.R
# -------------------------------------------------------------------
# Aggregates the multi-seed NLSY method runs from 02_run_methods_nlsy.R.
#
# The data are fixed -- this is real NLSY, not resampled -- so variation
# across seeds is Monte Carlo error in each estimator (MICE draws, OMIT
# Bernoulli and posterior draws, BART MCMC, the BOPiT chain), NOT sampling
# variability. Two different things are therefore reported and must not be
# conflated:
#
#   SE     inferential uncertainty about the ATE (posterior SD, or Rubin)
#   MC sd  reproducibility of the estimator itself across seeds
#
# A method can have a large SE and a tiny MC sd; that combination means the
# point estimate is stable but the data cannot pin the effect down.
#
# Usage (from applied/nlsy/):
#   Rscript 03_aggregate_nlsy.R --indir ../results_nlsy --outdir ../results
# -------------------------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(f, d) { i <- which(args == f); if (!length(i)) d else args[i+1] }
indir  <- get_arg("--indir",  "../results_nlsy")
outdir <- get_arg("--outdir", "../results")
nbins  <- as.integer(get_arg("--nbins", "12"))
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

files <- list.files(indir, pattern = "^nlsy_methods_seed[0-9]+\\.rds$",
                    full.names = TRUE)
if (!length(files)) stop("No nlsy_methods_seed*.rds under ", indir)
reps <- lapply(files, readRDS)
cat(sprintf("seeds: %d | n = %d | W missing %.1f%%\n",
            length(reps), reps[[1]]$n, 100 * reps[[1]]$frac_miss_w))

lab <- c(cc = "Complete Case", mice_rf = "MICE:rf", bopit = "BOPT")
col <- c(cc = "#4A5058", mice_rf = "#C84E00", bopit = "#012169")
lty <- c(cc = 2, mice_rf = 4, bopit = 1)
keys <- intersect(names(lab),
                  Reduce(intersect, lapply(reps, function(r) names(r$results))))

# ---- ATE table -------------------------------------------------------
grab <- function(k, f) vapply(reps, function(r) {
  v <- r$results[[k]][[f]]; if (is.null(v)) NA_real_ else v }, numeric(1))

ate <- do.call(rbind, lapply(keys, function(k) {
  a <- grab(k, "ate"); s <- grab(k, "ate_se"); fmi <- grab(k, "fmi")
  data.frame(method = lab[k], ate = mean(a), mc_sd = sd(a),
             se = mean(s), fmi = mean(fmi), row.names = NULL)
}))
print(ate, row.names = FALSE, digits = 3)
write.csv(ate, file.path(outdir, "nlsy_ate.csv"), row.names = FALSE)

tex <- c("\\begin{table}[ht]", "\\centering", "\\small",
  "\\caption{Average treatment effect of top-quartile family income at birth",
  " on the PIAT mathematics standard score, NLSY79 Children and Young Adults.",
  sprintf(" $n = %d$ children with the treatment missing for %.1f\\%% of them.",
          reps[[1]]$n, 100 * reps[[1]]$frac_miss_w),
  " SE is the posterior standard deviation for the single-chain methods and",
  " Rubin's rule for the multiply-imputed ones; MC sd is the standard",
  sprintf(" deviation of the point estimate across %d seeds on the same data,",
          length(reps)),
  " and measures reproducibility of the estimator rather than uncertainty",
  " about the effect. FMI is the fraction of missing information.}",
  "\\label{tab:nlsy_ate}", "\\begin{tabular}{lcccc}", "\\toprule",
  "Method & ATE & (SE) & MC sd & FMI \\\\", "\\midrule")
for (i in seq_len(nrow(ate)))
  tex <- c(tex, sprintf("%s & %.3f & (%.3f) & %.3f & %s \\\\",
    ate$method[i], ate$ate[i], ate$se[i], ate$mc_sd[i],
    if (is.na(ate$fmi[i])) "---" else sprintf("%.2f", ate$fmi[i])))
tex <- c(tex, "\\bottomrule", "\\end{tabular}", "\\end{table}")
writeLines(tex, file.path(outdir, "nlsy_ate.tex"))

# ---- CATE surface against maternal AFQT ------------------------------
# AFQT is the strongest covariate predictor of child PIAT score, so it is
# the natural axis on which to ask whether the income effect is
# heterogeneous. All methods are binned identically: comparing a binned
# mean for one method against a smooth curve for another would manufacture
# a difference wherever the surface is curved.
afqt <- reps[[1]]$afqt
brks <- unique(quantile(afqt, seq(0, 1, length.out = nbins + 1)))
brks[1] <- -Inf; brks[length(brks)] <- Inf
bin <- cut(afqt, breaks = brks, labels = FALSE)
bx  <- as.numeric(tapply(afqt, bin, mean))

# The curve is a BIN AVERAGE, so its uncertainty is the posterior of that
# average -- computed by taking the bin mean within each retained draw and
# reading off quantiles. Two wrong alternatives were tried first and are
# worth naming: the standard error of the binned mean treats unit-level
# tau-hat as independent when they share a model (far too narrow), and the
# mean per-unit interval describes an individual child's CATE rather than
# the average (far too wide).
curves <- lapply(keys, function(k) {
  dr <- reps[[1]]$results[[k]]$draws
  if (is.null(dr)) {
    tau <- rowMeans(sapply(reps, function(r) r$results[[k]]$tau_hat))
    return(list(mu = as.numeric(tapply(tau, bin, mean)), lo = NULL, hi = NULL))
  }
  # (draws x bins) matrix of bin means
  bm <- vapply(sort(unique(bin[!is.na(bin)])), function(b)
    rowMeans(dr[, which(bin == b), drop = FALSE]), numeric(nrow(dr)))
  list(mu = colMeans(bm),
       lo = apply(bm, 2, quantile, 0.025),
       hi = apply(bm, 2, quantile, 0.975))
})
names(curves) <- keys

pdf(file.path(outdir, "fig_nlsy_cate_afqt.pdf"), width = 6.8, height = 4.4)
par(mar = c(3.9, 3.9, 1.1, 0.8), mgp = c(2.4, 0.5, 0), tcl = -0.22,
    family = "sans", las = 1, bty = "n")
yl <- range(unlist(lapply(curves, function(c) c(c$mu, c$lo, c$hi))), na.rm = TRUE)
yl[2] <- yl[2] + 0.30 * diff(yl)
plot(NA, xlim = range(bx), ylim = yl, xlab = "Mother's AFQT percentile",
     ylab = "Estimated CATE (PIAT points)", col.axis = "#8A9099", cex.axis = 0.95)
abline(h = 0, col = "#C8CDD3", lwd = 1)
for (k in keys) {
  if (!is.null(curves[[k]]$lo))
    polygon(c(bx, rev(bx)), c(curves[[k]]$lo, rev(curves[[k]]$hi)),
            col = adjustcolor(col[k], alpha.f = 0.13), border = NA)
  lines(bx, curves[[k]]$mu, col = col[k], lty = lty[k],
        lwd = if (k == "bopit") 2.8 else 1.9)
}

legend("top", bty = "n", ncol = 3, cex = 0.84, seg.len = 2.2,
       col = col[keys], text.col = col[keys], legend = lab[keys],
       lwd = 2, lty = lty[keys])
dev.off()

cat(sprintf("\nWrote nlsy_ate.csv, nlsy_ate.tex, fig_nlsy_cate_afqt.pdf to %s\n",
            outdir))
