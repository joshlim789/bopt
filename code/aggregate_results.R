# aggregate_results.R
# -------------------------------------------------------
# Reads all rep_NNNN.rds files, assembles summary stats,
# flags rogue replicates, and reports results both with
# and without rogues.
#
# Usage:
#   Rscript aggregate_results.R --indir results/ --outdir summary/
#
# Rogue definition: any replicate where gibbs_bart MSE
# exceeds ROGUE_MULT * oracle MSE in that same replicate.
# Results are reported twice: full sample and clean sample.
# -------------------------------------------------------

source("helpers.R")

args    <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default = NULL) {
  idx <- which(args == flag)
  if (length(idx) == 0) return(default)
  args[idx + 1]
}
indir      <- get_arg("--indir",       "results")
outdir     <- get_arg("--outdir",      "summary")
merge_indir <- get_arg("--merge-indir", NULL)            # optional: supplemental results dir to merge by seed
ROGUE_MULT <- as.numeric(get_arg("--rogue-mult", "10"))  # flag if gibbs > k * oracle
max_seed   <- get_arg("--max-seed", NULL)                # if set, keep only seeds <= N
n_clean    <- get_arg("--n-clean",  NULL)                # if set, accumulate until N clean reps in each panel

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# -------------------------------------------------------
# Load replicate files
# -------------------------------------------------------
rds_files <- list.files(indir, pattern = "^rep_[0-9]+\\.rds$",
                         full.names = TRUE)
cat(sprintf("Found %d replicate files\n", length(rds_files)))
if (length(rds_files) == 0) stop("No replicate files found in ", indir)

reps <- lapply(rds_files, readRDS)
ok   <- vapply(reps, function(r) !is.null(r$mses) && !is.null(r$coverages),
               logical(1))
if (any(!ok)) {
  cat(sprintf("WARNING: %d replicate(s) incomplete — dropping\n", sum(!ok)))
  reps <- reps[ok]
}

# -------------------------------------------------------
# Optional: merge supplemental results from a second dir
# Files must have the same format: list(seed, mses, coverages)
# New columns are added to the matching seed rows.
# -------------------------------------------------------
if (!is.null(merge_indir)) {
  merge_files <- list.files(merge_indir, pattern = "^rep_[0-9]+\\.rds$",
                             full.names = TRUE)
  cat(sprintf("Merge dir: %d files found in %s\n", length(merge_files), merge_indir))
  merge_reps  <- lapply(merge_files, readRDS)
  merge_ok    <- vapply(merge_reps, function(r) !is.null(r$mses) && !is.null(r$coverages),
                         logical(1))
  merge_reps  <- merge_reps[merge_ok]

  # Build lookup by seed
  merge_seeds <- vapply(merge_reps, `[[`, integer(1), "seed")
  merge_mse   <- lapply(merge_reps, `[[`, "mses")
  merge_cov   <- lapply(merge_reps, `[[`, "coverages")
  names(merge_mse) <- merge_seeds
  names(merge_cov) <- merge_seeds

  # Inject new columns into matching reps.
  # Use vapply (not lapply) so the merged values stay as a named numeric vector;
  # c(numeric_vector, list) would silently convert mses to a list-matrix.
  reps <- lapply(reps, function(r) {
    s <- as.character(r$seed)
    if (s %in% names(merge_mse)) {
      r$mses      <- c(r$mses,      vapply(merge_mse[[s]], as.numeric, numeric(1)))
      r$coverages <- c(r$coverages, vapply(merge_cov[[s]], as.numeric, numeric(1)))
    }
    r
  })
  cat(sprintf("Merged supplemental results for %d / %d seeds\n",
              sum(vapply(reps, function(r) !is.null(r$mses[["omit_posterior_bart"]]),
                         logical(1))),
              length(reps)))
}

if (!is.null(max_seed)) {
  max_seed  <- as.integer(max_seed)
  seeds_tmp <- vapply(reps, `[[`, integer(1), "seed")
  reps      <- reps[seeds_tmp <= max_seed]
  cat(sprintf("Filtered to seeds <= %d: %d replicates retained\n",
              max_seed, length(reps)))
}

R <- length(reps)
cat(sprintf("Using %d complete replicates\n", R))

# -------------------------------------------------------
# Assemble matrices
# -------------------------------------------------------
mse_mat <- do.call(rbind, lapply(reps, `[[`, "mses"))
cov_mat <- do.call(rbind, lapply(reps, `[[`, "coverages"))

# Strip any residual .mse / .coverage suffixes
strip_suffix <- function(nms, sfx) sub(paste0("\\.", sfx, "$"), "", nms)
colnames(mse_mat) <- strip_suffix(colnames(mse_mat), "mse")
colnames(cov_mat) <- strip_suffix(colnames(cov_mat), "coverage")

cat("MSE columns:      ", paste(colnames(mse_mat), collapse = ", "), "\n")
cat("Coverage columns: ", paste(colnames(cov_mat), collapse = ", "), "\n\n")

# -------------------------------------------------------
# Method keys and labels
# -------------------------------------------------------
method_keys <- c("oracle", "cc", "omit_lm", "omit_correct",
                  "omit_bart", "omit_posterior_bart",
                  "gibbs_oracle", "gibbs_bart",
                  "gibbs_bart_clip", "gibbs_bart_warm", "gibbs_bart_init",
                  "mice_rf_noY", "mice_rf_withY")
mse_keys    <- c(method_keys, "null")

# Only keep keys actually present
mse_keys    <- intersect(mse_keys,    colnames(mse_mat))
method_keys <- intersect(method_keys, colnames(cov_mat))
cov_keys    <- method_keys

method_labels <- c(
  oracle               = "Oracle (BART)",
  cc                   = "Complete Case",
  omit_lm              = "OMIT:lm",
  omit_correct         = "OMIT:Correct",
  omit_bart            = "OMIT:BART",
  omit_posterior_bart  = "OMIT:Posterior:BART",
  gibbs_oracle         = "Gibbs:Oracle",
  gibbs_bart           = "Gibbs:BART",
  gibbs_bart_clip      = "Gibbs:BART (clip)",
  gibbs_bart_warm      = "Gibbs:BART (warm)",
  gibbs_bart_init      = "Gibbs:BART (init)",
  mice_rf_noY          = "MICE rf, no $Y$",
  mice_rf_withY        = "MICE rf, with $Y$",
  null                 = "Null baseline"
)

mse_mat <- mse_mat[, mse_keys, drop = FALSE]
cov_mat <- cov_mat[, cov_keys, drop = FALSE]

# -------------------------------------------------------
# Rogue detection
# Primary flag: cold Gibbs:BART MSE > ROGUE_MULT * oracle MSE.
# Secondary flag: Gibbs:BART (init) MSE > ROGUE_MULT * oracle MSE.
# We use the within-replicate oracle as the reference since it
# captures the difficulty of that particular training draw.
# -------------------------------------------------------
seeds <- vapply(reps, `[[`, integer(1), "seed")

if ("gibbs_bart" %in% colnames(mse_mat) && "oracle" %in% colnames(mse_mat)) {
  rogue_flag <- mse_mat[, "gibbs_bart"] > ROGUE_MULT * mse_mat[, "oracle"]
} else {
  rogue_flag <- rep(FALSE, R)
}

if ("gibbs_bart_init" %in% colnames(mse_mat) && "oracle" %in% colnames(mse_mat)) {
  rogue_flag_init <- mse_mat[, "gibbs_bart_init"] > ROGUE_MULT * mse_mat[, "oracle"]
} else {
  rogue_flag_init <- rep(FALSE, R)
}

n_rogue      <- sum(rogue_flag)
n_rogue_init <- sum(rogue_flag_init)

cat(sprintf("Rogue replicates (gibbs_bart MSE > %g x oracle MSE):      %d / %d (%.1f%%)\n",
            ROGUE_MULT, n_rogue, R, 100 * n_rogue / R))
cat(sprintf("Rogue replicates (gibbs_bart_init MSE > %g x oracle MSE): %d / %d (%.1f%%)\n",
            ROGUE_MULT, n_rogue_init, R, 100 * n_rogue_init / R))

if (n_rogue > 0) {
  rogue_seeds <- seeds[rogue_flag]
  cat("Cold rogue seeds:", paste(sort(rogue_seeds), collapse = ", "), "\n\n")
  write.csv(data.frame(seed           = rogue_seeds,
                       gibbs_bart_mse = mse_mat[rogue_flag, "gibbs_bart"],
                       oracle_mse     = mse_mat[rogue_flag, "oracle"],
                       ratio          = mse_mat[rogue_flag, "gibbs_bart"] /
                                        mse_mat[rogue_flag, "oracle"]),
            file.path(outdir, "rogue_replicates.csv"), row.names = FALSE)
}

if (n_rogue_init > 0) {
  rogue_seeds_init <- seeds[rogue_flag_init]
  cat("Init rogue seeds:", paste(sort(rogue_seeds_init), collapse = ", "), "\n\n")
  write.csv(data.frame(seed                = rogue_seeds_init,
                       gibbs_bart_init_mse = mse_mat[rogue_flag_init, "gibbs_bart_init"],
                       oracle_mse          = mse_mat[rogue_flag_init, "oracle"],
                       ratio               = mse_mat[rogue_flag_init, "gibbs_bart_init"] /
                                             mse_mat[rogue_flag_init, "oracle"]),
            file.path(outdir, "rogue_replicates_init.csv"), row.names = FALSE)
} else {
  cat("Init rogue seeds: none\n\n")
}

# Clean sample: defined by cold Gibbs:BART rogues (captures hard DGP draws)
mse_mat_clean <- mse_mat[!rogue_flag, , drop = FALSE]
cov_mat_clean <- cov_mat[!rogue_flag, , drop = FALSE]
R_clean       <- sum(!rogue_flag)

# Clean-init sample: defined by Gibbs:BART (init) rogues (proposed method)
mse_mat_clean_init <- mse_mat[!rogue_flag_init, , drop = FALSE]
cov_mat_clean_init <- cov_mat[!rogue_flag_init, , drop = FALSE]
R_clean_init       <- sum(!rogue_flag_init)

# --n-clean override: accumulate seeds in order until both clean panels hit N reps.
# The "all" panel becomes all seeds up to that cutoff.
if (!is.null(n_clean)) {
  n_clean <- as.integer(n_clean)
  ord     <- order(seeds)
  rf_c    <- rogue_flag[ord]
  rf_i    <- rogue_flag_init[ord]

  cold_pos <- which(!rf_c)
  init_pos <- which(!rf_i)

  if (length(cold_pos) < n_clean)
    stop(sprintf("Only %d clean-cold reps available, need %d", length(cold_pos), n_clean))
  if (length(init_pos) < n_clean)
    stop(sprintf("Only %d clean-init reps available, need %d", length(init_pos), n_clean))

  cutoff   <- max(cold_pos[n_clean], init_pos[n_clean])
  seed_cut <- seeds[ord[cutoff]]
  keep     <- ord[seq_len(cutoff)]

  cat(sprintf("\n--n-clean %d: seed cutoff = %d, all-panel window = %d reps\n",
              n_clean, seed_cut, cutoff))

  mse_mat         <- mse_mat[keep, , drop = FALSE]
  cov_mat         <- cov_mat[keep, , drop = FALSE]
  seeds           <- seeds[keep]
  rogue_flag      <- rogue_flag[keep]
  rogue_flag_init <- rogue_flag_init[keep]
  R               <- cutoff

  cold_ok            <- which(!rogue_flag)
  mse_mat_clean      <- mse_mat[cold_ok[seq_len(n_clean)], , drop = FALSE]
  cov_mat_clean      <- cov_mat[cold_ok[seq_len(n_clean)], , drop = FALSE]
  R_clean            <- n_clean

  init_ok            <- which(!rogue_flag_init)
  mse_mat_clean_init <- mse_mat[init_ok[seq_len(n_clean)], , drop = FALSE]
  cov_mat_clean_init <- cov_mat[init_ok[seq_len(n_clean)], , drop = FALSE]
  R_clean_init       <- n_clean
}

# -------------------------------------------------------
# Summary helper
# -------------------------------------------------------
summarise_mat <- function(mat, r) {
  data.frame(
    mean   = colMeans(mat, na.rm = TRUE),
    sd     = apply(mat, 2, sd,       na.rm = TRUE),
    se     = apply(mat, 2, sd,       na.rm = TRUE) / sqrt(r),
    q025   = apply(mat, 2, quantile, 0.025, na.rm = TRUE),
    median = apply(mat, 2, quantile, 0.500, na.rm = TRUE),
    q975   = apply(mat, 2, quantile, 0.975, na.rm = TRUE)
  )
}

mse_summary            <- summarise_mat(mse_mat,            R)
cov_summary            <- summarise_mat(cov_mat,            R)
mse_summary_clean      <- summarise_mat(mse_mat_clean,      R_clean)
cov_summary_clean      <- summarise_mat(cov_mat_clean,      R_clean)
mse_summary_clean_init <- summarise_mat(mse_mat_clean_init, R_clean_init)
cov_summary_clean_init <- summarise_mat(cov_mat_clean_init, R_clean_init)

cat("==== MSE Summary (all replicates) ====\n");  print(round(mse_summary, 4))
cat("\n==== Coverage Summary (all replicates) ====\n"); print(round(cov_summary, 3))
cat(sprintf("\n==== MSE Summary (clean by cold Gibbs:BART: %d replicates) ====\n", R_clean))
print(round(mse_summary_clean, 4))
cat(sprintf("\n==== Coverage Summary (clean by cold Gibbs:BART: %d replicates) ====\n", R_clean))
print(round(cov_summary_clean, 3))
cat(sprintf("\n==== MSE Summary (clean by Gibbs:BART init: %d replicates) ====\n", R_clean_init))
print(round(mse_summary_clean_init, 4))
cat(sprintf("\n==== Coverage Summary (clean by Gibbs:BART init: %d replicates) ====\n", R_clean_init))
print(round(cov_summary_clean_init, 3))

# -------------------------------------------------------
# Paired t-test: OMIT:BART vs Gibbs:BART (init)
# H0: E[MSE_omit_bart - MSE_gibbs_bart_init] = 0
# Positive mean difference => OMIT:BART has higher MSE (Gibbs init wins).
# Two samples reported:
#   clean-init : excludes replicates where Gibbs:BART (init) is rogue
#   all        : full replicate set (for reference)
# -------------------------------------------------------
ttest_results <- list()

if ("omit_bart" %in% colnames(mse_mat) && "gibbs_bart_init" %in% colnames(mse_mat)) {

  run_paired_tt <- function(mat, label) {
    d  <- mat[, "omit_bart"] - mat[, "gibbs_bart_init"]
    tt <- t.test(d)
    cat(sprintf("\n==== Paired t-test: OMIT:BART - Gibbs:BART (init)  [%s, n=%d] ====\n",
                label, nrow(mat)))
    cat(sprintf("  Mean diff (OMIT:BART - Gibbs init): %+.4f\n", tt$estimate))
    cat(sprintf("  95%% CI   : [%+.4f, %+.4f]\n", tt$conf.int[1], tt$conf.int[2]))
    cat(sprintf("  t = %.3f   df = %.1f   p = %.4g\n",
                tt$statistic, tt$parameter, tt$p.value))
    list(n        = nrow(mat),
         mean_d   = tt$estimate,
         ci_lo    = tt$conf.int[1],
         ci_hi    = tt$conf.int[2],
         t_stat   = tt$statistic,
         df       = tt$parameter,
         p_value  = tt$p.value)
  }

  ttest_results$clean_init <- run_paired_tt(mse_mat_clean_init, "clean-init")
  ttest_results$all        <- run_paired_tt(mse_mat,            "all")

  # Also test against clean cold sample (common baseline for other comparisons)
  if (nrow(mse_mat_clean) > 0) {
    ttest_results$clean_cold <- run_paired_tt(mse_mat_clean, "clean-cold")
  }

  # Save to plain-text file
  tt_lines <- c(
    "Paired t-test: OMIT:BART MSE - Gibbs:BART (init) MSE",
    sprintf("Generated: %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
    sprintf("Positive mean difference => OMIT:BART has higher MSE (Gibbs init better)."),
    "",
    sprintf("Clean-init sample (n = %d, excl. Gibbs-init rogues):", R_clean_init),
    sprintf("  Mean diff : %+.4f", ttest_results$clean_init$mean_d),
    sprintf("  95%% CI    : [%+.4f, %+.4f]",
            ttest_results$clean_init$ci_lo, ttest_results$clean_init$ci_hi),
    sprintf("  t = %.3f   df = %.1f   p = %.4g",
            ttest_results$clean_init$t_stat,
            ttest_results$clean_init$df,
            ttest_results$clean_init$p_value),
    "",
    sprintf("All replicates (n = %d):", R),
    sprintf("  Mean diff : %+.4f", ttest_results$all$mean_d),
    sprintf("  95%% CI    : [%+.4f, %+.4f]",
            ttest_results$all$ci_lo, ttest_results$all$ci_hi),
    sprintf("  t = %.3f   df = %.1f   p = %.4g",
            ttest_results$all$t_stat,
            ttest_results$all$df,
            ttest_results$all$p_value)
  )

  if (!is.null(ttest_results$clean_cold)) {
    tt_lines <- c(tt_lines, "",
      sprintf("Clean-cold sample (n = %d, excl. cold-start rogues):", R_clean),
      sprintf("  Mean diff : %+.4f", ttest_results$clean_cold$mean_d),
      sprintf("  95%% CI    : [%+.4f, %+.4f]",
              ttest_results$clean_cold$ci_lo, ttest_results$clean_cold$ci_hi),
      sprintf("  t = %.3f   df = %.1f   p = %.4g",
              ttest_results$clean_cold$t_stat,
              ttest_results$clean_cold$df,
              ttest_results$clean_cold$p_value))
  }

  writeLines(tt_lines, file.path(outdir, "paired_ttest.txt"))
  cat("Paired t-test saved to:", file.path(outdir, "paired_ttest.txt"), "\n")
}

# -------------------------------------------------------
# Save CSVs
# -------------------------------------------------------
write.csv(round(mse_summary,            5), file.path(outdir, "mse_summary_all.csv"))
write.csv(round(cov_summary,            4), file.path(outdir, "coverage_summary_all.csv"))
write.csv(round(mse_summary_clean,      5), file.path(outdir, "mse_summary_clean.csv"))
write.csv(round(cov_summary_clean,      4), file.path(outdir, "coverage_summary_clean.csv"))
write.csv(round(mse_summary_clean_init, 5), file.path(outdir, "mse_summary_clean_init.csv"))
write.csv(round(cov_summary_clean_init, 4), file.path(outdir, "coverage_summary_clean_init.csv"))

# -------------------------------------------------------
# LaTeX table: two panels (all vs clean)
# -------------------------------------------------------
write_latex_table <- function(mse_all, cov_all, mse_cln, cov_cln, mse_cln_i, cov_cln_i,
                               r_all, r_cln, r_cln_i, file) {
  con <- file(file, open = "wt")
  writeLines(c(
    "\\begin{table}[ht]",
    "\\centering",
    "\\small",
    "\\caption{Monte Carlo summary of MSE and 95\\% CI coverage.",
    sprintf("  Left panel: all $R = %d$ replicates.", r_all),
    sprintf("  Centre panel: $R_{\\\\mathrm{clean}} = %d$ replicates after removing", r_cln),
    sprintf("  cold-start rogues (Gibbs:BART MSE $> %g \\\\times$ Oracle MSE).", ROGUE_MULT),
    sprintf("  Right panel: $R_{\\\\mathrm{init}} = %d$ replicates after removing", r_cln_i),
    "  init rogues (Gibbs:BART (init) MSE $> 10\\\\times$ Oracle MSE).",
    "  Entries: mean $\\pm$ 2 MC-SE. Analysis model: BART \\citep{hill2011}.}",
    "\\label{tab:mc_results}",
    "\\begin{tabular}{lcccccc}",
    "\\toprule",
    " & \\multicolumn{2}{c}{All replicates}",
    "  & \\multicolumn{2}{c}{Clean (cold)}",
    "  & \\multicolumn{2}{c}{Clean (init)} \\\\",
    "\\cmidrule(lr){2-3}\\cmidrule(lr){4-5}\\cmidrule(lr){6-7}",
    "Method & MSE & Cov. & MSE & Cov. & MSE & Cov. \\\\",
    "\\midrule"
  ), con)

  prev_group <- ""
  for (k in method_keys) {
    cur_group <- if (k %in% c("oracle", "cc"))   "bench" else
                 if (grepl("^omit", k))          "omit"  else
                 if (grepl("^gibbs", k))          "gibbs" else "mice"
    if (cur_group != prev_group && prev_group != "") writeLines("\\midrule", con)
    prev_group <- cur_group

    label <- method_labels[k]
    fmt_mse <- function(s, k) sprintf("%.3f $\\pm$ %.3f", s[k,"mean"], 2*s[k,"se"])
    fmt_cov <- function(s, k) sprintf("%.3f $\\pm$ %.3f", s[k,"mean"], 2*s[k,"se"])

    mse_a  <- if (k %in% rownames(mse_all))   fmt_mse(mse_all,   k) else "---"
    cov_a  <- if (k %in% rownames(cov_all))   fmt_cov(cov_all,   k) else "---"
    mse_c  <- if (k %in% rownames(mse_cln))   fmt_mse(mse_cln,   k) else "---"
    cov_c  <- if (k %in% rownames(cov_cln))   fmt_cov(cov_cln,   k) else "---"
    mse_ci <- if (k %in% rownames(mse_cln_i)) fmt_mse(mse_cln_i, k) else "---"
    cov_ci <- if (k %in% rownames(cov_cln_i)) fmt_cov(cov_cln_i, k) else "---"

    writeLines(sprintf("%s & %s & %s & %s & %s & %s & %s \\\\",
                       label, mse_a, cov_a, mse_c, cov_c, mse_ci, cov_ci), con)
  }

  # Null row
  fmt_n <- function(s) sprintf("%.3f $\\pm$ %.3f", s["null","mean"], 2*s["null","se"])
  writeLines(c("\\midrule",
               sprintf("Null & %s & --- & %s & --- & %s & --- \\\\",
                       fmt_n(mse_all), fmt_n(mse_cln), fmt_n(mse_cln_i))), con)

  writeLines(c("\\bottomrule", "\\end{tabular}", "\\end{table}"), con)
  close(con)
  cat("LaTeX table saved to:", file, "\n")
}

write_latex_table(mse_summary, cov_summary,
                  mse_summary_clean, cov_summary_clean,
                  mse_summary_clean_init, cov_summary_clean_init,
                  R, R_clean, R_clean_init,
                  file.path(outdir, "mc_results_table.tex"))

# -------------------------------------------------------
# Plots (PDF for cluster compatibility)
# -------------------------------------------------------
plot_device <- function(filename, w = 11, h = 6) {
  pdf(sub("\\.png$", ".pdf", filename), width = w, height = h)
}

plot_methods <- method_keys
plot_labels  <- unname(method_labels[plot_methods])
# Strip LaTeX from labels for base R plots
plot_labels_plain <- gsub("\\$|\\\\|\\{|\\}", "", plot_labels)

method_cols <- c(
  oracle               = "black",
  cc                   = "grey50",
  omit_lm              = "darkgreen",
  omit_correct         = "purple",
  omit_bart            = "firebrick",
  omit_posterior_bart  = "tomato",
  gibbs_oracle         = "steelblue",
  gibbs_bart           = "darkorchid",
  gibbs_bart_clip      = "deeppink",
  gibbs_bart_warm      = "dodgerblue",
  gibbs_bart_init      = "darkviolet",
  mice_rf_noY          = "darkorange",
  mice_rf_withY        = "darkorange4"
)
cols <- unname(method_cols[plot_methods])

# Helper: violin + mean/2SE overlay
violin_plot <- function(mat, summary_df, title, ylim = NULL, refline = NULL) {
  pm <- mat[, plot_methods, drop = FALSE]
  colnames(pm) <- plot_labels_plain
  if (is.null(ylim)) ylim <- range(pm, na.rm = TRUE)
  par(mar = c(9, 5, 3, 1))
  vioplot::vioplot(as.data.frame(pm),
                   col = adjustcolor(cols, 0.45), border = cols,
                   names = rep("", length(plot_methods)),
                   ylab = "", main = title, ylim = ylim, las = 1)
  if (!is.null(refline)) abline(h = refline, lty = 2, lwd = 1.5)
  for (j in seq_along(plot_methods)) {
    k <- plot_methods[j]
    if (!k %in% rownames(summary_df)) next
    mn <- summary_df[k, "mean"]; se <- summary_df[k, "se"]
    points(j, mn, pch = 19, cex = 1.1, col = cols[j])
    arrows(j, mn - 2*se, j, mn + 2*se, angle = 90, code = 3,
           length = 0.05, col = cols[j], lwd = 2)
  }
  axis(1, at = seq_along(plot_methods), labels = plot_labels_plain,
       las = 2, cex.axis = 0.8)
}

# --- MSE: all vs clean side by side ---
plot_device(file.path(outdir, "plot_mse_violin.png"), 14, 6)
par(mfrow = c(1, 2))
violin_plot(mse_mat,       mse_summary,       sprintf("MSE — all %d replicates", R))
violin_plot(mse_mat_clean, mse_summary_clean, sprintf("MSE — %d clean replicates", R_clean))
par(mfrow = c(1, 1))
dev.off()

# --- Coverage: all vs clean side by side ---
plot_device(file.path(outdir, "plot_coverage_violin.png"), 14, 6)
par(mfrow = c(1, 2))
violin_plot(cov_mat,       cov_summary,       sprintf("Coverage — all %d replicates", R),
            ylim = c(0, 1), refline = 0.95)
violin_plot(cov_mat_clean, cov_summary_clean, sprintf("Coverage — %d clean replicates", R_clean),
            ylim = c(0, 1), refline = 0.95)
par(mfrow = c(1, 1))
dev.off()

# --- Dot plot: clean MSE mean ± 2 MC-SE ---
plot_device(file.path(outdir, "plot_mse_dotplot.png"), 8, 5)
par(mar = c(9, 5, 3, 1))
means <- mse_summary_clean[plot_methods, "mean"]
ses   <- mse_summary_clean[plot_methods, "se"]
ylim  <- range(c(means - 2.5*ses, means + 2.5*ses), na.rm = TRUE)
plot(seq_along(plot_methods), means, pch = 19, cex = 1.3, col = cols,
     ylim = ylim, xaxt = "n", xlab = "", ylab = "MSE",
     main = sprintf("Mean MSE +/- 2 MC-SE  (%d clean replicates)", R_clean))
arrows(seq_along(plot_methods), means - 2*ses,
       seq_along(plot_methods), means + 2*ses,
       angle = 90, code = 3, length = 0.06, col = cols, lwd = 2)
axis(1, at = seq_along(plot_methods), labels = plot_labels_plain,
     las = 2, cex.axis = 0.8)
dev.off()

# --- Rogue MSE scatter: gibbs_bart vs oracle, coloured by rogue status ---
if ("gibbs_bart" %in% colnames(mse_mat) && n_rogue > 0) {
  plot_device(file.path(outdir, "plot_rogue_scatter.png"), 6, 6)
  par(mar = c(5, 5, 3, 1))
  pcols <- ifelse(rogue_flag, "firebrick", "steelblue")
  plot(mse_mat[, "oracle"], mse_mat[, "gibbs_bart"],
       col = adjustcolor(pcols, 0.7), pch = 19, cex = 0.7,
       xlab = "Oracle MSE", ylab = "Gibbs:BART MSE",
       main = "Rogue detection")
  abline(a = 0, b = ROGUE_MULT, lty = 2, col = "grey40")
  legend("topleft",
         legend = c(sprintf("Clean (%d)", R_clean),
                    sprintf("Rogue (%d)", n_rogue),
                    sprintf("y = %g x oracle", ROGUE_MULT)),
         col = c("steelblue", "firebrick", "grey40"),
         pch = c(19, 19, NA), lty = c(NA, NA, 2), bty = "n")
  dev.off()
}

# -------------------------------------------------------
# Runtime diagnostics
# -------------------------------------------------------
miss_rates   <- vapply(reps, `[[`, numeric(1), "miss_rate")
elapsed_secs <- vapply(reps, function(r) {
  v <- r$elapsed_sec; if (is.null(v)) NA_real_ else v }, numeric(1))

cat(sprintf("\nMissingness rate: mean=%.1f%%  sd=%.1f%%\n",
            100 * mean(miss_rates, na.rm = TRUE),
            100 * sd(miss_rates,   na.rm = TRUE)))
cat(sprintf("Replicate runtime: mean=%.1f min  max=%.1f min\n",
            mean(elapsed_secs, na.rm = TRUE) / 60,
            max(elapsed_secs,  na.rm = TRUE) / 60))

# -------------------------------------------------------
# Plain-text summary (for git / quick review)
# -------------------------------------------------------
write_summary_txt <- function(mse_all, cov_all, mse_cln, cov_cln, mse_cln_i, cov_cln_i,
                               r_all, r_cln, r_cln_i,
                               rogue_seeds, rogue_seeds_init, outfile) {
  con <- base::file(outfile, open = "wt")
  on.exit(close(con))

  hdr <- function(...) writeLines(sprintf(...), con)

  hdr("Monte Carlo Summary")
  hdr("Generated: %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S"))
  hdr("Replicates: %d total", r_all)
  hdr("Cold rogues (gibbs_bart > %gx oracle):      %d / %d (%.1f%%) — seeds: %s",
      ROGUE_MULT, length(rogue_seeds), r_all, 100 * length(rogue_seeds) / r_all,
      if (length(rogue_seeds)) paste(sort(rogue_seeds), collapse = ", ") else "none")
  hdr("Init rogues (gibbs_bart_init > %gx oracle): %d / %d (%.1f%%) — seeds: %s",
      ROGUE_MULT, length(rogue_seeds_init), r_all, 100 * length(rogue_seeds_init) / r_all,
      if (length(rogue_seeds_init)) paste(sort(rogue_seeds_init), collapse = ", ") else "none")
  hdr(strrep("-", 72))

  fmt_row <- function(label, mse_s, cov_s, k) {
    m_a <- if (k %in% rownames(mse_s)) sprintf("%.3f (+-%.3f)", mse_s[k,"mean"], 2*mse_s[k,"se"]) else "    ---   "
    c_a <- if (k %in% rownames(cov_s)) sprintf("%.3f (+-%.3f)", cov_s[k,"mean"], 2*cov_s[k,"se"]) else "    ---   "
    sprintf("  %-22s  MSE %s   Coverage %s", label, m_a, c_a)
  }

  for (panel in list(
    list(sprintf("ALL REPLICATES (%d)", r_all),              mse_all,   cov_all),
    list(sprintf("CLEAN — COLD ROGUES REMOVED (%d)", r_cln), mse_cln,   cov_cln),
    list(sprintf("CLEAN — INIT ROGUES REMOVED (%d)", r_cln_i), mse_cln_i, cov_cln_i)
  )) {
    hdr("\n%s", panel[[1]])
    hdr(strrep("-", 72))
    for (k in method_keys) {
      label <- method_labels[k]
      label <- gsub("\\$|\\\\|\\{|\\}", "", label)   # strip LaTeX
      writeLines(fmt_row(label, panel[[2]], panel[[3]], k), con)
    }
  }
}

write_summary_txt(mse_summary, cov_summary,
                  mse_summary_clean, cov_summary_clean,
                  mse_summary_clean_init, cov_summary_clean_init,
                  R, R_clean, R_clean_init,
                  seeds[rogue_flag],
                  if (n_rogue_init > 0) seeds[rogue_flag_init] else integer(0),
                  outfile = file.path(outdir, "summary.txt"))
cat("Summary text saved to:", file.path(outdir, "summary.txt"), "\n")

# -------------------------------------------------------
# Save aggregate object
# -------------------------------------------------------
saveRDS(
  list(mse_mat                = mse_mat,
       cov_mat                = cov_mat,
       mse_mat_clean          = mse_mat_clean,
       cov_mat_clean          = cov_mat_clean,
       mse_mat_clean_init     = mse_mat_clean_init,
       cov_mat_clean_init     = cov_mat_clean_init,
       mse_summary            = mse_summary,
       cov_summary            = cov_summary,
       mse_summary_clean      = mse_summary_clean,
       cov_summary_clean      = cov_summary_clean,
       mse_summary_clean_init = mse_summary_clean_init,
       cov_summary_clean_init = cov_summary_clean_init,
       rogue_flag             = rogue_flag,
       rogue_flag_init        = rogue_flag_init,
       rogue_seeds            = seeds[rogue_flag],
       rogue_seeds_init       = if (n_rogue_init > 0) seeds[rogue_flag_init] else integer(0),
       R                      = R,
       R_clean                = R_clean,
       R_clean_init           = R_clean_init,
       ROGUE_MULT             = ROGUE_MULT,
       method_keys            = method_keys,
       method_labels          = method_labels,
       ttest_results          = ttest_results),
  file.path(outdir, "mc_aggregate.rds")
)

cat(sprintf("\nDone. All outputs saved to: %s\n", outdir))
