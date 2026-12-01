# 05_aggregate_111.R
# -------------------------------------------------------
# Aggregates the single-cell Sec. 5 run: cell 111 (W, Y and the Elixhauser
# column all MAR-missing) at n = 4,000,
# the design reported in the paper.
#
#   Rscript 05_aggregate_111.R --indir results_s2/n4000/111 --outdir summary_111
#       [--gibbs-oracle-indir results_s2/n4000/111_gibbs_oracle]
#
# With --gibbs-oracle-indir, adds the long-chain Oracle (gibbs_oracle) from
# submit_111_gibbs_oracle.sh and checks that its Oracle and CC rows reproduce
# the main run (written to reproduce_gibbs_oracle.txt).
#
# Writes:
#   scalar_summary_111.csv   per method: MSE, coverage, CI width, ATE bias, each
#                            with 2 Monte Carlo SEs, plus the replicate count
#   chain_diagnostics.csv    per replicate: BOPiT post-burn-in flip rate and
#                            treated-count SD (the rogue-chain signals)
#   frac_complete.txt        mean fraction of complete rows
# -------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default = NULL) {
  idx <- which(args == flag)
  if (length(idx) == 0) return(default)
  args[idx + 1]
}
indir  <- get_arg("--indir",  "results_s2/n4000/111")
outdir <- get_arg("--outdir", "summary_111")
go_dir <- get_arg("--gibbs-oracle-indir", NULL)
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

files <- list.files(indir, pattern = "^semisyn2_111_seed_[0-9]+\\.rds$",
                    full.names = TRUE)
if (length(files) == 0) stop("No semisyn2_111_seed_*.rds files under ", indir)
reps <- lapply(files, readRDS)
cat(sprintf("Read %d replicates from %s\n", length(reps), indir))

if (!is.null(go_dir)) {
  gf <- list.files(go_dir, pattern = "^semisyn2_111_seed_[0-9]+\\.rds$", full.names = TRUE)
  go <- lapply(gf, readRDS); names(go) <- vapply(go, function(g) as.character(g$seed), "")
  dev <- 0; n_add <- 0
  for (i in seq_along(reps)) {
    g <- go[[as.character(reps[[i]]$seed)]]
    if (is.null(g)) next
    dev <- max(dev, abs(g$scalar[c("oracle", "cc"), "mse"] -
                        reps[[i]]$scalar[c("oracle", "cc"), "mse"]))
    reps[[i]]$scalar <- rbind(reps[[i]]$scalar, g$scalar["gibbs_oracle", , drop = FALSE])
    n_add <- n_add + 1
  }
  msg <- sprintf("gibbs_oracle added to %d of %d replicates; max |MSE diff| of oracle/cc vs main run: %.3g",
                 n_add, length(reps), dev)
  writeLines(msg, file.path(outdir, "reproduce_gibbs_oracle.txt")); cat(msg, "\n")
}

methods <- Reduce(union, lapply(reps, function(r) rownames(r$scalar)))
stats   <- c("mse", "coverage", "ci_width", "ate_bias")
rows <- lapply(methods, function(m) {
  mat <- do.call(rbind, lapply(reps, function(r)
    if (m %in% rownames(r$scalar)) r$scalar[m, stats] else NULL))
  se2 <- 2 * apply(mat, 2, sd) / sqrt(nrow(mat))
  data.frame(method = m, n_rep = nrow(mat),
             t(colMeans(mat)), t(setNames(se2, paste0(stats, "_2se"))),
             check.names = FALSE)
})
summ <- do.call(rbind, rows)
write.csv(summ, file.path(outdir, "scalar_summary_111.csv"), row.names = FALSE)
print(summ, digits = 4)

# BOPiT chain diagnostics, post-burn-in
diag <- do.call(rbind, lapply(reps, function(r) {
  tr <- r$results$gibbs_init$trace
  if (is.null(tr)) return(NULL)
  post <- tr[tr$sweep > r$config$n_gibbs_burnin, ]
  data.frame(seed = r$seed,
             mse = r$scalar["gibbs_init", "mse"],
             oracle_mse = r$scalar["oracle", "mse"],
             flip_mean = mean(post$flip),
             flip_last1000 = mean(tail(post$flip, 1000)),
             count_sd = sd(post$count))
}))
if (!is.null(diag)) {
  write.csv(diag, file.path(outdir, "chain_diagnostics.csv"), row.names = FALSE)
  cat(sprintf("Replicates with BOPiT MSE > 10x Oracle: %d of %d\n",
              sum(diag$mse > 10 * diag$oracle_mse), nrow(diag)))
}

fc <- mean(vapply(reps, function(r) r$diagnostics$frac_complete, numeric(1)))
writeLines(sprintf("mean fraction complete: %.4f", fc),
           file.path(outdir, "frac_complete.txt"))
cat(sprintf("Mean fraction of complete rows: %.3f\n", fc))
