# aggregate_diag.R
# -------------------------------------------------------
# Aggregates run_diag_replicate.R output.
#
#   Rscript aggregate_diag.R --indir ../results/diag --outdir ../summary/diag
#
# Writes:
#   diag_per_seed.csv   one row per seed x chain: MSE, coverage, the Oracle MSE
#                       and Oracle-defined rogue flag from the canonical run,
#                       and chain-only diagnostics (post-burn-in flip rate,
#                       flip rate over the last 1,000 sweeps, treated-count SD,
#                       share of post-burn-in sweeps with no flip at all,
#                       mean residual sigma, mean of the test-set average CATE)
#   diag_pairs.csv      one row per seed: Gelman-Rubin R-hat between the cold
#                       and sharpened chains for the average CATE and for sigma,
#                       and which chain has the smaller mean sigma
#   reproduce.txt       max |MSE difference| against summary/n1000/mc_aggregate.rds
#   traces_thin.rds     every 20th sweep of every trace, for plotting
# -------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default = NULL) {
  idx <- which(args == flag)
  if (length(idx) == 0) return(default)
  args[idx + 1]
}
indir   <- get_arg("--indir",  "../results/diag")
outdir  <- get_arg("--outdir", "../summary/diag")
canon   <- get_arg("--canon",  "../summary/n1000/mc_aggregate.rds")
burn    <- as.integer(get_arg("--burnin", "1000"))
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

files <- list.files(indir, pattern = "^diag_[0-9]+\\.rds$", full.names = TRUE)
if (length(files) == 0) stop("No diag_*.rds files under ", indir)
reps <- lapply(files, readRDS)
cat(sprintf("Read %d replicates\n", length(reps)))

agg <- readRDS(canon)
oracle_mse <- agg$mse_mat[, "oracle"]          # rows are seeds 1..R

chain_key <- c(cold = "gibbs_bart", init = "gibbs_bart_init")
rows <- list(); thin <- list()   # thin: every 20th sweep
for (r in reps) {
  for (ch in names(chain_key)) {
    tr   <- r$trace[[ch]]
    post <- tr[tr$sweep > burn, ]
    key  <- chain_key[[ch]]
    om   <- oracle_mse[r$seed]
    rows[[length(rows) + 1]] <- data.frame(
      seed = r$seed, chain = ch,
      mse = r$mse[[key]], coverage = r$coverage[[key]],
      mse_canonical = agg$mse_mat[r$seed, key],
      oracle_mse = om, rogue_oracle = r$mse[[key]] > 10 * om,
      flip_mean = mean(post$flip),
      flip_last1000 = mean(tail(post$flip, 1000)),
      count_sd = sd(post$count),
      frac_noflip = mean(post$flip == 0),
      sigma_mean = mean(post$sigma),
      mcate_mean = mean(post$mean_cate),
      n_miss = r$n_miss)
    keep <- tr$sweep %% 20 == 0
    thin[[length(thin) + 1]] <- data.frame(seed = r$seed, chain = ch, tr[keep, ])
  }
}
d <- do.call(rbind, rows)

# Gelman-Rubin potential scale reduction for two chains of equal length
rhat2 <- function(a, b) {
  n <- length(a); m <- c(mean(a), mean(b))
  W <- (var(a) + var(b)) / 2; B <- n * var(m)
  sqrt(((n - 1) / n * W + B / n) / W)
}
pairs <- do.call(rbind, lapply(reps, function(r) {
  pc <- r$trace$cold[r$trace$cold$sweep > burn, ]
  pi <- r$trace$init[r$trace$init$sweep > burn, ]
  data.frame(seed = r$seed,
             rhat_cate  = rhat2(pc$mean_cate, pi$mean_cate),
             rhat_sigma = rhat2(pc$sigma, pi$sigma),
             lower_sigma_chain = if (mean(pc$sigma) < mean(pi$sigma)) "cold" else "init")
}))
write.csv(pairs, file.path(outdir, "diag_pairs.csv"), row.names = FALSE)
d <- d[order(d$chain, d$seed), ]
write.csv(d, file.path(outdir, "diag_per_seed.csv"), row.names = FALSE)

dev <- max(abs(d$mse - d$mse_canonical), na.rm = TRUE)
msg <- sprintf("max |MSE - canonical MSE| over %d seed-chains: %.3g", nrow(d), dev)
writeLines(msg, file.path(outdir, "reproduce.txt")); cat(msg, "\n")

for (ch in names(chain_key)) {
  s <- d[d$chain == ch, ]
  cat(sprintf("\n[%s] Oracle-defined rogues: %d of %d\n", ch,
              sum(s$rogue_oracle), nrow(s)))
  print(aggregate(cbind(flip_mean, flip_last1000, count_sd, frac_noflip,
                        sigma_mean, mcate_mean) ~
                    rogue_oracle, data = s, FUN = median))
}

# Does two-chain disagreement pick out the Oracle-defined rogue replicates?
rog <- tapply(d$rogue_oracle, d$seed, any)
pairs$any_rogue <- rog[as.character(pairs$seed)]
cat("\nR-hat (average CATE) by whether either chain is an Oracle-defined rogue:\n")
print(aggregate(rhat_cate ~ any_rogue, data = pairs, FUN = quantile,
                probs = c(0.5, 0.9, 0.99)))
for (thr in c(1.05, 1.1, 1.2))
  cat(sprintf("R-hat > %.2f flags %d seeds, of which %d contain a rogue chain (of %d)\n",
              thr, sum(pairs$rhat_cate > thr),
              sum(pairs$rhat_cate > thr & pairs$any_rogue), sum(pairs$any_rogue)))

# Thinned traces last: on 1,000 seeds this step ran out of memory once
# (3 Nov 2026), which also cut off everything printed after it
tryCatch(saveRDS(do.call(rbind, thin), file.path(outdir, "traces_thin.rds")),
         error = function(e) cat("traces_thin.rds not written:", conditionMessage(e), "\n"))
