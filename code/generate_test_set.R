# generate_test_set.R
# -------------------------------------------------------
# Run this ONCE before submitting the SLURM array.
# Generates a fixed canonical test set that is shared
# across all replicates, so MSE and coverage are always
# evaluated against the same true CATEs.
#
# Usage (from code/):
#   Rscript generate_test_set.R            # refuses to overwrite
#   Rscript generate_test_set.R --force
#
# Output:
#   ../data/test_set.rds  -- list(X_test, tau_test, X2_test, seed, n_test, created)
#   No test_idx: every replicate trains on all n units of its own draw.
#   (The April 2026 cluster file carried test_idx = 501:1000 from an older
#   split-sample design, which silently halved training to n = 500.)
# -------------------------------------------------------

source("helpers.R")
source("model_spec.R")

TEST_SEED <- 999L   # fixed forever -- do not change after first run
N_TEST    <- 2000L  # larger test set for stable Monte Carlo estimates

set.seed(TEST_SEED)

# Draw a dedicated test-only sample directly from the DGP.
# We temporarily override n in dgp_spec so generate_data()
# produces exactly N_TEST units.
dgp_test      <- dgp_spec
dgp_test$n    <- N_TEST
data_test     <- generate_data(dgp_test, seed = TEST_SEED)

X_test   <- data_test$X
tau_test <- data_test$tau
X2_test  <- X_test[, "X2"]

test_set <- list(
  X_test   = X_test,
  tau_test = tau_test,
  X2_test  = X2_test,
  seed     = TEST_SEED,
  n_test   = N_TEST,
  created  = Sys.time()
)

out_path <- "../data/test_set.rds"
if (file.exists(out_path) && !("--force" %in% commandArgs(trailingOnly = TRUE)))
  stop(out_path, " exists; back it up and rerun with --force")
dir.create(dirname(out_path), showWarnings = FALSE)
saveRDS(test_set, out_path)
cat(sprintf("Test set saved to %s: %d units, seed=%d\n",
            out_path, nrow(X_test), TEST_SEED))
cat(sprintf("True CATE range: [%.3f, %.3f]\n",
            min(tau_test), max(tau_test)))
