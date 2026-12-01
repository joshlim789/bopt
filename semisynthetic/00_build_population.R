# 00_build_population.R
# -------------------------------------------------------
# One-time setup for the semi-synthetic study (see DESIGN.md).
#
#   1. Loads the MIMIC-IV analytic dataset (real covariates only;
#      real W and Y are NOT used anywhere in this study).
#   2. Standardizes continuous covariates over the full population.
#   3. Fixes the test set (1,000 rows, seed 999) and the training pool.
#   4. Calibrates alpha_t so the synthetic propensity gives ~40% treated.
#   5. Prints + plots the tau(x) distribution over the REAL age values
#      for beta_tau in {2, 3, 4} — inspect before locking the anchor
#      (MIMIC age is left-skewed; the high-tau tail is young patients).
#
# Run from semisynthetic/:
#   Rscript 00_build_population.R
#
# Output: data/population.rds, data/tau_calibration.pdf
# -------------------------------------------------------

DATA_IN  <- "../applied/data/processed/analytic_data.rds"
OUT_DIR  <- "data"
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

TEST_SEED <- 999L
N_TEST    <- 1000L
P_TREAT   <- 0.40
GAMMA_AGE <- 0.35    # propensity slope on age_std (mirrors 0.35*X2 in the original sim)

dat <- as.data.frame(readRDS(DATA_IN))
n   <- nrow(dat)
cat(sprintf("Loaded analytic data: n = %d\n", n))

# Real treatment column is the vasopressor indicator named W; rename so
# it is unambiguous that it enters this study as a covariate only.
dat$vasopressor <- dat$W

x_cols <- c("age", "female", "emergency", "ins_medicare", "ins_medicaid",
            "mech_vent", "vasopressor", "elixhauser", "has_cancer",
            "has_renal", "n_icd")
stopifnot(all(x_cols %in% names(dat)))

X <- as.matrix(dat[, x_cols])

# Standardize continuous columns over the full population (binaries untouched)
cont_cols <- c("age", "elixhauser", "n_icd")
std_center <- colMeans(X[, cont_cols])
std_scale  <- apply(X[, cont_cols], 2, sd)
for (cc in cont_cols) X[, cc] <- (X[, cc] - std_center[cc]) / std_scale[cc]

age_std  <- X[, "age"]
elix_std <- X[, "elixhauser"]

# ---- Fixed test set and training pool ----
set.seed(TEST_SEED)
test_idx       <- sort(sample(n, N_TEST))
train_pool_idx <- setdiff(seq_len(n), test_idx)
cat(sprintf("Test set: %d rows (seed %d); training pool: %d rows\n",
            N_TEST, TEST_SEED, length(train_pool_idx)))

# ---- Calibrate alpha_t for ~40% treated over the population ----
alpha_t <- optimise(function(a) (mean(pnorm(a + GAMMA_AGE * age_std)) - P_TREAT)^2,
                    interval = c(-3, 3))$minimum
cat(sprintf("alpha_t = %.4f  ->  E[P(W=1)] = %.3f\n",
            alpha_t, mean(pnorm(alpha_t + GAMMA_AGE * age_std))))

# ---- Tau calibration report: beta_tau in {2, 3, 4} ----
cat("\n==== tau(x) = 1 + (beta_tau - 1) * age_std^2 over real ages ====\n")
cat(sprintf("age_std range: [%.2f, %.2f]  (skewed: young tail is high-tau)\n",
            min(age_std), max(age_std)))
qs <- c(0.05, 0.25, 0.50, 0.75, 0.95, 0.99, 1.00)
tau_rows <- list()
pdf(file.path(OUT_DIR, "tau_calibration.pdf"), width = 10, height = 4)
par(mfrow = c(1, 3), mar = c(4.5, 4.5, 3, 1))
for (bt in c(2L, 3L, 4L)) {
  tau <- 1 + (bt - 1) * age_std^2
  tau_rows[[length(tau_rows) + 1]] <-
    data.frame(beta_tau = bt, ATE = mean(tau),
               t(setNames(quantile(tau, qs), paste0("q", qs * 100))),
               row.names = NULL)
  hist(tau, breaks = 60, main = sprintf("beta_tau = %d  (ATE = %.2f)", bt, mean(tau)),
       xlab = "tau(x)", col = "grey80", border = "white")
}
dev.off()
tau_report <- do.call(rbind, tau_rows)
print(round(tau_report, 2), row.names = FALSE)
cat(sprintf("\nHistograms: %s\n", file.path(OUT_DIR, "tau_calibration.pdf")))
cat("Anchor case in DESIGN.md is beta_tau = 4, sigma = 1; inspect the tail\n")
cat("above and drop --beta-tau to 3 or 2 in 01_run_replicate.R if needed.\n")

saveRDS(list(X              = X,
             x_cols         = x_cols,
             cont_cols      = cont_cols,
             std_center     = std_center,
             std_scale      = std_scale,
             test_idx       = test_idx,
             train_pool_idx = train_pool_idx,
             alpha_t        = alpha_t,
             gamma_age      = GAMMA_AGE,
             test_seed      = TEST_SEED,
             created        = Sys.time()),
        file.path(OUT_DIR, "population.rds"))
cat(sprintf("Saved %s\n", file.path(OUT_DIR, "population.rds")))
