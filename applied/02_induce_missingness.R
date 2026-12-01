# 02_induce_missingness.R
# -------------------------------------------------------
# Artificially induces ~30% MAR missingness in W so we
# can benchmark against the oracle (true W known).
#
# Mechanism: R_i | X_i, Y_i ~ Bernoulli(Φ(α_r + δ₁*age_std + δ₂*Y_std))
# R=1 means W is observed; R=0 means W is missing.
# α_r is solved numerically to hit the target miss rate.
#
# Input:  data/processed/cohort.rds
# Output: data/processed/analytic_data.rds
#   Same as cohort plus:
#     W_obs  -- W with NAs where missing (analysis input)
#     R      -- missingness indicator (1=observed)
# -------------------------------------------------------

suppressPackageStartupMessages(library(data.table))

PROC <- "data/processed"

cohort <- readRDS(file.path(PROC, "cohort.rds"))
cat(sprintf("Loaded cohort: %d stays\n", nrow(cohort)))

set.seed(42)

pct_missing <- 0.30
delta1      <- 0.50   # age effect on observability
delta2      <- 0.30   # log-LOS effect on observability

age_std <- scale(cohort$age)[, 1]
Y_std   <- scale(cohort$Y)[, 1]

# Solve for α_r so that E[1-R] ≈ pct_missing
target_fn <- function(alpha_r) {
  p_obs <- mean(pnorm(alpha_r + delta1 * age_std + delta2 * Y_std))
  (p_obs - (1 - pct_missing))^2
}
alpha_r <- optimise(target_fn, interval = c(-5, 5))$minimum

p_obs        <- pnorm(alpha_r + delta1 * age_std + delta2 * Y_std)
R            <- rbinom(nrow(cohort), 1L, p_obs)
cohort$R     <- R
cohort$W_obs <- ifelse(R == 1L, cohort$W, NA_integer_)

actual_miss <- mean(is.na(cohort$W_obs))
cat(sprintf("Target missingness: %.1f%%\n", 100 * pct_missing))
cat(sprintf("Actual missingness: %.1f%%  (%d missing / %d total)\n",
            100 * actual_miss, sum(is.na(cohort$W_obs)), nrow(cohort)))
cat(sprintf("alpha_r solved:     %.4f\n", alpha_r))

# Verify MAR: check miss rate by age quartile and Y quartile
cat("\nMiss rate by age quartile:\n")
cohort$age_q <- cut(cohort$age, quantile(cohort$age, 0:4/4), include.lowest = TRUE)
print(cohort[, .(miss_rate = mean(is.na(W_obs))), by = age_q][order(age_q)])

cat("\nMiss rate by Y quartile:\n")
cohort$Y_q <- cut(cohort$Y, quantile(cohort$Y, 0:4/4), include.lowest = TRUE)
print(cohort[, .(miss_rate = mean(is.na(W_obs))), by = Y_q][order(Y_q)])

# Remove helper quartile columns before saving
cohort[, c("age_q", "Y_q") := NULL]

saveRDS(cohort, file.path(PROC, "analytic_data.rds"))
cat(sprintf("\nSaved to %s\n", file.path(PROC, "analytic_data.rds")))
