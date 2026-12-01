# make_icin_testdata.R
# Synthetic NLSY-shaped data with a KNOWN ICIN missingness mechanism, for the
# recovery test of the --icin sampler (notes/icin_nlsy_spec.tex, test 2).
# Usage (from applied/nlsy/): Rscript tests/make_icin_testdata.R <out.rds> [n] [sd_y]
args <- commandArgs(trailingOnly = TRUE)
out <- args[1]; n <- if (length(args) > 1) as.integer(args[2]) else 4000L
sd_y <- if (length(args) > 2) as.numeric(args[3]) else 10
set.seed(20261110)
sex  <- rbinom(n, 1, 0.5) + 1                     # 1 male, 2 female (as in NLSY)
race <- sample(1:3, n, TRUE, c(0.2, 0.3, 0.5))
bw   <- rnorm(n, 118, 20)
afqt <- runif(n, 1, 99)
mage <- rnorm(n, 24, 4)
coll <- rbinom(n, 1, 0.1)
bf   <- rbinom(n, 1, 0.5)
s <- function(v) (v - mean(v)) / sd(v)
W  <- rbinom(n, 1, pnorm(-0.7 + 0.6 * s(afqt) + 0.3 * s(mage)))
tau <- 3 + 1.5 * s(afqt)
Y  <- 100 + 4 * s(afqt) + 1.5 * s(bw) + tau * W + rnorm(n, 0, sd_y)
ys <- s(Y)
# ICIN: each indicator excludes its own variable. TRUE coefficients below.
pr <- function(eta) rbinom(n, 1, pnorm(eta))
r_w  <- pr(0.70 - 0.30 * s(mage) + 0.40 * ys)                 # psi_wy = 0.40
r_y  <- pr(0.80 + 0.20 * s(afqt) + 0.80 * W)                   # psi_yw = 0.80
r_bw <- pr(1.30 - 0.40 * s(mage) + 0.30 * W)                   # bweight: psi_w = 0.30
r_af <- pr(1.60 + 0.30 * ys)                                   # afqt:    psi_y = 0.30
r_bf <- pr(1.60)                                               # breastfed: none
d <- data.frame(momid = seq_len(n), piat_math = ifelse(r_y == 1, Y, NA),
                piat_year = 2000, W = ifelse(r_w == 1, W, NA), income = NA,
                income_miss = 1 - r_w, child_sex = sex, child_race = race,
                birth_weight = ifelse(r_bw == 1, bw, NA),
                afqt = ifelse(r_af == 1, afqt, NA), mom_age_birth = mage,
                mom_college = coll, breastfed = ifelse(r_bf == 1, bf, NA),
                daycare = NA, premature = NA)
attr(d, "truth") <- list(ate = mean(tau),
  psi = list(w_y = 0.40, y_w = 0.80, bweight_w = 0.30, afqt_y = 0.30))
saveRDS(d, out)
cat(sprintf("n = %d | W miss %.1f%% | Y miss %.1f%% | true ATE %.3f\n",
            n, 100 * mean(is.na(d$W)), 100 * mean(is.na(d$piat_math)), mean(tau)))
