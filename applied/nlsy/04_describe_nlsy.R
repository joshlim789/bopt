# 04_describe_nlsy.R
# -------------------------------------------------------------------
# Descriptive analysis of the NLSY analytic file: who is in the cohort,
# who has a missing treatment, and whether the outcome carries information
# about the missing treatment. This is the substantive core of the applied
# section -- the method comparison is reported from a single seed.
#
# Outputs (to --outdir):
#   nlsy_table1.csv / .tex    cohort description by treatment status
#   nlsy_mechanism.txt        what predicts a missing treatment
#   fig_nlsy_sharpening.pdf   propensity vs outcome-sharpened imputation
#
# Usage (from applied/nlsy/):
#   Rscript 04_describe_nlsy.R --outdir ../results
# -------------------------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(f, d) { i <- which(args == f); if (!length(i)) d else args[i+1] }
outdir <- get_arg("--outdir", "../results")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
suppressPackageStartupMessages(library(dbarts))
set.seed(1)

# Full merged sample: children with a missing outcome or missing covariates
# are retained, because the methods under comparison impute them.
d <- readRDS("../data/processed/nlsy_full.rds")
covs <- c("child_sex", "child_race", "birth_weight", "afqt",
          "mom_age_birth", "mom_college", "breastfed")
n <- nrow(d)
grp <- ifelse(is.na(d$W), "missing", ifelse(d$W == 1, "treated", "control"))

# ---- Table 1 ---------------------------------------------------------
# Three columns: treated, control, and treatment-missing. Reading across the
# last two tells you whether the children whose treatment is unknown resemble
# the treated or the untreated -- which is the whole question.
vars <- list(
  c("PIAT math score",          "piat_math",     "mean"),
  c("Mother's AFQT pctile",     "afqt",          "mean"),
  c("Mother's age at birth",    "mom_age_birth", "mean"),
  c("Birth weight (oz)",        "birth_weight",  "mean"),
  c("Male",                     "child_sex",     "pct1"),
  c("Black",                    "child_race",    "pct2"),
  c("Hispanic",                 "child_race",    "pct1"),
  c("Mother any college",       "mom_college",   "pct1"),
  c("Breastfed",                "breastfed",     "pct1"))

cell <- function(v, kind, idx) {
  x <- d[[v]][idx]
  if (kind == "mean") sprintf("%.1f (%.1f)", mean(x, na.rm = TRUE), sd(x, na.rm = TRUE))
  else if (kind == "pct1") sprintf("%.1f%%", 100 * mean(x == 1, na.rm = TRUE))
  else sprintf("%.1f%%", 100 * mean(x == 2, na.rm = TRUE))
}
tab <- do.call(rbind, lapply(vars, function(v)
  data.frame(variable = v[1],
             treated  = cell(v[2], v[3], grp == "treated"),
             control  = cell(v[2], v[3], grp == "control"),
             missing  = cell(v[2], v[3], grp == "missing"),
             stringsAsFactors = FALSE)))
tab <- rbind(data.frame(variable = "n",
                        treated = sum(grp=="treated"), control = sum(grp=="control"),
                        missing = sum(grp=="missing"), stringsAsFactors = FALSE), tab)
print(tab, row.names = FALSE)
write.csv(tab, file.path(outdir, "nlsy_table1.csv"), row.names = FALSE)

tex <- c("\\begin{table}[ht]", "\\centering", "\\small",
 "\\caption{NLSY79 Children and Young Adults analytic cohort. Treatment is an",
 " indicator that total net family income in the year of birth exceeded the",
 " empirical 75th percentile. Cells are mean (SD) or percentage. The third",
 " column is the children whose treatment is unobserved.}",
 "\\label{tab:nlsy_table1}", "\\begin{tabular}{lccc}", "\\toprule",
 "& Treated & Control & Treatment missing \\\\", "\\midrule")
for (i in seq_len(nrow(tab)))
  tex <- c(tex, sprintf("%s & %s & %s & %s \\\\", tab$variable[i],
                        tab$treated[i], tab$control[i], tab$missing[i]))
writeLines(c(tex, "\\bottomrule", "\\end{tabular}", "\\end{table}"),
           file.path(outdir, "nlsy_table1.tex"))

# ---- what predicts a missing treatment? ------------------------------
# MAR cannot be tested. What CAN be shown is whether missingness depends on
# observed quantities: if it depends on X, complete-case analysis is biased;
# if it additionally depends on Y given X, then the outcome carries
# information about the missing treatment and an outcome-assisted imputation
# has something to work with that a covariate-only imputation does not.
X <- data.frame(
  sex = as.numeric(d$child_sex == 1), race_hisp = as.numeric(d$child_race == 1),
  race_black = as.numeric(d$child_race == 2), bweight = scale(d$birth_weight)[,1],
  afqt = scale(d$afqt)[,1], mom_age = scale(d$mom_age_birth)[,1],
  mom_coll = as.numeric(d$mom_college), breastfed = as.numeric(d$breastfed))
R <- as.integer(is.na(d$W))
Ystd <- scale(d$piat_math)[,1]

# The mechanism regression necessarily conditions on observed covariates and
# an observed outcome; it is fitted on the complete-covariate, PIAT-observed
# subset and is descriptive of that subset only.
fitset <- stats::complete.cases(X) & !is.na(Ystd)
X <- X[fitset, , drop = FALSE]; R <- R[fitset]; Ystd <- Ystd[fitset]
m_x  <- glm(R ~ ., data = data.frame(R = R, X), family = binomial)
m_xy <- glm(R ~ ., data = data.frame(R = R, X, piat = Ystd), family = binomial)
lrt  <- anova(m_x, m_xy, test = "LRT")

sink(file.path(outdir, "nlsy_mechanism.txt"))
cat("WHAT PREDICTS A MISSING TREATMENT\n")
cat(sprintf("fitted on %d children with complete covariates and an observed outcome\n", length(R)))
cat(sprintf("of whom %d (%.1f%%) have a missing treatment\n\n", sum(R), 100*mean(R)))
cat("Logistic regression of the missingness indicator on covariates:\n\n")
print(round(summary(m_x)$coefficients, 4))
cat("\n\nAdding the standardised PIAT score:\n\n")
print(round(summary(m_xy)$coefficients, 4))
cat(sprintf("\n\nLikelihood-ratio test for the outcome term: chisq = %.2f, df = %d, p = %.3g\n",
            lrt$Deviance[2], lrt$Df[2], lrt$`Pr(>Chi)`[2]))
cat("\nInterpretation: a covariate-dependent mechanism makes complete-case\n")
cat("analysis biased. An additional dependence on the outcome means the\n")
cat("outcome is informative about who is missing, which is what an\n")
cat("outcome-assisted imputation exploits and a covariate-only one cannot.\n")
cat("Neither result establishes MAR, which is not testable from these data.\n")
sink()
cat(sprintf("\nmechanism: LRT for outcome term p = %.3g\n", lrt$`Pr(>Chi)`[2]))

# ---- how much does the outcome sharpen the imputation? ---------------
# e(x) is what a covariate-only imputation would use. q-hat is the
# outcome-assisted version. The gap between them is precisely the extra
# information the outcome supplies about each missing treatment.
# Sharpening likewise requires observed covariates and outcome to evaluate.
sub <- which(stats::complete.cases(d[, covs]) & !is.na(d$piat_math))
Xm <- as.matrix(data.frame(
  sex=as.numeric(d$child_sex[sub]==1), race_hisp=as.numeric(d$child_race[sub]==1),
  race_black=as.numeric(d$child_race[sub]==2), bweight=scale(d$birth_weight[sub])[,1],
  afqt=scale(d$afqt[sub])[,1], mom_age=scale(d$mom_age_birth[sub])[,1],
  mom_coll=as.numeric(d$mom_college[sub]), breastfed=as.numeric(d$breastfed[sub])))
Yv <- as.numeric(d$piat_math[sub]); Wv <- as.integer(d$W[sub])
obs <- !is.na(Wv); miss <- which(!obs)
ps <- glm(W ~ ., data = data.frame(W = Wv[obs], Xm[obs, , drop = FALSE]),
          family = binomial(link = "probit"))
e_hat <- predict(ps, newdata = as.data.frame(Xm), type = "response")
b1 <- dbarts::bart(x.train = Xm[obs & Wv == 1, ], y.train = Yv[obs & Wv == 1],
                   x.test = Xm, ndpost = 400, nskip = 200, ntree = 200, verbose = FALSE)
b0 <- dbarts::bart(x.train = Xm[obs & Wv == 0, ], y.train = Yv[obs & Wv == 0],
                   x.test = Xm, ndpost = 400, nskip = 200, ntree = 200, verbose = FALSE)
mu1 <- colMeans(b1$yhat.test); mu0 <- colMeans(b0$yhat.test)
sig <- mean(c(b1$sigma, b0$sigma))
q1 <- e_hat * dnorm(Yv, mu1, sig); q0 <- (1 - e_hat) * dnorm(Yv, mu0, sig)
q_hat <- q1 / (q1 + q0); q_hat[is.nan(q_hat)] <- e_hat[is.nan(q_hat)]

ink <- "#012169"; warm <- "#C84E00"; grey <- "#9BA3AD"
shift <- q_hat[miss] - e_hat[miss]
moved <- abs(shift) > 0.10

pdf(file.path(outdir, "fig_nlsy_sharpening.pdf"), width = 6.8, height = 3.6)
par(mfrow = c(1, 2), mar = c(3.9, 3.9, 2.2, 0.8), mgp = c(2.4, 0.5, 0),
    tcl = -0.22, family = "sans", las = 1, bty = "n")

# Left: where the outcome-assisted imputation departs from the covariate-only
# one. Most children sit on the diagonal; the highlighted minority are the
# ones whose observed outcome is informative about their unobserved treatment.
plot(e_hat[miss], q_hat[miss], pch = 16, cex = 0.32,
     col = ifelse(moved, adjustcolor(warm, alpha.f = 0.75),
                  adjustcolor(grey, alpha.f = 0.22)),
     xlab = "Propensity  e(x)", ylab = expression(paste("Sharpened  ", hat(q))),
     main = "", col.axis = "#8A9099", cex.axis = 0.9,
     xlim = c(0, 1), ylim = c(0, 1))
abline(0, 1, col = ink, lwd = 1.4, lty = 2)
title("Few children move, but they move a lot", cex.main = 0.95,
      font.main = 1, adj = 0)
legend("bottomright", bty = "n", cex = 0.72, pch = 16, pt.cex = 0.8,
       col = c(warm, grey), text.col = "#5A6069",
       legend = c(sprintf("shift > 0.10  (%.1f%%)", 100*mean(moved)),
                  "essentially unchanged"))

# Right: the distribution of the shift. Narrow and centred near zero -- which
# is why the average magnitude (0.013) badly understates the consequence.
h <- hist(shift, breaks = 40, plot = FALSE)
plot(h, col = adjustcolor(ink, alpha.f = 0.5), border = "white",
     xlab = expression(hat(q) - e(x)), ylab = "Children", main = "",
     col.axis = "#8A9099", cex.axis = 0.9)
abline(v = 0, col = warm, lwd = 1.5)
title(sprintf("Mean |shift| %.3f, yet ATE +0.26", mean(abs(shift))),
      cex.main = 0.92, font.main = 1, adj = 0)
dev.off()

shift <- q_hat[miss] - e_hat[miss]
cat(sprintf("sharpening: mean |shift| %.3f, %.1f%% of children move by >0.10\n",
            mean(abs(shift)), 100*mean(abs(shift) > 0.10)))
cat(sprintf("imputed treated rate: propensity %.1f%%, sharpened %.1f%%, observed %.1f%%\n",
            100*mean(e_hat[miss]), 100*mean(q_hat[miss]), 100*mean(Wv[obs])))
cat(sprintf("\nWrote table1, mechanism, sharpening figure to %s\n", outdir))
