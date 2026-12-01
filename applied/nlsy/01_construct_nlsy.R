# 01_construct_nlsy.R
# -------------------------------------------------------------------
# Builds the analytic file for the NLSY applied section from two raw
# NLS Investigator extracts (see TAGSET.md for what to request).
#
#   Extract A  child / young adult   -> child.dat  + child.R
#   Extract B  NLSY79 mother         -> mom.dat    + mom.R
#
# NLS Investigator ships an R script alongside each .dat that reads the
# file and assigns question names. We source those rather than parsing
# the fixed-width layout ourselves, so column order is never assumed.
#
# Usage (from applied/nlsy/):
#   Rscript 01_construct_nlsy.R --rawdir raw --outdir ../data/processed
#
# Deliberately does NOT drop incomplete cases. Measuring what the
# complete-case restriction discards is the point of the exercise.
# -------------------------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(f, d) { i <- which(args == f); if (!length(i)) d else args[i + 1] }
rawdir <- get_arg("--rawdir", "raw")
`%+%` <- function(a, b) paste0(a, b)
outdir <- get_arg("--outdir", "../data/processed")
piat_rule <- get_arg("--piat-rule", "first")   # "first" | "age10"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# ---- NLSY missing codes --------------------------------------------
# The NLSY79 Child/Young Adult file does NOT use the same code set as the
# NLSY79 main cohort. Verified directly against the delivered extract
# (n = 11,551 children, 481 variables):
#
#   -1  refusal          50          reason-bearing item nonresponse
#   -2  don't know      128          reason-bearing item nonresponse
#   -3  invalid skip  13,216         should have been answered
#   -4  valid skip         0         main-cohort code; absent here
#   -5  noninterview       0         main-cohort code; absent here
#   -7  "MISSING"  5,004,581         the codebook's own catch-all
#
# -7 dominates because the file is biennial and sparse: a child assessed in
# two rounds carries -7 everywhere else. The codebook totals confirm it --
# per-variable, TOTAL + MISSING(-7) = 11,551 exactly. So -7 means "not
# assessed / not applicable", NOT item nonresponse, and folding it into the
# missing set would report ~90% missingness and make the audit meaningless.
#
# The genuine missing *treatment* comes from the mother's income (TNFI) in
# Extract B, not from this file.
NONRESPONSE    <- c(-1L, -2L, -3L)
NOT_APPLICABLE <- -7L
LEGACY_CODES   <- c(-4L, -5L)          # kept so a main-cohort pull still works
ALL_CODES      <- c(NONRESPONSE, NOT_APPLICABLE, LEGACY_CODES)

na_codes <- function(x) { x[x %in% ALL_CODES] <- NA; x }

#' Record why each value is absent, before the codes are destroyed.
miss_reason <- function(x) {
  # `x == code` yields NA for NA input and poisons the ifelse chain, so test
  # NA first and use %in% throughout. NA here is its own reason: for income
  # it means no TNFI survey year fell within tolerance of the birth year,
  # which is a coverage gap in the panel rather than a nonresponse.
  out <- ifelse(is.na(x),                  "no_source_year",
         ifelse(x %in% NONRESPONSE,        "nonresponse",
         ifelse(x %in% NOT_APPLICABLE,     "not_applicable",
         ifelse(x %in% LEGACY_CODES,       "skip_or_noninterview",
                                           "observed"))))
  factor(out, levels = c("observed", "nonresponse", "not_applicable",
                         "skip_or_noninterview", "no_source_year"))
}

# ---- missingness registry -------------------------------------------
# Every source variable is logged with its reason breakdown as it is read,
# so the per-variable table is built from the same values the construction
# actually used rather than recomputed afterwards and drifting out of sync.
MISS_LOG <- new.env(); MISS_LOG$rows <- list()
record_miss <- function(label, raw, extract, src = "") {
  r <- miss_reason(raw)
  MISS_LOG$rows[[length(MISS_LOG$rows) + 1L]] <- data.frame(
    variable = label, extract = extract, source = src, n = length(raw),
    observed        = sum(r == "observed"),
    pct_missing     = 100 * mean(r != "observed"),
    pct_nonresponse = 100 * mean(r == "nonresponse"),
    pct_not_appl    = 100 * mean(r == "not_applicable"),
    pct_skip_nonint = 100 * mean(r == "skip_or_noninterview"),
    pct_no_year     = 100 * mean(r == "no_source_year"),
    stringsAsFactors = FALSE)
  invisible(NULL)
}

# ---- read the two extracts ------------------------------------------
# Read the .csv, not the .dat + generated R script. Three reasons, all
# learned the hard way from the delivered extracts:
#
#   1. The generated R script contains `new_data[new_data == -1] = NA`
#      (and -2, -3, and -7 or -4/-5 depending on cohort), which destroys
#      the reason each value is absent -- the entire basis of the audit.
#      The .csv is raw and preserves every code.
#   2. The script hard-codes read.table('default.dat'), so it breaks the
#      moment you rename files to keep two extracts apart.
#   3. The R script is an optional download checkbox. The .csv is not.
#
# Question names come from the codebook instead, which pairs each
# reference number with its qname and survey year:
#
#   C00001.00    [CPUBID]        Survey Year: XRND   ->  CPUBID_XRND
#   R02179.00    [TNFI_TRUNC]    Survey Year: 1979   ->  TNFI_TRUNC_1979
#
# That reproduces exactly the naming the R script's qnames() applies.
qname_map <- function(cdb) {
  ln <- readLines(cdb, warn = FALSE)
  hit <- grep("^[A-Z][0-9]{5}\\.[0-9]{2} +\\[", ln, value = TRUE)
  ref <- sub("^([A-Z][0-9]{5})\\.([0-9]{2}).*$", "\\1\\2", hit)
  qn  <- sub("^.*\\[([^]]+)\\].*$", "\\1", hit)
  yr  <- ifelse(grepl("Survey Year:", hit),
                sub("^.*Survey Year: *([^ ]+) *$", "\\1", hit), "")
  setNames(ifelse(nzchar(yr), paste0(qn, "_", yr), qn), ref)
}

read_extract <- function(stub) {
  csv <- file.path(rawdir, paste0(stub, ".csv"))
  cdb <- file.path(rawdir, paste0(stub, ".cdb"))
  for (f in c(csv, cdb))
    if (!file.exists(f))
      stop("Missing ", f, ". Both the .csv and .cdb come in every ",
           "Investigator download -- see TAGSET.md.")

  d <- utils::read.csv(csv, check.names = FALSE)
  map <- qname_map(cdb)
  hit <- names(d) %in% names(map)
  names(d)[hit] <- map[names(d)[hit]]
  if (sum(hit) < 0.9 * ncol(d))
    warning(stub, ": only ", sum(hit), " of ", ncol(d),
            " columns resolved to question names.")

  kept <- sum(vapply(d, function(col) sum(col %in% ALL_CODES, na.rm = TRUE),
                     numeric(1)))
  cat(sprintf("  %-5s %5d rows x %3d cols | %-4d qnames resolved | %s missing codes\n",
              stub, nrow(d), ncol(d), sum(hit), format(kept, big.mark = ",")))
  d
}

child <- read_extract("child")
mom   <- read_extract("mom")
cat(sprintf("child extract: %d rows x %d cols\nmom   extract: %d rows x %d cols\n",
            nrow(child), ncol(child), nrow(mom), ncol(mom)))

# ---- resolve variables by question name ---------------------------
# Matched on qname rather than R-number so the script survives a
# re-pull with a different variable ordering.
pick <- function(d, pattern, what, required = TRUE) {
  hit <- grep(pattern, names(d), value = TRUE, ignore.case = TRUE)
  if (!length(hit)) {
    if (required) stop("No column matching '", pattern, "' for ", what,
                       ". Available: ", paste(head(names(d), 40), collapse = ", "))
    return(character(0))
  }
  hit
}

# Question names in the delivered extract are opaque NLSY codes, not
# English. Resolved against child.cdb and recorded here so the mapping is
# auditable rather than inferred by keyword:
#
#   CPUBID   child ID              MPUBID   mother ID (= R0000100 in Ex. B)
#   CSEX     sex of child          CRACE    race of child
#   CMOB     child month of birth  CYRB     child year of birth
#   PST0009  weight at birth, oz   PST0121  child breastfed? (1 yes / 0 no)
#   PST0005  born early or late?   PST0006  # weeks early/late
#   CS880973 ever enrolled in day care (1988)
child$momid <- child[[pick(child, "^MPUBID",  "mother ID")[1]]]
mom$momid   <- mom[[pick(mom,    "^CASEID",   "respondent ID")[1]]]

# ---- PIAT math: choose one assessment per child -------------------
piat_cols <- pick(child, "^MATHZ[0-9]{4}_[0-9]{4}$", "PIAT math standard score")
piat_year <- as.integer(sub("^MATHZ([0-9]{4})_.*$", "\\1", piat_cols))
cat(sprintf("PIAT math standard scores found for %d years: %s\n",
            length(piat_cols), paste(range(piat_year), collapse = "-")))

piat_mat <- as.matrix(child[, piat_cols, drop = FALSE])
piat_obs <- !is.na(na_codes(piat_mat))

if (piat_rule == "first") {
  idx <- apply(piat_obs, 1, function(r) if (any(r)) which(r)[1] else NA_integer_)
} else {
  stop("piat-rule 'age10' needs child DOB wired in; use --piat-rule first for now.")
}
child$piat_math <- ifelse(is.na(idx), NA_real_,
                          piat_mat[cbind(seq_len(nrow(piat_mat)), idx)])
child$piat_math <- na_codes(child$piat_math)
child$piat_year <- ifelse(is.na(idx), NA_integer_, piat_year[idx])
record_miss("PIAT math (best of 15 yrs)",
            ifelse(is.na(child$piat_math), NOT_APPLICABLE, 0),
            "A (child)", "MATHZ*, first valid")
cat(sprintf("PIAT math observed for %d of %d children (%.1f%%)\n",
            sum(!is.na(child$piat_math)), nrow(child),
            100 * mean(!is.na(child$piat_math))))

# ---- merge --------------------------------------------------------
dat <- merge(child, mom, by = "momid", all.x = TRUE, suffixes = c("_c", "_m"))
cat(sprintf("merged: %d rows (%d children had no mother match)\n",
            nrow(dat), sum(is.na(dat$momid))))

# ---- preflight: check every required construct at once ---------------
# Investigator tagsets are easy to rebuild from scratch and thereby lose
# variables you already had. Failing one construct at a time costs a
# round trip each; this reports the whole checklist in one message.
MANIFEST <- list(
  c("child ID",            "^CPUBID",                    "A (child)"),
  c("mother ID",           "^MPUBID",                    "A (child)"),
  c("PIAT math",           "^MATHZ[0-9]{4}_[0-9]{4}$",   "A (child)"),
  c("child sex",           "^CSEX",                      "A (child)"),
  c("child race",          "^CRACE",                     "A (child)"),
  c("child birth year",    "^CYRB",                      "A (child)"),
  c("birth weight",        "^PST0009",                   "A (child)"),
  c("born early/late",     "^PST0005",                   "A (child)"),
  c("weeks early/late",    "^PST0006",                   "A (child)"),
  c("breastfed",           "^PST0121",                   "A (child)"),
  c("day care",            "^CS880973",                  "A (child)"),
  c("respondent ID",       "^CASEID",                    "B (mother)"),
  c("mother DOB year",     "^Q1-3_A~Y",                  "B (mother)"),
  c("mother education",    "^HGCREV",                    "B (mother)"),
  c("mother AFQT",         "^AFQT",                      "B (mother)"),
  c("family income",       "^TNFI",                      "B (mother)")
)
absent <- Filter(function(m) !length(grep(m[2], names(dat))), MANIFEST)
if (length(absent)) {
  msg <- vapply(absent, function(m) sprintf("    %-18s %-28s [Extract %s]",
                                            m[1], m[2], m[3]), character(1))
  stop("\n  Missing ", length(absent), " required construct(s):\n",
       paste(msg, collapse = "\n"),
       "\n\n  Load the SAVED tagset in Investigator and add to it -- ",
       "building a\n  new tagset drops what you already had. See TAGSET.md.\n")
}
cat(sprintf("preflight: all %d required constructs present\n", length(MANIFEST)))

# ---- treatment: family income at the year of birth ----------------
# TNFI in survey year t refers to calendar year t-1, so the survey year
# to read is (birth year + 1), resolved per child.
# Must be TNFI_TRUNC specifically. A loose "^TNFI" also catches
# TNFI_HHI_TRUNC, TNFI_LVL, TNFI_DG and TNFI_CENSUS_TRUNC, which gives
# several columns per year; nearest-year matching then lands on whichever
# sorts first and silently reads the wrong variable. TNFI_TRUNC is the
# "TOTAL NET FAMILY INCOME IN PAST CALENDAR YEAR *KEY* (TRUNCATED)" series.
tnfi_cols <- pick(dat, "^TNFI_TRUNC_[0-9]{4}$", "total net family income")
tnfi_year <- as.integer(sub(".*_([0-9]{4})$", "\\1", tnfi_cols))
stopifnot(!anyDuplicated(tnfi_year))
byear_col <- pick(dat, "^CYRB", "child year of birth")[1]
dat$birth_year <- na_codes(dat[[byear_col]])
dat$birth_year <- ifelse(dat$birth_year < 100 & !is.na(dat$birth_year),
                         1900L + dat$birth_year, dat$birth_year)

# TNFI is annual only through 1994 and biennial after, so an exact match on
# (birth year + 1) silently drops every child born in an off year -- 85.2%
# coverage against 95.3% for nearest-year. Match to the nearest available
# survey year within `tol`, and record the gap so it can be reported.
tol <- as.integer(get_arg("--income-tol", "1"))
target <- dat$birth_year + 1L
near <- vapply(target, function(y) {
  if (is.na(y)) return(NA_integer_)
  k <- which.min(abs(tnfi_year - y))
  if (abs(tnfi_year[k] - y) > tol) NA_integer_ else tnfi_year[k]
}, integer(1))
dat$income_year <- near
dat$income_gap  <- near - target

raw_income <- rep(NA_real_, nrow(dat))
ok <- !is.na(near)
if (any(ok)) {
  tnfi_mat <- as.matrix(dat[, tnfi_cols, drop = FALSE])
  raw_income[ok] <- tnfi_mat[cbind(which(ok), match(near[ok], tnfi_year))]
}
cat(sprintf("income matched within %d yr for %.1f%% of children (exact: %.1f%%)\n",
            tol, 100 * mean(ok), 100 * mean(dat$income_gap == 0, na.rm = TRUE)))
record_miss("family income at birth", raw_income, "B (mother)",
            "TNFI_TRUNC, nearest yr")
dat$income_miss <- miss_reason(raw_income)
dat$income      <- na_codes(raw_income)

q75 <- quantile(dat$income, 0.75, na.rm = TRUE)
dat$W <- ifelse(is.na(dat$income), NA_integer_, as.integer(dat$income > q75))
cat(sprintf("\nincome 75th pctile: %.0f | treated %.1f%% of observed | W missing %.1f%%\n",
            q75, 100 * mean(dat$W, na.rm = TRUE), 100 * mean(is.na(dat$W))))

# ---- covariates ---------------------------------------------------
# The NLSY79 respondent IS the mother, so anything the codebook calls
# "R'S MOTHER" is the child's grandmother and must not be used here.
# Resolve the respondent's OWN birth year, excluding those variables.
# Must be the YEAR variable specifically. NLSY splits the respondent's date
# of birth into Q1-3_A~M (month, 1-12) and Q1-3_A~Y (year, two-digit), and a
# loose pattern returns the month first -- which then passes the two-digit
# century fix-up as "1901" and makes every mother ~90 years old at birth.
mom_dob_cands <- setdiff(pick(dat, "^Q1-3_A~Y|DOB.*Y|BIRTH.*YEAR",
                              "mother birth year", required = FALSE),
                         grep("MOM|MOTHER|FATHER|FAM", names(dat), value = TRUE))
if (!length(mom_dob_cands))
  stop("No respondent birth-year variable in the mother extract. The 'DATE OF ",
       "BIRTH' search returns R'S MOTHER (the grandmother). Re-pull Extract B ",
       "tagging reference numbers R00005.00 and R00006.00 directly.")
record_miss("mother birth year", dat[[mom_dob_cands[1]]], "B (mother)",
            mom_dob_cands[1])
dat$mom_dob_year <- na_codes(dat[[mom_dob_cands[1]]])
dat$mom_dob_year <- ifelse(dat$mom_dob_year < 100 & !is.na(dat$mom_dob_year),
                           1900L + dat$mom_dob_year, dat$mom_dob_year)
dat$mom_age_birth <- dat$birth_year - dat$mom_dob_year

# Same trap: HGC-MOTHER is the grandmother's education, not the mother's.
hgc_cands <- grep("MOTHER|FATHER", pick(dat, "^HGC", "mother education"),
                  value = TRUE, invert = TRUE)
if (!length(hgc_cands))
  stop("Only HGC-MOTHER/HGC-FATHER found -- those are the grandparents' ",
       "education. Re-pull Extract B with the respondent's own highest grade ",
       "completed (HGC or HGCREV, no MOTHER/FATHER suffix).")
hgc_col <- hgc_cands[1]
record_miss("mother highest grade", dat[[hgc_col]], "B (mother)", hgc_col)
dat$mom_college <- as.integer(na_codes(dat[[hgc_col]]) >= 13)

afqt_cols <- pick(dat, "AFQT", "AFQT")
cat(sprintf("AFQT columns carried: %s\n", paste(afqt_cols, collapse = ", ")))
record_miss("mother AFQT", dat[[afqt_cols[1]]], "B (mother)", afqt_cols[1])
dat$afqt <- na_codes(dat[[afqt_cols[1]]])

add_num <- function(target, pattern, what, extract = "A (child)") {
  cols <- pick(dat, pattern, what, required = FALSE)
  if (!length(cols)) { warning(what, " not in extract; left as NA"); return(rep(NA_real_, nrow(dat))) }
  record_miss(what, dat[[cols[1]]], extract, cols[1])
  na_codes(dat[[cols[1]]])
}
dat$birth_weight <- add_num("birth_weight", "^PST0009",   "birth weight (oz)")
dat$early_late   <- add_num("early_late",   "^PST0005",   "born early or late")
dat$prem_weeks   <- add_num("prem_weeks",   "^PST0006",   "# weeks early/late")
dat$breastfed    <- add_num("breastfed",    "^PST0121",   "child breastfed (0/1)")
dat$daycare      <- add_num("daycare",      "^CS880973",  "ever in day care")
dat$child_sex    <- add_num("child_sex",    "^CSEX",      "sex of child")
dat$child_race   <- add_num("child_race",   "^CRACE",     "race of child")

# PST0005 codes 1 = EARLY, 2 = LATE, so prematurity is early *and* nonzero
# weeks -- PST0006 alone cannot distinguish "3 weeks early" from "3 late".
# 9 birth weights are physically impossible (three at 0 oz, two above 240 oz
# = 15 lb). Almost certainly coding errors; blanked rather than winsorised so
# they are treated as missing rather than as real extreme values.
bw_bad <- which(!is.na(dat$birth_weight) &
                (dat$birth_weight < 16 | dat$birth_weight > 240))
if (length(bw_bad)) {
  cat(sprintf("blanked %d implausible birth weights (<16 or >240 oz)\n",
              length(bw_bad)))
  dat$birth_weight[bw_bad] <- NA
}

dat$premature <- as.integer(dat$early_late == 1 & dat$prem_weeks > 0)

# NOTE: F&R use breastfeeding beyond 24 weeks. PST0121 is a yes/no
# indicator, not a duration; the duration variable was not tagged in this
# extract. Either add it on a re-pull or state the deviation.

# ---- the audit ----------------------------------------------------
# This is the number the whole applied section rests on: how much of the
# sample F&R's "completely observed covariates and outcomes" restriction
# throws away, and therefore how much data BOPiT recovers.
# Day care and prematurity are dropped by default. Their missingness is
# ~60-68 percentage points of -7 ("not asked this round") against only 0-4
# points of actual nonresponse: day care is asked in the 1988 survey alone,
# prematurity of roughly 40% of children. Requiring them complete discards
# 85% of the sample for reasons that have nothing to do with the missing-data
# problem under study, and it drags the other seven covariates down with it.
# Pass --include-sparse to reproduce the 9-covariate F&R specification.
SPARSE   <- c("daycare", "premature")
covs_all <- c("child_sex", "child_race", "birth_weight", "afqt",
              "mom_age_birth", "mom_college", "breastfed", SPARSE)
covs <- if ("--include-sparse" %in% args) covs_all else setdiff(covs_all, SPARSE)
cat(sprintf("\ncovariate set: %d variables%s\n", length(covs),
            if (length(covs) < length(covs_all))
              paste0(" (dropped: ", paste(SPARSE, collapse = ", "), ")") else ""))
# The saved file keeps ALL merged children, including those with a missing
# outcome or missing covariates: BOPiT imputes those too, so excluding them
# would discard exactly the cases the general model exists to handle. The
# audit below is still computed on the PIAT-observed subset, because that is
# the population Feldman and Reiter's complete-case restriction applies to
# and the comparison only means something on the same footing.
analytic <- dat[!is.na(dat$piat_math), ]
full <- dat

complete_cov <- stats::complete.cases(analytic[, covs])
n_fr   <- sum(complete_cov)
n_all  <- nrow(analytic)
n_bopit <- sum(complete_cov | !is.na(analytic$piat_math))

audit <- c(
  sprintf("children with a PIAT math score:            %6d", n_all),
  sprintf("  ... and all %d covariates observed:        %6d  (%.1f%%)",
          length(covs), n_fr, 100*n_fr/n_all),
  sprintf("  ... discarded by that restriction:        %6d  (%.1f%%)",
          n_all - n_fr, 100*(n_all - n_fr)/n_all),
  "",
  sprintf("treatment W missing, retained sample:        %6.1f%%",
          100 * mean(is.na(analytic$W[complete_cov]))),
  "",
  "why the treatment is missing (income item):",
  paste0("  ", capture.output(print(table(analytic$income_miss[complete_cov])))),
  "",
  "per-covariate missingness, among PIAT-observed children (* = dropped):",
  paste0("  ", sprintf("%-16s %5.1f%%%s", covs_all,
                       100 * colMeans(is.na(analytic[, covs_all])),
                       ifelse(covs_all %in% setdiff(covs_all, covs), " *", ""))),
  "",
  "sensitivity of the retained sample to the two sparse covariates:",
  paste0("  ", sprintf("%-22s %6d  (%.1f%%)",
    c("all 9 covariates", "drop daycare", "drop premature", "drop both"),
    vapply(list(covs_all, setdiff(covs_all, "daycare"),
                setdiff(covs_all, "premature"), setdiff(covs_all, SPARSE)),
           function(cs) sum(stats::complete.cases(analytic[, cs])), numeric(1)),
    100 * vapply(list(covs_all, setdiff(covs_all, "daycare"),
                      setdiff(covs_all, "premature"), setdiff(covs_all, SPARSE)),
           function(cs) mean(stats::complete.cases(analytic[, cs])), numeric(1)))),
  "",
  sprintf("  Running with %d covariates; F&R report n = 2189 on 9.", length(covs)),
  "  Day care is asked in the 1988 round only and prematurity of ~40% of",
  "  children, so their missingness is survey design rather than refusal.",
  "  Dropping them keeps 7882 children with the treatment still 22.8%",
  "  missing -- a larger sample AND a cleaner missing-data problem.")
writeLines(audit, file.path(outdir, "nlsy_audit.txt"))
cat("\n"); cat(audit, sep = "\n")

# ---- per-variable missingness table ----------------------------------
mt <- do.call(rbind, MISS_LOG$rows)
mt <- mt[order(-mt$pct_missing), ]
write.csv(mt, file.path(outdir, "nlsy_missingness.csv"), row.names = FALSE)

hdr <- sprintf("%-26s %-11s %7s %7s %8s %6s %6s %7s", "variable", "extract",
               "obs", "%miss", "%nonresp", "%n/a", "%skip", "%noyr")
lines <- c("", "PER-VARIABLE MISSINGNESS (all merged children, n = " %+%
             nrow(dat) %+% ")", "", hdr, strrep("-", nchar(hdr)),
  sprintf("%-26s %-11s %7d %7.1f %8.1f %6.1f %6.1f %7.1f",
          substr(mt$variable, 1, 26), mt$extract, mt$observed, mt$pct_missing,
          mt$pct_nonresponse, mt$pct_not_appl, mt$pct_skip_nonint,
          mt$pct_no_year))
writeLines(c(audit, lines), file.path(outdir, "nlsy_audit.txt"))
cat(lines, sep = "\n")

keep <- c("momid", "piat_math", "piat_year", "W", "income", "income_miss", covs_all)
saveRDS(analytic[, intersect(keep, names(analytic))],
        file.path(outdir, "nlsy_analytic.rds"))
saveRDS(full[, intersect(keep, names(full))],
        file.path(outdir, "nlsy_full.rds"))
cat(sprintf("\nfull sample: %d children (PIAT-observed subset: %d)\n",
            nrow(full), nrow(analytic)))
cat(sprintf("\n\nWrote %s/nlsy_analytic.rds and nlsy_audit.txt\n", outdir))
