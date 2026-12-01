# 01_build_cohort.R
# -------------------------------------------------------
# Build analytic dataset from MIMIC-IV v3.1 for CATE
# analysis of vasopressor initiation on ICU LOS.
#
# Output: data/processed/cohort.rds
#   One row per ICU stay with columns:
#   stay_id, subject_id, hadm_id  -- identifiers
#   W                             -- treatment (vasopressor in 24h)
#   Y                             -- outcome (log1p ICU LOS, capped)
#   los_raw                       -- raw LOS in days
#   age, female                   -- demographics
#   emergency                     -- admission type binary
#   ins_medicare, ins_medicaid    -- insurance indicators
#   mech_vent                     -- mechanical ventilation in 24h
#   elixhauser                    -- van Walraven weighted score
#   has_cancer, has_renal         -- comorbidity flags
#   n_icd                         -- ICD code count (severity proxy)
# -------------------------------------------------------

suppressPackageStartupMessages({
  library(data.table)
  library(comorbidity)
})

RAW  <- "data/raw"
PROC <- "data/processed"
dir.create(PROC, recursive = TRUE, showWarnings = FALSE)

cat("Loading raw MIMIC-IV files...\n")

icustays    <- fread(file.path(RAW, "icu/icustays.csv.gz"))
patients    <- fread(file.path(RAW, "hosp/patients.csv.gz"))
admissions  <- fread(file.path(RAW, "hosp/admissions.csv.gz"))
diagnoses   <- fread(file.path(RAW, "hosp/diagnoses_icd.csv.gz"))
inputevents <- fread(file.path(RAW, "icu/inputevents.csv.gz"))
procevents  <- fread(file.path(RAW, "icu/procedureevents.csv.gz"))

cat(sprintf("  icustays:    %d rows\n", nrow(icustays)))
cat(sprintf("  inputevents: %d rows\n", nrow(inputevents)))
cat(sprintf("  procevents:  %d rows\n", nrow(procevents)))
cat(sprintf("  diagnoses:   %d rows\n", nrow(diagnoses)))

# -------------------------------------------------------
# Step 1: ICU stay filtering
# -------------------------------------------------------
cat("\nStep 1: Filtering ICU stays...\n")

# Attach age
stays <- merge(icustays, patients[, .(subject_id, anchor_age, gender)],
               by = "subject_id")

# Adults only
stays <- stays[anchor_age >= 18]

# First ICU stay per patient (by intime)
stays[, intime_dt := as.POSIXct(intime)]
stays <- stays[order(subject_id, intime_dt)]
stays <- stays[, .SD[1L], by = subject_id]

# Minimum LOS of 1 day
stays <- stays[los >= 1]

cat(sprintf("  After adult/first-stay/LOS filters: %d stays\n", nrow(stays)))

# -------------------------------------------------------
# Step 2: Sepsis cohort using explicit ICD coding
# ICD-9:  038.x  septicemia
#         99591  sepsis
#         99592  severe sepsis
#         78552  septic shock
# ICD-10: A40.x  streptococcal sepsis
#         A41.x  other sepsis
#         R6520  severe sepsis without septic shock
#         R6521  severe sepsis with septic shock
# -------------------------------------------------------
cat("\nStep 2: Identifying sepsis patients...\n")

sepsis9_pfx  <- c("038", "99591", "99592", "78552")
sepsis10_pfx <- c("A40", "A41", "R6520", "R6521")

sepsis_hadm <- diagnoses[
  (icd_version == 9  & (substr(icd_code, 1, 3) == "038" |
                         icd_code %in% c("99591", "99592", "78552"))) |
  (icd_version == 10 & (substr(icd_code, 1, 3) %in% c("A40", "A41") |
                         icd_code %in% c("R6520", "R6521"))),
  .(hadm_id)
]
sepsis_hadm <- unique(sepsis_hadm)

cat(sprintf("  Unique hadm_ids with sepsis codes: %d\n", nrow(sepsis_hadm)))

stays <- stays[hadm_id %in% sepsis_hadm$hadm_id]
cat(sprintf("  Stays after sepsis filter: %d\n", nrow(stays)))

# -------------------------------------------------------
# Step 3: Treatment W — vasopressor within first 24h
# -------------------------------------------------------
cat("\nStep 3: Building treatment W...\n")

vasopressor_itemids <- c(221906L, 221289L, 221662L, 222315L, 221749L)

vasp <- inputevents[itemid %in% vasopressor_itemids,
                    .(stay_id, starttime)]
vasp[, starttime := as.POSIXct(starttime)]

vasp <- merge(vasp, stays[, .(stay_id, intime_dt)], by = "stay_id")
vasp <- vasp[starttime <= intime_dt + 24 * 3600]

vasp_flag <- unique(vasp[, .(stay_id)])[, W := 1L]
stays <- merge(stays, vasp_flag, by = "stay_id", all.x = TRUE)
stays[is.na(W), W := 0L]

cat(sprintf("  Vasopressor rate: %.1f%% (%d / %d)\n",
            100 * mean(stays$W), sum(stays$W), nrow(stays)))

# -------------------------------------------------------
# Step 4: Outcome Y — log1p(LOS), capped at 99th pctile
# -------------------------------------------------------
cat("\nStep 4: Building outcome Y...\n")

los_cap <- quantile(stays$los, 0.99)
stays[, los_capped := pmin(los, los_cap)]
stays[, Y := log1p(los_capped)]

cat(sprintf("  LOS 99th pctile cap: %.1f days\n", los_cap))
cat(sprintf("  LOS median=%.1f  mean=%.1f  max(raw)=%.1f\n",
            median(stays$los), mean(stays$los), max(stays$los)))
cat(sprintf("  Y (log1p) median=%.2f  mean=%.2f\n",
            median(stays$Y), mean(stays$Y)))

# -------------------------------------------------------
# Step 5a: Demographics and admission characteristics
# -------------------------------------------------------
cat("\nStep 5: Building covariates...\n")

stays[, age    := anchor_age]
stays[, female := as.integer(gender == "F")]

adm_cols <- admissions[, .(hadm_id, admission_type, insurance)]
stays <- merge(stays, adm_cols, by = "hadm_id", all.x = TRUE)

stays[, emergency   := as.integer(grepl("EMER|URGENT", admission_type,
                                         ignore.case = TRUE))]
stays[, ins_medicare := as.integer(insurance == "Medicare")]
stays[, ins_medicaid := as.integer(insurance == "Medicaid")]

# -------------------------------------------------------
# Step 5b: Mechanical ventilation in first 24h
# itemid 225792 = Invasive Ventilation
# itemid 225794 = Non-invasive Ventilation
# -------------------------------------------------------
mv_itemids <- c(225792L, 225794L)

mv <- procevents[itemid %in% mv_itemids, .(stay_id, starttime)]
mv[, starttime := as.POSIXct(starttime)]
mv <- merge(mv, stays[, .(stay_id, intime_dt)], by = "stay_id")
mv <- mv[starttime <= intime_dt + 24 * 3600]
mv_flag <- unique(mv[, .(stay_id)])[, mech_vent := 1L]

stays <- merge(stays, mv_flag, by = "stay_id", all.x = TRUE)
stays[is.na(mech_vent), mech_vent := 0L]

cat(sprintf("  Mechanical ventilation rate: %.1f%%\n",
            100 * mean(stays$mech_vent)))

# -------------------------------------------------------
# Step 5c: Comorbidities (Elixhauser) via comorbidity pkg
# Run ICD-9 and ICD-10 separately, combine by taking max
# per comorbidity across coding systems for the same stay.
# -------------------------------------------------------
diag_stays <- diagnoses[hadm_id %in% stays$hadm_id]

diag9  <- diag_stays[icd_version == 9,  .(hadm_id, icd_code)]
diag10 <- diag_stays[icd_version == 10, .(hadm_id, icd_code)]

elix9  <- comorbidity(x = as.data.frame(diag9),
                      id = "hadm_id", code = "icd_code",
                      map = "elixhauser_icd9_quan",  assign0 = FALSE)
elix10 <- comorbidity(x = as.data.frame(diag10),
                      id = "hadm_id", code = "icd_code",
                      map = "elixhauser_icd10_quan", assign0 = FALSE)

# Compute van Walraven weighted scores
score9  <- score(elix9,  weights = "vw", assign0 = FALSE)
score10 <- score(elix10, weights = "vw", assign0 = FALSE)

elix_scores <- merge(
  data.table(hadm_id = elix9$hadm_id,  score9  = score9),
  data.table(hadm_id = elix10$hadm_id, score10 = score10),
  by = "hadm_id", all = TRUE
)
elix_scores[is.na(score9),  score9  := 0]
elix_scores[is.na(score10), score10 := 0]
elix_scores[, elixhauser := pmax(score9, score10)]

stays <- merge(stays, elix_scores[, .(hadm_id, elixhauser)],
               by = "hadm_id", all.x = TRUE)
stays[is.na(elixhauser), elixhauser := 0]

# Cancer and renal flags: union across ICD-9 and ICD-10
cancer_cols <- c("metacanc", "solidtum")
renal_cols  <- c("rf")

get_flag <- function(elix_df, cols) {
  present <- intersect(cols, names(elix_df))
  if (length(present) == 0) return(data.table(hadm_id = elix_df$hadm_id, flag = 0L))
  data.table(hadm_id = elix_df$hadm_id,
             flag    = as.integer(rowSums(elix_df[, present, drop = FALSE]) > 0))
}

cancer9  <- get_flag(elix9,  cancer_cols); setnames(cancer9,  "flag", "cancer9")
cancer10 <- get_flag(elix10, cancer_cols); setnames(cancer10, "flag", "cancer10")
renal9   <- get_flag(elix9,  renal_cols);  setnames(renal9,   "flag", "renal9")
renal10  <- get_flag(elix10, renal_cols);  setnames(renal10,  "flag", "renal10")

flags <- Reduce(function(a, b) merge(a, b, by = "hadm_id", all = TRUE),
                list(cancer9, cancer10, renal9, renal10))
flags[is.na(flags)] <- 0L
flags[, has_cancer := pmax(cancer9, cancer10)]
flags[, has_renal  := pmax(renal9,  renal10)]

stays <- merge(stays, flags[, .(hadm_id, has_cancer, has_renal)],
               by = "hadm_id", all.x = TRUE)
stays[is.na(has_cancer), has_cancer := 0L]
stays[is.na(has_renal),  has_renal  := 0L]

# -------------------------------------------------------
# Step 5d: ICD code count per admission
# -------------------------------------------------------
n_icd <- diag_stays[, .N, by = hadm_id]
setnames(n_icd, "N", "n_icd")
stays <- merge(stays, n_icd, by = "hadm_id", all.x = TRUE)
stays[is.na(n_icd), n_icd := 0L]

# -------------------------------------------------------
# Step 6: Assemble final cohort
# -------------------------------------------------------
cat("\nStep 6: Assembling final cohort...\n")

cohort <- stays[, .(
  stay_id, subject_id, hadm_id,
  W,
  Y, los_raw = los,
  age, female,
  emergency, ins_medicare, ins_medicaid,
  mech_vent,
  elixhauser, has_cancer, has_renal,
  n_icd
)]

# Drop any rows with NA in covariates (should be minimal)
complete_mask <- complete.cases(cohort)
n_dropped <- sum(!complete_mask)
if (n_dropped > 0) cat(sprintf("  Dropping %d rows with missing covariates\n", n_dropped))
cohort <- cohort[complete_mask]

# -------------------------------------------------------
# Step 7: Sanity checks
# -------------------------------------------------------
cat("\n=== SANITY CHECKS ===\n")
cat(sprintf("Final cohort size:        %d stays\n", nrow(cohort)))
cat(sprintf("Vasopressor rate (W=1):   %.1f%%\n",   100 * mean(cohort$W)))
cat(sprintf("LOS median (days):        %.1f\n",     median(cohort$los_raw)))
cat(sprintf("LOS mean   (days):        %.1f\n",     mean(cohort$los_raw)))
cat(sprintf("Y (log1p) mean:           %.2f\n",     mean(cohort$Y)))
cat(sprintf("Age mean:                 %.1f\n",     mean(cohort$age)))
cat(sprintf("Female:                   %.1f%%\n",   100 * mean(cohort$female)))
cat(sprintf("Emergency admission:      %.1f%%\n",   100 * mean(cohort$emergency)))
cat(sprintf("Medicare:                 %.1f%%\n",   100 * mean(cohort$ins_medicare)))
cat(sprintf("Medicaid:                 %.1f%%\n",   100 * mean(cohort$ins_medicaid)))
cat(sprintf("Mech ventilation:         %.1f%%\n",   100 * mean(cohort$mech_vent)))
cat(sprintf("Elixhauser mean (vw):     %.1f\n",     mean(cohort$elixhauser)))
cat(sprintf("Has cancer:               %.1f%%\n",   100 * mean(cohort$has_cancer)))
cat(sprintf("Has renal failure:        %.1f%%\n",   100 * mean(cohort$has_renal)))
cat(sprintf("ICD code count mean:      %.1f\n",     mean(cohort$n_icd)))

cat("\nCovariate matrix X dimensions:", nrow(cohort), "x",
    length(setdiff(names(cohort), c("stay_id","subject_id","hadm_id","W","Y","los_raw"))), "\n")

# -------------------------------------------------------
# Save
# -------------------------------------------------------
saveRDS(cohort, file.path(PROC, "cohort.rds"))
cat(sprintf("\nSaved to %s\n", file.path(PROC, "cohort.rds")))
