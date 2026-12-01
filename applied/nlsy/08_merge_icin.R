# 08_merge_icin.R
# -------------------------------------------------------------------
# Build the results file the paper's NLSY section uses since 10 Nov 2026:
# BOPT (and complete case) from the ICIN run, MICE-rf from the original run.
# The ICIN run used --skip-mice; MICE-rf does not depend on the BOPT
# sampler, so its original results are reused unchanged.
#
#   in : ../results_nlsy/nlsy_methods_seed1.rds              (original, has MICE)
#        ../results_nlsy/nlsy_methods_seed1_icin_chain.rds   (--icin --chain-fix)
#   out: ../results_nlsy_icin/nlsy_methods_seed1.rds
#
# Then: Rscript 03_aggregate_nlsy.R --indir ../results_nlsy_icin
#       Rscript 06_heterogeneity_nlsy.R --indir ../results_nlsy_icin
#       Rscript 07_imputation_diagnostics.R --indir ../results_nlsy_icin
# -------------------------------------------------------------------
orig <- readRDS("../results_nlsy/nlsy_methods_seed1.rds")
icin <- readRDS("../results_nlsy/nlsy_methods_seed1_icin_chain.rds")
stopifnot(identical(orig$test_idx, icin$test_idx))
out <- icin
out$results$mice_rf     <- orig$results$mice_rf
out$timing$mice_rf      <- orig$timing$mice_rf
out$imputations$mice    <- orig$imputations$mice
out$settings$M          <- orig$settings$M
out$settings$mice_from  <- "nlsy_methods_seed1.rds (original run)"
dir.create("../results_nlsy_icin", showWarnings = FALSE)
saveRDS(out, "../results_nlsy_icin/nlsy_methods_seed1.rds")
cat(sprintf("ICIN BOPT ATE %.3f | MICE-rf ATE %.3f | CC ATE %.3f\n",
            out$results$bopit$ate, out$results$mice_rf$ate, out$results$cc$ate))
