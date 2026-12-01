#!/bin/bash
# Sec. 4 / Appendix: the cold-start and sharpened-start BOPT chains with
# per-sweep traces, for the two-chain R-hat diagnostic. Seeds 1-1000.
# Run from the repo root:  sbatch slurm/submit_sec4_diag.sh
# Then:  cd code && Rscript aggregate_diag.R --indir ../results/diag --outdir ../summary/diag
#SBATCH --job-name=bopt_diag
#SBATCH --array=1-1000%200
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --output=logs/diag_%a.out
#SBATCH --error=logs/diag_%a.err

module load R/4.4.3

mkdir -p logs results/diag
cd code
Rscript run_diag_replicate.R \
  --seed     "${SLURM_ARRAY_TASK_ID}" \
  --outdir   ../results/diag \
  --test-set ../data/test_set_n500_split.rds
