#!/bin/bash
# submit_111.sh
# ---------------------------------------------------------------
# Sec. 5 as a single design: cell 111 --
# treatment, outcome and the Elixhauser column all MAR-missing -- at
# n = 4,000 training patients, 500 replicates. The OMIT methods (not reported
# in Sec. 5) and the Gibbs:Oracle chain are skipped. Run from the repo root:
#
#   sbatch semisynthetic/submit_111.sh
#   cd semisynthetic && Rscript 05_aggregate_111.R \
#       --indir results_s2/n4000/111 --outdir summary_111
# ---------------------------------------------------------------
#SBATCH --job-name=semisyn111
#SBATCH --array=1-500%100
#SBATCH --mem=24G
#SBATCH --time=10:00:00
#SBATCH --output=logs/semisyn111_%A_%a.out
#SBATCH --error=logs/semisyn111_%A_%a.err

module load R/4.4.3

mkdir -p logs
cd semisynthetic

Rscript 03_run_replicate_s2.R \
  --seed "${SLURM_ARRAY_TASK_ID}" \
  --cell 111 \
  --n-train 4000 \
  --skip-omit \
  --skip-gibbs-oracle \
  --outdir "results_s2/n4000/111"
