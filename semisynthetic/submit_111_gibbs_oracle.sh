#!/bin/bash
# submit_111_gibbs_oracle.sh
# ---------------------------------------------------------------
# Long-chain Oracle for Sec. 5 (cell 111, n = 4,000, 500 replicates).
# The paper's Oracle:BART is now the full chain run with every value observed,
# for as long as BOPiT (500 burn-in, 5,000 draws). submit_111.sh skipped that
# chain, so this reruns only Oracle, CC and Gibbs:Oracle on the same seeds;
# Oracle and CC must reproduce the main run exactly. Run from the repo root:
#
#   sbatch semisynthetic/submit_111_gibbs_oracle.sh
#   cd semisynthetic && Rscript 05_aggregate_111.R \
#       --indir results_s2/n4000/111 --outdir summary_111 \
#       --gibbs-oracle-indir results_s2/n4000/111_gibbs_oracle
# ---------------------------------------------------------------
#SBATCH --job-name=semisyn111_go
#SBATCH --array=1-500%150
#SBATCH --mem=24G
#SBATCH --time=10:00:00
#SBATCH --output=logs/semisyn111go_%A_%a.out
#SBATCH --error=logs/semisyn111go_%A_%a.err

module load R/4.4.3

mkdir -p logs
cd semisynthetic

Rscript 03_run_replicate_s2.R \
  --seed "${SLURM_ARRAY_TASK_ID}" \
  --cell 111 \
  --n-train 4000 \
  --only-gibbs-oracle \
  --outdir "results_s2/n4000/111_gibbs_oracle"
