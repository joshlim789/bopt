#!/bin/bash
# Sec. 4 simulation: all methods, seeds 1-1000, n = 500 training units.
# Run from the repo root:  sbatch slurm/submit_sec4.sh
# Then:  cd code && Rscript aggregate_results.R --indir ../results/sec4 --outdir ../summary/n1000 --n-clean 1000
#SBATCH --job-name=bopt_sec4
#SBATCH --array=1-1000%200
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=06:00:00
#SBATCH --output=logs/sec4_%a.out
#SBATCH --error=logs/sec4_%a.err

module load R/4.4.3   # the paper's runs used R 4.4.3; adjust for your cluster

mkdir -p logs results/sec4
cd code
Rscript run_replicate.R \
  --seed     "${SLURM_ARRAY_TASK_ID}" \
  --outdir   ../results/sec4 \
  --test-set ../data/test_set_n500_split.rds \
  --paper-n500
