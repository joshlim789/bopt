#!/bin/bash
# Multi-seed driver. The DATA is fixed -- this is real NLSY, not resampled --
# so varying the seed varies only algorithmic randomness: the MICE draws, the
# OMIT Bernoulli and posterior draws, the BART MCMC and the BOPiT chain.
# The spread across seeds is therefore Monte Carlo error in each estimator,
# which is exactly what is needed to decide whether the ATE ordering
# (Naive MI 1.17 ... OMIT:lm 1.92) is real or noise.
for s in $(seq 1 "${1:-10}"); do
  echo "=== seed $s ($(date +%H:%M:%S)) ==="
  Rscript 02_run_methods_nlsy.R --seed "$s" --outdir ../results_nlsy
done
echo "=== all seeds done ($(date +%H:%M:%S)) ==="
