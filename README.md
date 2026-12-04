# BOPT: Bayesian imputation for conditional average treatment effect estimation with missing binary treatments

Code for

> Lim, J. and Reiter, J. P. *Bayesian Imputation for Conditional Average Treatment
> Effect Estimation with Missing Binary Treatments.* arXiv:2612.04553.
> <https://arxiv.org/abs/2612.04553>

BOPT is a Gibbs sampler that combines a BART outcome surface (B), outcome-assisted
imputation of missing treatments (O; Feldman and Reiter, 2026) and a probit
propensity model (PT), with blocks for missing outcomes and covariates. The
sampler is in `code/gibbs_helpers.R` (treatment, outcome and propensity blocks)
and `semisynthetic/gibbs_x_block.R` (missing covariates). In the code the method
is keyed `bopit` / `gibbs_bart_init`.

No data are included. The simulations generate their own data; the
semi-synthetic study needs MIMIC-IV (credentialed); the NLSY application uses
public-use NLSY79 files that you download yourself.

## Requirements

R 4.4.3 (the version used for the paper) with `dbarts`, `MASS`, `truncnorm`,
`mice`, `missForest`, `grf`, `data.table` and `comorbidity`:

```r
install.packages(c("dbarts", "MASS", "truncnorm", "mice", "missForest",
                   "grf", "data.table", "comorbidity"))
```

MCMC output depends on the R and `dbarts` versions; exact replicate-by-replicate
reproduction needs R 4.4.3. The full studies were run as SLURM array jobs
(scripts in `slurm/` and `semisynthetic/`); a single replicate runs on a laptop.

## Section 4: simulation with missing treatments only

Synthetic data from the design of Feldman and Reiter (2026): ten correlated
covariates, probit treatment, quadratic CATE, about 30% of treatments missing at
random. Each replicate trains on n = 500 units; MSE and coverage are evaluated
at the 500 fixed test points in `data/test_set_n500_split.rds`.

```bash
sbatch slurm/submit_sec4.sh        # all methods, seeds 1-1000
sbatch slurm/submit_sec4_diag.sh   # both BOPT chains with per-sweep traces (R-hat diagnostic)

cd code
Rscript aggregate_results.R --indir ../results/sec4 --outdir ../summary/n1000 --n-clean 1000
Rscript aggregate_diag.R    --indir ../results/diag --outdir ../summary/diag
cd ../summary && Rscript ../code/recompute_sec4_long_oracle.R   # Table 1 and Appendix numbers
```

One replicate by hand: `cd code && Rscript run_replicate.R --seed 1 --outdir ../results/sec4 --test-set ../data/test_set_n500_split.rds --paper-n500`.

Figure 1 (CATE surfaces for one replicate):
`cd code && Rscript plot_cate_surface_sim.R --seeds 12 --n-iter 1500 --n-gibbs-burnin 300 --M 20 --n-test 1000 --outdir ../summary`.

`code/model_spec.R` holds the data-generating process and `code/gibbs_spec.R`
the sampler settings (200 trees, 20,000 draws).

## Section 5: semi-synthetic study with missing treatments, outcomes and covariates

Real covariates from MIMIC-IV v3.1 with simulated treatments, outcomes and a known
CATE. You need your own PhysioNet credentialed access to MIMIC-IV
(<https://physionet.org/content/mimiciv/3.1/>); no MIMIC-derived data are in this
repository, and none may be redistributed.

```bash
cd applied
PHYSIONET_USER=<you> bash download_mimic.sh   # raw tables -> applied/data/raw/
Rscript 01_build_cohort.R                     # sepsis ICU cohort
Rscript 02_induce_missingness.R               # writes data/processed/analytic_data.rds
cd ../semisynthetic
Rscript 00_build_population.R                 # standardised covariates, test set, calibration

cd .. && sbatch semisynthetic/submit_111.sh   # 500 replicates per scenario, n = 4,000
sbatch semisynthetic/submit_111_gibbs_oracle.sh
cd semisynthetic && Rscript 05_aggregate_111.R --indir results_s2/n4000/111 --outdir summary_111 \
    --gibbs-oracle-indir results_s2/n4000/111_gibbs_oracle
```

## Section 6: NLSY application

Public-use NLSY79 and NLSY79 Child/Young Adult data from NLS Investigator
(<https://www.nlsinfo.org/investigator>). Upload the tagsets in
`applied/nlsy/tagsets/` to NLS Investigator, download the extracts into
`applied/nlsy/raw/`, and see `applied/nlsy/TAGSET.md` for the variables.

```bash
cd applied/nlsy
Rscript 01_construct_nlsy.R --rawdir raw --outdir ../data/processed   # analytic file and missingness summary
Rscript 04_describe_nlsy.R                                    # descriptive summaries
Rscript 02_run_methods_nlsy.R --seed 1 --outdir ../results_nlsy                      # MAR fit, incl. MICE:rf
Rscript 02_run_methods_nlsy.R --seed 1 --skip-mice --icin --chain-fix --outdir ../results_nlsy   # ICIN fit (reported)
Rscript 08_merge_icin.R
Rscript 03_aggregate_nlsy.R         --indir ../results_nlsy_icin   # Figure (CATE vs AFQT)
Rscript 06_heterogeneity_nlsy.R     --indir ../results_nlsy_icin   # college figure, Appendix contrasts
Rscript 07_imputation_diagnostics.R --indir ../results_nlsy_icin   # Appendix diagnostics
```

## License

MIT; see `LICENSE`.

## Citation

```bibtex
@misc{lim2026bopt,
  author        = {Lim, Joshua and Reiter, Jerome P.},
  title         = {Bayesian Imputation for Conditional Average Treatment Effect
                   Estimation with Missing Binary Treatments},
  year          = {2026},
  eprint        = {2612.04553},
  archivePrefix = {arXiv},
  primaryClass  = {stat.ME},
  url           = {https://arxiv.org/abs/2612.04553}
}
```
