# BayesDH — Code Bundle (third revision)

## 00. MCMC baselines (third revision) — read this first

* `mcmc_cox_hmc.R` + `src/hmc_cox.c` replace the elliptical-slice samplers
  (`mcmc_cox_shrinkage.R`, removed). Hamiltonian-Monte-Carlo-within-Gibbs:
  the coefficient vector is updated jointly by HMC (diagonal mass = partial-
  likelihood curvature + current prior precision; step size tuned by dual
  averaging during warm-up, then frozen), the scale/indicator parameters by
  their exact full conditionals. Breslow partial likelihood with ties.
  - MCMC-SpikeSlab: SSVS (v0 = 1e-3, v1 = 1, theta ~ Beta(1,1)); start at EMVS mode.
  - MCMC-Horseshoe: Makalic–Schmidt Gibbs for lambda_j, tau; start at beta = 0.
  - Bayesian Lasso: blocked draw of (lambda, s_j) | beta; start at Laplace mode.
* **One budget for every MCMC result**: one chain, 2,000 iterations, 500 warm-up
  (`MCMC_ITER` / `MCMC_BURN` in models.R and all run scripts).
* The C file is compiled automatically on first use (`R CMD SHLIB`); an R
  toolchain is required. OpenBLAS is recommended (all timings in the paper
  used OpenBLAS, one thread: `OPENBLAS_NUM_THREADS=1`).
* New scripts: `run_revision_mcmc.R` (main simulations and weak signal, same
  data sets and folds as `run_revision_vb.R`, per-data-set checkpoints),
  `run_revision_mcmc_diag.R` (two-chain diagnostics at the same budget),
  `summarise_mcmc.R`. DLBCL: `BAYESDH_REAL_METHODS="MCMC_SpikeSlab,MCMC_Horseshoe,BayesLasso" Rscript run_realdata_screened.R`.
* Removed: `run_revision_mcmc_budget.R` (budget comparison no longer reported).

---

## (second-revision notes)

## 0. What changed in the second revision (read this first)

* **`vb_cox_dh.R` rewritten** to implement Algorithm 1 of the revised manuscript
  line by line (equation numbers in the comments refer to Section 4.1 and
  Appendix A). Full Makalic–Schmidt hierarchy with auxiliary factors
  q(nu_j), q(xi); non-constant shapes 1/2 + alpha_j/2 and 1/2 + sum(alpha)/2;
  variational Beta factor q(theta); complete inclusion log-odds
  psi_j = <log theta> - <log(1-theta)> + 0.5 log s2_j - 0.5 <log lambda_j^2 tau^2> + mu_j^2/(2 s2_j);
  expansion of the partial likelihood at the marginal mean m = alpha*mu;
  the full surrogate ELBO (`.vb_elbo`). No damping.
* **Matched settings**: BayesDH, VB-SpikeSlab and VB-Horseshoe all infer
  tau ~ C+(0,1) (`tau_mode = "hier"`) and theta ~ Beta(1,1); nothing is tuned.
  `tau_mode = "fixed", tau = <sd>` is available for sensitivity analysis only
  (note: `tau` is now on the STANDARD-DEVIATION scale; the old `tau_fixed`
  argument was a variance). `vb_cox_dh_auto()` has been removed.
* VB-Horseshoe selection: `hs_rule = "kappa"` (1 - kappa_j >= 0.5) or `"ci"`.
* `models.R`: VB wrappers updated; `VBHorseshoe_CI` added; Lasso/ElasticNet
  read coefficients from the cv path (no refit); Ridge's undocumented
  |b_j| > 0.01 max|b| "selection" rule is now documented in the code.
* `mcmc_cox_shrinkage.R`: horseshoe local-scale draws vectorised (same full
  conditionals); elliptical slice sampler treats non-finite proposals as
  rejections.
* `run_realdata_screened.R`: no internal tau grid; `BAYESDH_REAL_METHODS`
  restricts the methods rerun.
* New scripts: `run_revision_vb.R` (matched ablations + threshold-free
  summaries), `run_revision_weak.R`, `run_revision_sensitivity.R`,
  `run_revision_mcmc_budget.R`, `run_revision_timing.R`,
  `make_revision_convergence.R`, `summarise_revision.R`,
  `summarise_realdata.R`, `tests/numcheck.R` (Appendix B).
* Outputs of every revision run are in `../results/` of the delivery bundle.

Example:
```
Rscript run_revision_vb.R 1000 1 0.1        # p, scenario, censoring-time rate
Rscript run_revision_vb.R 100 1 0.1 50 weak # weak-signal threshold-free summaries
```

---

# BayesDH — Revised Reproducible Code Bundle

Dirac–Horseshoe variational-Bayes Cox model (BayesDH) for high-dimensional
survival analysis and gene selection, with a full comparator suite.

This revision adds a Bayesian Lasso comparator, fixes the VB-Horseshoe
failure under correlated predictors, and separates **prediction** assessment
(cross-validation) from **variable-selection** assessment (full-sample
Monte-Carlo against truth, or subsampling stability on real data). Earlier
revision notes (repeated CV, standard Cox, RSF, genuine MCMC, all-method
supplementary, FDR sensitivity plots, base-R metrics, no time budget) still
apply and are retained.

---

## 1. What changed in this revision

### (1) BayesLasso comparator (new)
A self-contained Bayesian Lasso Cox model (Park & Casella, 2008):
`beta_j | tau2_j ~ N(0, tau2_j)`, `tau2_j ~ Exp(lambda^2/2)`,
`lambda^2 ~ Gamma(r, delta)`, so marginally `beta_j ~ Laplace(lambda)`.
Coefficients are updated by elliptical slice sampling under the Gaussian
scale-mixture prior; the augmentation variances `1/tau2_j` are drawn from an
inverse-Gaussian and `lambda^2` from its Gamma full conditional. Because the
Laplace prior does not zero coefficients, selection uses the central 90%
credible interval excluding 0 (as for the horseshoe). Implemented in
`mcmc_cox_shrinkage.R::mcmc_cox_bayeslasso()`; wired in as method
`BayesLasso`. No external package is required.

### (2) VB-Horseshoe correlated-predictor fix
**Symptom.** The previous VB update diverged to `NaN` once predictors were
even moderately correlated (rho ≥ 0.7), and — when it did run — the pure
horseshoe reported *every* variable as selected.

**Cause.** The coefficient update linearised the Cox log-partial-likelihood
with the **diagonal of the coefficient-space Hessian** (diag of X'WX) and
updated all p coordinates at once. That discards the off-diagonal curvature
created by predictor correlation, so correlated columns each absorb the
shared signal, the step overshoots, and the iteration blows up. Separately,
the pure-horseshoe path left the inclusion indicator `alpha_j = 1` for all j,
so "selected = {alpha_j ≥ 0.5}" returned all variables.

**Fix.** We now use the Cox IRLS quadratic approximation (Simon et al. 2011,
*coxnet*): diagonalise only in **observation space** to get per-subject
working weights `w_i` and working responses `z_i`, then solve the resulting
weighted least-squares problem by **cyclic coordinate ascent**. Each
coordinate update uses the working residual with every other predictor's fit
removed, so predictor correlation is handled exactly. The ELBO is monotone
and the C-index stays ~0.93 for all rho up to 0.95. For the pure horseshoe
(no spike), a variable is selected when its variational 90% credible interval
excludes 0. See the header of `vb_cox_dh.R` for the full derivation. The same
fix stabilises VB-SpikeSlab and BayesDH, which now give exact, correct
selection under strong correlation (e.g. TP = 5/5, FP = 0 at rho = 0.9).

### (3) Correct variable-selection assessment
K-fold CV is the right tool for **prediction**, but not for **selection**:
each fold fits on only (K-1)/K of the data (so the selected set is the one a
method would return at a *smaller* sample size), and the K folds overlap
heavily (they are not independent replicates), which biases TPR/FDR and
understates their variability. We therefore separate the two questions:

- **Prediction** → repeated K-fold CV (held-out C-index / AUC).
- **Selection, simulation (truth known)** → each method is fitted once on the
  **full sample** and scored against the true active set; the independent
  Monte-Carlo data sets supply the mean ± sd. (`selection_eval_full()`.)
- **Selection, real data (no truth)** → **subsampling stability**
  (Meinshausen & Bühlmann, 2010): refit on many 50% subsamples, report each
  variable's selection frequency, the stable set (frequency ≥ π), and the
  Nogueira–Sechidis–Brown (2018) stability index. (`stability_selection_eval()`.)

`run_supplementary.R` section (D) shows the two selection assessments
side-by-side, documenting that CV selection metrics differ from the
full-sample Monte-Carlo values and have understated variance — the empirical
justification for the split. `repeated_cv_eval()` now returns prediction
metrics only unless `perfold_selection = TRUE` is requested (used solely for
that comparison).

---

## 2. Files

Core method
- `vb_cox_dh.R` — VB core (this revision: coordinate-ascent update, CI-based
  horseshoe selection). Entry points `vb_cox_dh()`, `vb_cox_horseshoe()`,
  `vb_cox_spikeslab()`, `vb_cox_dh_auto()`.
- `mcmc_cox_shrinkage.R` — base-R MCMC Cox samplers: `mcmc_cox_spikeslab()`,
  `mcmc_cox_horseshoe()`, and `mcmc_cox_bayeslasso()` (new).

Shared harness
- `models.R` — comparator registry (`get_methods()`), base-R metrics, and the
  three evaluation engines: `repeated_cv_eval()` (prediction),
  `selection_eval_full()` (full-sample MC selection), and
  `stability_selection_eval()` (subsampling stability).

Analyses (run with `Rscript <file>.R`, or append `quick` for a fast smoke run)
- `run_simulation.R` — grid over p × scenario × censoring; CV prediction +
  full-sample MC selection. Writes `sim_main.rds`, `sim_perfold.rds`.
- `run_supplementary.R` — (A) weak signal all methods; (B) τ sensitivity +
  FDR plot; (C) θ-prior sensitivity + FDR plot; (D) CV-vs-MC selection check.
- `run_realdata_screened.R` — DLBCL: repeated 10-fold CV prediction (with
  per-fold, training-only screening) + subsampling stability selection.

Reporting
- `make_tables.R`, `make_latex_tables.R`, `make_figures.R` — base-R summary
  tables, LaTeX bodies, and figures (no dplyr/ggplot2 needed).

Demo data
- `example_data/synthetic_dlbcl_demo.csv` — small synthetic cohort with the
  expected schema.

Running on the LSHTM HPC
- `HPC_GUIDE.md` — step-by-step guide for the LSHTM SLURM cluster.
- `hpc/` — SLURM job scripts, package-install and combine helpers, and a
  central `config.sh`. The simulation runs as a parallel array job; the
  supplementary and real-data analyses run as single jobs. See the guide.

---

## 3. Method set

Always available (base R only): `Cox`, `VBSpikeSlab`, `VBHorseshoe`,
`BayesDH`, `MCMC_SpikeSlab`, `MCMC_Horseshoe`, `BayesLasso`.
Package-gated (used automatically when installed, skipped otherwise):
`Lasso`/`Ridge`/`ElasticNet` (glmnet), `SCAD`/`MCP` (ncvreg), `GBM` (gbm),
`RSF` (ranger, or randomForestSRC on R>=4.3). The two MCMC methods use `BhGLM` / `rstanarm` when
present and the built-in samplers otherwise; `BayesLasso` is always built-in.

---

## 4. How to run

```r
Rscript run_simulation.R          # or: Rscript run_simulation.R quick
Rscript run_supplementary.R
Rscript run_realdata_screened.R   # needs your cohort CSV (see below)
Rscript make_tables.R             # after run_simulation.R
Rscript make_latex_tables.R
Rscript make_figures.R
```

### Real data
Place your cohort CSV in this folder (default `chop.csv`): one row per
patient, columns id, `survtime`, `status` (1 = event), then one column per
gene from column 4 on. If your file differs, edit `DATA_FILE`, `TIME_COL`,
`STATUS_COL`, `GENE_START_COL` at the top of `run_realdata_screened.R`. To
try the pipeline on the bundled demo, set
`DATA_FILE <- "example_data/synthetic_dlbcl_demo.csv"`.

---

## 5. Tuning knobs (set before the scripts source `models.R`)

| Variable       | Meaning                                   | Default |
|----------------|-------------------------------------------|---------|
| `MCMC_ITER`    | total MCMC iterations                     | 1500    |
| `MCMC_BURN`    | MCMC burn-in                              | 500     |
| `MCMC_BACKEND` | `"auto"`, `"builtin"`, `"package"`        | "auto"  |
| `RSF_NTREE`    | trees for RSF                             | 500     |
| `VB_MAXIT`     | VB max iterations                         | 250     |
| `K_FOLDS`      | CV folds (run scripts)                    | 10      |
| `KSCREEN`      | genes kept per fold (real data)           | 1000    |
| `STAB_B`       | subsamples for stability selection        | 100     |

Every run script also honours a `quick` command-line argument.

---

## 6. Environment

R ≥ 4.x. Only `survival` and `MASS` are strictly required; the whole
pipeline runs on those two, and any missing optional package is skipped with
a one-line notice rather than an error.

---

## 7. Notes on behaviour

- **lp convention:** higher linear predictor ⇒ higher hazard (good models
  have C-index > 0.5).
- **Horseshoe and Bayesian Lasso over-select** relative to the spike models:
  they shrink but do not zero coefficients, so credible-interval selection is
  liberal (higher FDR, lower stability). BayesDH's Dirac spike is what
  delivers exact sparsity — this contrast is the point of the comparison, not
  a defect of those baselines.
- **Spike-and-slab is deliberately conservative** at p = 1000: it controls
  FDR aggressively and may select few genes under weak signal.
