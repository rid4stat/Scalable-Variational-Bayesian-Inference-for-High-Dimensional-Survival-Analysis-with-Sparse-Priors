# Running BayesDH on the LSHTM HPC — step-by-step

This guide runs all three task groups on the LSHTM HPC (SLURM scheduler):
the **main simulation** (as a parallel array job), the **supplementary
analyses**, and the **real-data analysis**. Everything lives in the `hpc/`
folder; you edit one config file and submit four scripts.

The pipeline needs only `survival` and `MASS` (both ship with R). The
optional CRAN packages (`glmnet`, `ncvreg`, `gbm`, `ranger`) just
add extra comparator methods and are skipped automatically if absent.

---

## 0. Before you start

You need an LSHTM HPC account and access through the **Pryor** SSH gateway
(see https://hpcinfo.lshtm.ac.uk/pryor.html). Connect to the cluster login
node, then work from there. All commands below are run on the login node
unless a step says "this submits a job".

---

## 1. Put the code on the cluster

From your laptop (replace `USER`):

```bash
scp BayesDH_code_revised.zip USER@<lshtm-login-host>:~
```

Then on the cluster:

```bash
cd ~
unzip BayesDH_code_revised.zip -d BayesDH_code_revised   # or: unzip into ~ if it already nests
ls BayesDH_code_revised          # should show run_simulation.R, models.R, hpc/, ...
```

Make sure `$HOME/BayesDH_code_revised` contains the `.R` files and the
`hpc/` folder directly (adjust step 2 if your path differs).

---

## 2. One-time configuration

Edit `hpc/config.sh` and set at least:

- `BAYESDH_HOME` — the full path to the code (default `$HOME/BayesDH_code_revised`).
- `BAYESDH_EMAIL` — your `@lshtm.ac.uk` address (for job notifications).
- `BAYESDH_DATA_FILE` — leave as the bundled demo for now; change it in
  step 6 when you run the real analysis.

Confirm the module names are right for the cluster today:

```bash
module avail R
```

You should see an `R/...` module under the `gnu9` compiler tree. If the
version differs from `R/4.1.2`, update `BAYESDH_MOD_R` in `hpc/config.sh`
(and `BAYESDH_MOD_COMPILER` if the compiler module name changed).

---

## 3. Install the optional R packages (once)

Run this **on the login node** (it has internet; compute nodes may not):

```bash
cd "$HOME/BayesDH_code_revised"
source hpc/config.sh
module load "$BAYESDH_MOD_COMPILER"
module load "$BAYESDH_MOD_R"
mkdir -p "$R_LIBS_USER"
Rscript hpc/install_packages.R
```

The script installs `glmnet`, `ncvreg`, `gbm`, `ranger` into your
personal library (`$R_LIBS_USER`) and prints a summary. Any package that
won't build is simply skipped — the pipeline still runs without it.

(The heavy Bayesian back-ends `BhGLM`/`rstanarm` are **off by default**; the
built-in MCMC samplers are used instead. To try them:
`BAYESDH_INSTALL_STAN=1 Rscript hpc/install_packages.R`.)

Create the log directory once (SLURM needs it to exist before jobs start):

```bash
mkdir -p results/logs
```

### Optional 2-minute smoke test (login node)

Before queuing the big jobs, confirm everything loads and runs:

```bash
Rscript run_simulation.R quick        # ~1-2 min, writes sim_main.rds
```

If that finishes and writes `sim_main.rds`, you're ready.

---

## 4. Task group 1 — the main simulation (array job)

The simulation is split into independent tasks (one per design-cell ×
data-set). With the default replication (100 data sets at p=100, 50 at
p=1000) there are **600 tasks** (400 at p=100 + 200 at p=1000). Submit from
the project directory:

```bash
cd "$HOME/BayesDH_code_revised"
sbatch hpc/01_run_simulation.sh
```

This launches an array `1-600` with at most 20 tasks running at once
(`%20`, staying under the 40-job cluster limit). Each task writes
`results/sim_task_NNN.rds`.

**If you change the replication** (`BAYESDH_NDATA_P100` / `BAYESDH_NDATA_P1000`,
or edit `run_simulation.R`), recompute the task count and pass it on the
command line:

```bash
NT=$(BAYESDH_LIST=1 Rscript run_simulation.R)
sbatch --array=1-${NT}%20 hpc/01_run_simulation.sh
```

**Choosing the number of replicates.** The defaults (100 at p=100, 50 at
p=1000) are chosen so the Monte-Carlo standard error of each reported
figure — MCSE = sd/√R, where the tables already print the sd across the R
data sets — is small relative to the differences between methods. Raise
them (e.g. `BAYESDH_NDATA_P1000=100`) for tighter estimates; each extra
data set is just another independent array task, so it adds tasks rather
than lengthening any single task. The summary tables print the per-method
mean, sd, and MCSE so you can check the estimates are stable enough.

Monitor progress:

```bash
squeue -u $USER                 # queued / running tasks
sacct -j <jobid> --format=JobID,State,Elapsed,MaxRSS   # after it starts
ls results/ | wc -l             # how many task files are done
```

When **all** tasks have finished (nothing left in `squeue`), combine and
build the tables/figures:

```bash
sbatch hpc/04_combine_and_report.sh
```

This produces `sim_main.rds`, the summary tables (`tab_pred_*.csv`,
`tab_sel_*.csv`), the LaTeX bodies (`tbl*.tex`), and the figures
(`ELBO_conv_plot.*`, `VBDH_compare_plot*.*`) in the project directory.

*(You can also combine interactively without a job:
`Rscript hpc/combine_sim.R results && Rscript make_tables.R && Rscript make_figures.R`.)*

---

## 5. Task group 2 — supplementary analyses

A single job runs all four supplementary sections (weak-signal, τ
sensitivity, θ-prior sensitivity, and the CV-vs-Monte-Carlo selection
check):

```bash
sbatch hpc/02_run_supplementary.sh
```

Outputs (in the project directory): `supp_weak_summary.csv`,
`supp_tau.csv` + `supp_tau_FDR.pdf/png`, `supp_theta.csv` +
`supp_theta_FDR.pdf/png`, and `supp_selection_methodology.csv`.

---

## 6. Task group 3 — real-data analysis

Put your DLBCL cohort CSV in the project directory (one row per patient;
columns `id`, `survtime`, `status` with 1 = event, then one column per gene
from column 4). Point the config at it:

```bash
# in hpc/config.sh
export BAYESDH_DATA_FILE="chop.csv"     # or an absolute path to your file
```

If your columns are named differently, also edit `TIME_COL`, `STATUS_COL`,
`GENE_START_COL`, `KSCREEN` at the top of `run_realdata_screened.R`. Then:

```bash
sbatch hpc/03_run_realdata.sh
```

Outputs: `tab_dlbcl.csv` (CV C-index/AUC + selection-stability per method),
`real_stability.rds` (per-gene selection frequencies + stable sets),
`dlbcl_signature.csv` (full-cohort BayesDH signature), `real_scr_rows.rds`.

To leave the cohort as the bundled synthetic demo, skip the edit — the
default `BAYESDH_DATA_FILE` already points at
`example_data/synthetic_dlbcl_demo.csv`.

---

## 7. Collecting results

Everything lands in `$HOME/BayesDH_code_revised` (per-task simulation files
under `results/`). Copy them back to your laptop, e.g.:

```bash
# from your laptop
rsync -av USER@<lshtm-login-host>:~/BayesDH_code_revised/'{tab_*.csv,tbl*.tex,*.pdf,*.png,*.rds,supp_*}' ./results_from_hpc/
```

---

## 8. Resources and limits (already set in the job scripts)

| Job                | array | cpus | mem  | wall-time |
|--------------------|-------|------|------|-----------|
| simulation (task)  | 1-600%20 | 2 | 8 GB | 24 h     |
| supplementary      | –     | 4    | 8 GB | 48 h      |
| real data          | –     | 4    | 16 GB| 72 h      |
| combine + report   | –     | 1    | 4 GB | 30 min    |

The cluster's hard ceiling is 168 h (7 days) wall-time and 40 concurrent
jobs. If a `p=1000` simulation task ever hits the 24 h limit (very unlikely
with the built-in samplers), raise `--time` in `hpc/01_run_simulation.sh`,
or reduce `MCMC_ITER` / `N_DATASETS` in `run_simulation.R`.

---

## 9. Troubleshooting

- **Job fails immediately, empty log** — the `results/logs` directory
  didn't exist at submission. Run `mkdir -p results/logs` and resubmit.
- **`could not load R/4.1.2`** — the module version changed; run
  `module avail R` and update `BAYESDH_MOD_R` in `hpc/config.sh`.
- **A comparator is missing from the tables** — its package isn't in
  `$R_LIBS_USER`. Re-run step 3; check the install summary. The pipeline
  intentionally continues without it.
- **Re-running only failed array tasks** — SLURM's `sacct -j <jobid>` shows
  which task IDs failed; resubmit just those:
  `sbatch --array=7,12,33 hpc/01_run_simulation.sh`.
- **Check a specific task's log** — `results/logs/sim_<jobid>_<taskid>.err`.

---

## 10. What each file is

```
hpc/config.sh                 central config (modules, paths, email, data file)
hpc/install_packages.R        installs optional CRAN comparators to $R_LIBS_USER
hpc/01_run_simulation.sh      SLURM array job: main simulation (600 tasks by default)
hpc/02_run_supplementary.sh   SLURM job: supplementary analyses
hpc/03_run_realdata.sh        SLURM job: real-data analysis
hpc/04_combine_and_report.sh  SLURM job: merge array output + tables/figures
hpc/combine_sim.R             merges results/sim_task_*.rds -> sim_main.rds
```
