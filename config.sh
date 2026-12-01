#!/bin/bash
# =====================================================================
# config.sh  --  central configuration for the LSHTM HPC job scripts.
#
# Every job script does `source hpc/config.sh`. Edit the values below
# once; the job scripts and the guide pick them up automatically.
#
# LSHTM HPC facts this is built around (see hpcinfo.lshtm.ac.uk):
#   * scheduler is SLURM (sbatch / squeue / scancel / job arrays)
#   * R is an OpenHPC module that depends on the GNU compiler module,
#     so you must load gnu9 FIRST, then R
#   * max wall-time is 168h (7 days); you may run 40 jobs at once
# =====================================================================

# --- modules (run `module avail R` on the login node to confirm names) ---
# R appears under the gnu9 compiler tree, so load gnu9 first.
export BAYESDH_MOD_COMPILER="gnu9/9.4.0"
export BAYESDH_MOD_R="R/4.1.2"
# Optional: a threaded BLAS speeds the linear algebra (harmless if absent).
export BAYESDH_MOD_BLAS="openblas/0.3.7"

# --- personal R library (CRAN packages install here) ---
export R_LIBS_USER="$HOME/R/bayesdh-lib"

# --- project location on the cluster (edit to where you put the code) ---
export BAYESDH_HOME="$HOME/BayesDH_code_revised"

# --- where run outputs go ---
export BAYESDH_RESULTS="$BAYESDH_HOME/results"

# --- email for SLURM notifications (blank = no email) ---
export BAYESDH_EMAIL="firstname.lastname@lshtm.ac.uk"

# --- real-data cohort file (relative to BAYESDH_HOME, or absolute) ---
# Leave as the bundled demo to test the pipeline; point at your DLBCL CSV
# (id, survtime, status, genes from column 4) for the real analysis.
export BAYESDH_DATA_FILE="example_data/synthetic_dlbcl_demo.csv"

# --- load the modules and set the library path (used by every job) ---
bayesdh_load_env() {
  module load "$BAYESDH_MOD_COMPILER" 2>/dev/null || true
  module load "$BAYESDH_MOD_BLAS"     2>/dev/null || true
  module load "$BAYESDH_MOD_R"        || { echo "ERROR: could not load $BAYESDH_MOD_R"; exit 1; }
  mkdir -p "$R_LIBS_USER"
  export R_LIBS_USER
  # keep BLAS/OpenMP threads in step with the cores SLURM gave us
  export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
  export OPENBLAS_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
}
