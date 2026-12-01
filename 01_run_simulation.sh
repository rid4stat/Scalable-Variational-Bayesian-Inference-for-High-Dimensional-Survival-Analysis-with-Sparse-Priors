#!/bin/bash
# =====================================================================
# 01_run_simulation.sh  --  main simulation study as a SLURM ARRAY JOB.
#
# One array task = one (design cell x Monte-Carlo data set). With the
# default replication (100 data sets at p=100, 50 at p=1000) there are
# 600 tasks (p=100: 4 cells x 100 = 400; p=1000: 4 cells x 50 = 200).
# Each task writes results/sim_task_NNN.rds; combine them afterwards with
# hpc/combine_sim.R (step 4).
#
# The default --array below matches the default replication. If you change
# the replication (BAYESDH_NDATA_P100 / BAYESDH_NDATA_P1000, or edit
# run_simulation.R), recompute the count with
#     BAYESDH_LIST=1 Rscript run_simulation.R
# and submit with:  sbatch --array=1-<N>%20 hpc/01_run_simulation.sh
#
# %20 caps concurrency at 20 tasks (the cluster allows 40 jobs at once;
# raise to %40 if you are not running other jobs alongside this).
# =====================================================================
#SBATCH --job-name=bdh_sim
#SBATCH --array=1-600%20
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8gb
#SBATCH --time=24:00:00
#SBATCH --output=results/logs/sim_%A_%a.out
#SBATCH --error=results/logs/sim_%A_%a.err

# SLURM copies this script to a spool dir, so $0-based paths do NOT point
# at the project. Anchor at the submission directory instead, and source
# the config with any Windows CRLF stripped on the fly (robust to endings).
cd "${SLURM_SUBMIT_DIR:-$(pwd)}" || { echo "cannot cd to submit dir"; exit 1; }
if [ ! -f hpc/config.sh ]; then echo "hpc/config.sh not found -- submit from the project root"; exit 1; fi
source <(tr -d '\r' < hpc/config.sh)
mkdir -p "$BAYESDH_RESULTS/logs"
bayesdh_load_env

date; hostname
echo "Array task $SLURM_ARRAY_TASK_ID"

export BAYESDH_OUTDIR="$BAYESDH_RESULTS"
export BAYESDH_TASK="$SLURM_ARRAY_TASK_ID"
Rscript run_simulation.R

echo "Task $SLURM_ARRAY_TASK_ID finished"; date
