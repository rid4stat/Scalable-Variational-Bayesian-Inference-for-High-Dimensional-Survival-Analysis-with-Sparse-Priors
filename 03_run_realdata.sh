#!/bin/bash
# =====================================================================
# 03_run_realdata.sh  --  DLBCL real-data analysis (single job).
#
# Prediction by repeated 10-fold CV with per-fold screening; variable
# selection by subsampling stability. Set the cohort file in
# hpc/config.sh (BAYESDH_DATA_FILE) -- it defaults to the bundled demo
# so this runs out of the box; point it at your DLBCL CSV
# (id, survtime, status, genes from column 4) for the real analysis.
#
# Outputs: tab_dlbcl.csv, real_scr_rows.rds, real_stability.rds,
#          dlbcl_signature.csv (in the project directory).
# =====================================================================
#SBATCH --job-name=bdh_real
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16gb
#SBATCH --time=72:00:00
#SBATCH --output=results/logs/real_%j.out
#SBATCH --error=results/logs/real_%j.err

# SLURM copies this script to a spool dir, so $0-based paths do NOT point
# at the project. Anchor at the submission directory instead, and source
# the config with any Windows CRLF stripped on the fly (robust to endings).
cd "${SLURM_SUBMIT_DIR:-$(pwd)}" || { echo "cannot cd to submit dir"; exit 1; }
if [ ! -f hpc/config.sh ]; then echo "hpc/config.sh not found -- submit from the project root"; exit 1; fi
source <(tr -d '\r' < hpc/config.sh)
mkdir -p "$BAYESDH_RESULTS/logs"
bayesdh_load_env

date; hostname
echo "Cohort file: $BAYESDH_DATA_FILE"
Rscript run_realdata_screened.R      # add 'quick' after this for a fast smoke test
echo "Real-data analysis finished"; date
