#!/bin/bash
# =====================================================================
# 02_run_supplementary.sh  --  supplementary analyses (single job).
#
# Runs all four sections: (A) weak-signal all-methods, (B) tau
# sensitivity + FDR plot, (C) theta-prior sensitivity + FDR plot,
# (D) per-fold-CV vs full-sample-MC selection check. Outputs (supp_*.csv,
# supp_*.rds, supp_*_FDR.pdf/png) are written into the project directory.
# =====================================================================
#SBATCH --job-name=bdh_supp
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8gb
#SBATCH --time=48:00:00
#SBATCH --output=results/logs/supp_%j.out
#SBATCH --error=results/logs/supp_%j.err

# SLURM copies this script to a spool dir, so $0-based paths do NOT point
# at the project. Anchor at the submission directory instead, and source
# the config with any Windows CRLF stripped on the fly (robust to endings).
cd "${SLURM_SUBMIT_DIR:-$(pwd)}" || { echo "cannot cd to submit dir"; exit 1; }
if [ ! -f hpc/config.sh ]; then echo "hpc/config.sh not found -- submit from the project root"; exit 1; fi
source <(tr -d '\r' < hpc/config.sh)
mkdir -p "$BAYESDH_RESULTS/logs"
bayesdh_load_env

date; hostname
Rscript run_supplementary.R          # add 'quick' after this for a fast smoke test
echo "Supplementary finished"; date
