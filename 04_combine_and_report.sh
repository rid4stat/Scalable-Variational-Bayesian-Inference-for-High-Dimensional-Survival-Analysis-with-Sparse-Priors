#!/bin/bash
# =====================================================================
# 04_combine_and_report.sh  --  merge the simulation array outputs and
# build all tables and figures. Run AFTER the simulation array (step 1)
# has finished. Cheap and quick.
#
# Produces: sim_main.rds, sim_perfold.rds, sim_summary.rds,
#   tab_pred_*.csv, tab_sel_*.csv, tbl*.tex, ELBO_conv_plot.pdf/png,
#   VBDH_compare_plot*.pdf/png.
# =====================================================================
#SBATCH --job-name=bdh_report
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4gb
#SBATCH --time=00:30:00
#SBATCH --output=results/logs/report_%j.out
#SBATCH --error=results/logs/report_%j.err

# SLURM copies this script to a spool dir, so $0-based paths do NOT point
# at the project. Anchor at the submission directory instead, and source
# the config with any Windows CRLF stripped on the fly (robust to endings).
cd "${SLURM_SUBMIT_DIR:-$(pwd)}" || { echo "cannot cd to submit dir"; exit 1; }
if [ ! -f hpc/config.sh ]; then echo "hpc/config.sh not found -- submit from the project root"; exit 1; fi
source <(tr -d '\r' < hpc/config.sh)
mkdir -p "$BAYESDH_RESULTS/logs"
bayesdh_load_env

date; hostname
Rscript hpc/combine_sim.R "$BAYESDH_RESULTS"   # -> sim_main.rds in project root
Rscript make_tables.R
Rscript make_latex_tables.R
Rscript make_figures.R
echo "Reporting finished"; date
