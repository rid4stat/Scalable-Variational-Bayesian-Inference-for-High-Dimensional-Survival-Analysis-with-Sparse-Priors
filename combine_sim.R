## =====================================================================
## combine_sim.R  --  merge the per-task simulation outputs written by the
## SLURM array job into the single sim_main.rds / sim_perfold.rds that the
## reporting scripts (make_tables.R, make_latex_tables.R, make_figures.R)
## expect in the project root.
##
## Usage:  Rscript hpc/combine_sim.R [results_dir]
##   results_dir defaults to $BAYESDH_RESULTS or ./results
## =====================================================================

args <- commandArgs(trailingOnly = TRUE)
resdir <- if (length(args) >= 1) args[1] else Sys.getenv("BAYESDH_RESULTS", unset = "results")

sumf <- list.files(resdir, pattern = "^sim_task_[0-9]+\\.rds$", full.names = TRUE)
pff  <- list.files(resdir, pattern = "^sim_perfold_task_[0-9]+\\.rds$", full.names = TRUE)

if (length(sumf) == 0)
  stop(sprintf("No sim_task_*.rds files found in '%s'. Did the array job run?", resdir))

sim_main <- do.call(rbind, lapply(sumf, readRDS))
sim_main <- sim_main[, c("method", "rep", "p", "scenario", "censor",
                         "Time", "Cindex", "AUC", "TPR", "FNR", "FPR", "FDR", "NVARSEL")]
saveRDS(sim_main, "sim_main.rds")
if (length(pff)) saveRDS(do.call(rbind, lapply(pff, readRDS)), "sim_perfold.rds")

cat(sprintf("Combined %d task file(s) from '%s'.\n", length(sumf), resdir))
cat(sprintf("Wrote sim_main.rds: %d rows, %d methods, cells: %s\n",
            nrow(sim_main), length(unique(sim_main$method)),
            paste(sort(unique(paste0("p", sim_main$p))), collapse = "/")))
expected <- length(sumf)
got <- nrow(unique(sim_main[, c("p", "scenario", "censor", "rep")]))
if (got < expected)
  cat(sprintf("NOTE: %d of %d task rows merged; check for failed array tasks.\n", got, expected))
