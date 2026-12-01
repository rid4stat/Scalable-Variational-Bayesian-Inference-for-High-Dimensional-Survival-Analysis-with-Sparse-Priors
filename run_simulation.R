## =====================================================================
## run_simulation.R
##
## Full simulation study. Prediction and variable selection are assessed by
## the tool appropriate to each -- they are NOT the same question:
##
##   PREDICTION  -> repeated 10-fold cross-validation (held-out C-index,
##                  AUC). CV estimates out-of-sample prediction, which is
##                  what it is designed for.
##   SELECTION   -> a single FULL-SAMPLE fit of each method, scored against
##                  the known active set (TPR/FPR/FDR/#selected). Selection
##                  is judged at the real sample size, and its sampling
##                  variability comes from the N_DATASETS INDEPENDENT
##                  Monte-Carlo data sets -- not from overlapping CV folds,
##                  which fit on less data and are strongly correlated.
##
## Design grid: methods x p in {100,1000} x scenario in {1,2}
##              x censoring in {0.1,0.4}.
##   scenario 1 : independent predictors      (X ~ N(0, I))
##   scenario 2 : Toeplitz-correlated (rho=0.7) predictors
##
## Each of the N_DATASETS independent data sets yields one row per method
## (CV prediction metrics + full-sample selection metrics); the across-
## data-set mean +/- sd is the Monte-Carlo summary reported in the tables.
##
## No time budget, no checkpointing: the script simply runs to completion
## and writes sim_main.rds (+ sim_perfold.rds for the raw fold records).
##
## Run:  Rscript run_simulation.R
##       Rscript run_simulation.R quick     # fast smoke-test settings
## =====================================================================

suppressMessages({ library(survival); library(MASS) })

## ---- knobs (adjust for your machine; see README for guidance) --------
QUICK        <- any(commandArgs(trailingOnly = TRUE) == "quick")
N            <- 300L          # subjects per simulated data set
K_FOLDS      <- if (QUICK) 3L else 10L   # cross-validation folds (3 for smoke test)
MCMC_ITER    <- 2000L
MCMC_BURN    <- 500L
RSF_NTREE    <- if (QUICK) 200L  else 500L
VB_MAXIT     <- 250L

## Monte-Carlo replication (independent data sets) per design cell.
## Defaults follow standard simulation-study practice for method comparison
## (enough replicates that the Monte-Carlo SE, = sd/sqrt(R), is small
## relative to the between-method differences). Override without editing this
## file via the environment variables shown, e.g. BAYESDH_NDATA_P1000=100.
.envint <- function(name, default) {
  v <- suppressWarnings(as.integer(Sys.getenv(name, as.character(default))))
  if (is.na(v) || v < 1L) as.integer(default) else v
}
.ND_P100  <- .envint("BAYESDH_NDATA_P100",  100L)   # data sets at p=100
.ND_P1000 <- .envint("BAYESDH_NDATA_P1000",  50L)   # data sets at p=1000
.NREP     <- .envint("BAYESDH_NREPEATS",       1L)  # repeated-CV passes / data set
N_DATASETS <- function(p) if (QUICK) 1L else if (p == 100) .ND_P100 else .ND_P1000
## With large Monte-Carlo replication a single 10-fold pass per data set is
## enough (the MC replication supplies the variability); raise .NREP only if
## you also want to average out fold-partition noise within each data set.
N_REPEATS  <- function(p) if (QUICK) 1L else .NREP
## dimensions to sweep (quick mode: p=100 only, for a fast smoke test)
P_GRID       <- if (QUICK) c(100L) else c(100L, 1000L)

source("models.R")

## ---- data generator ---------------------------------------------------
generate_data <- function(n, p, scenario, rho = 0.7, sparsity,
                          censor.rate, signal = "strong", seed) {
  set.seed(seed)
  if (scenario == 1) {
    X <- matrix(rnorm(n * p), n, p)
  } else {
    Sigma <- toeplitz(rho^(0:(p - 1))); X <- MASS::mvrnorm(n, rep(0, p), Sigma)
  }
  colnames(X) <- paste0("X", seq_len(p))
  active <- sort(sample(p, floor(p * sparsity))); s <- length(active)
  beta <- numeric(p)
  beta[active] <- switch(signal,
                         strong = runif(s, 1, 2) * sample(c(-1, 1), s, TRUE),
                         weak   = 0.3 * sample(c(-1, 1), s, TRUE))
  T <- rexp(n, exp(as.numeric(X %*% beta))); C <- rexp(n, censor.rate)
  list(X = X, time = pmin(T, C), status = as.integer(T <= C), active = active, p = p)
}

## ---- run --------------------------------------------------------------
grid <- expand.grid(p = P_GRID, scenario = 1:2, censor = c(0.1, 0.4),
                    stringsAsFactors = FALSE)
methods <- get_methods()

## Flat task table: one row per (grid cell, Monte-Carlo data set). Used both
## for the serial run and for SLURM array jobs (one array task = one row).
task_tbl <- do.call(rbind, lapply(seq_len(nrow(grid)), function(gi)
  data.frame(cell = gi, dataset = seq_len(N_DATASETS(grid$p[gi])))))

## Run one (cell, data set): CV prediction + full-sample MC selection.
run_one <- function(gi, dd) {
  p <- grid$p[gi]; sc <- grid$scenario[gi]; cn <- grid$censor[gi]
  spar <- if (p == 100) 0.10 else 0.02; nr <- N_REPEATS(p)
  d <- generate_data(N, p, sc, sparsity = spar, censor.rate = cn,
                     seed = 1000 * sc + 100 * dd + round(cn * 10) + p)
  cvr <- repeated_cv_eval(d$X, d$time, d$status, methods, active = NULL,
                          p_total = p, K = K_FOLDS, repeats = nr,
                          perfold_selection = FALSE, seed = 7 * dd + p, verbose = FALSE)
  cvr$p <- p; cvr$scenario <- sc; cvr$censor <- cn; cvr$dataset <- dd
  pred <- aggregate(cbind(Cindex, AUC) ~ method, data = cvr,
                    FUN = function(x) mean(x, na.rm = TRUE), na.action = na.pass)
  selr <- selection_eval_full(d$X, d$time, d$status, methods, active = d$active, p_total = p)
  ag <- merge(pred, selr, by = "method")
  ag$rep <- dd; ag$p <- p; ag$scenario <- sc; ag$censor <- cn
  list(summary = ag, perfold = cvr)
}

## Output directory (SLURM array tasks write per-task files here).
OUTDIR <- Sys.getenv("BAYESDH_OUTDIR", ".")
if (!dir.exists(OUTDIR)) dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)

## Mode 1: just report how many array tasks the current config needs.
if (nzchar(Sys.getenv("BAYESDH_LIST"))) { cat(nrow(task_tbl), "\n"); quit(save = "no") }

## Mode 2: SLURM array task -- run exactly one (cell, data set).
TASK <- suppressWarnings(as.integer(Sys.getenv("BAYESDH_TASK", "0")))
if (!is.na(TASK) && TASK >= 1L) {
  if (TASK > nrow(task_tbl)) stop(sprintf("BAYESDH_TASK=%d exceeds %d tasks", TASK, nrow(task_tbl)))
  gi <- task_tbl$cell[TASK]; dd <- task_tbl$dataset[TASK]
  cat(sprintf("Array task %d/%d: cell %d (p=%d sc=%d cn=%.1f) data set %d\n",
              TASK, nrow(task_tbl), gi, grid$p[gi], grid$scenario[gi], grid$censor[gi], dd))
  r <- run_one(gi, dd)
  saveRDS(r$summary, file.path(OUTDIR, sprintf("sim_task_%03d.rds", TASK)))
  saveRDS(r$perfold, file.path(OUTDIR, sprintf("sim_perfold_task_%03d.rds", TASK)))
  cat(sprintf("Wrote %s\n", file.path(OUTDIR, sprintf("sim_task_%03d.rds", TASK))))
  quit(save = "no")
}

## Mode 3 (default): serial full run on one node.
cat(sprintf("Methods in this run: %s\n", paste(names(methods), collapse = ", ")))
cat(sprintf("Grid cells: %d | tasks: %d | QUICK=%s\n\n", nrow(grid), nrow(task_tbl), QUICK))
summ <- list(); perfold <- list()
for (ti in seq_len(nrow(task_tbl))) {
  r <- run_one(task_tbl$cell[ti], task_tbl$dataset[ti])
  summ[[ti]] <- r$summary; perfold[[ti]] <- r$perfold
  cat(sprintf("   task %d/%d (cell %d data set %d) done (%s)\n", ti, nrow(task_tbl),
              task_tbl$cell[ti], task_tbl$dataset[ti], format(Sys.time(), "%H:%M:%S")))
}

sim_main <- do.call(rbind, summ)
## column order compatible with the table / figure scripts
sim_main <- sim_main[, c("method", "rep", "p", "scenario", "censor",
                         "Time", "Cindex", "AUC", "TPR", "FNR", "FPR", "FDR", "NVARSEL")]
saveRDS(sim_main, file.path(OUTDIR, "sim_main.rds"))
saveRDS(do.call(rbind, perfold), file.path(OUTDIR, "sim_perfold.rds"))
cat(sprintf("\nDONE. Wrote sim_main.rds (%d rows) and sim_perfold.rds.\n", nrow(sim_main)))
