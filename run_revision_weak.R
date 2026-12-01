## =====================================================================
## run_revision_weak.R (second revision): weak-signal regime, ALL methods,
## R = 50 independent Monte-Carlo data sets (beta_j = +/-0.3, p = 100,
## s = 10, X ~ N(0, I), censoring-time rate 0.1). Prediction: one 10-fold
## CV pass per data set; selection: full-sample fit vs truth.
## Usage: Rscript run_revision_weak.R [ndata]
## =====================================================================
.libPaths(c("~/Rlib", .libPaths()))
suppressMessages({ library(survival); library(parallel) })
args <- commandArgs(trailingOnly = TRUE)
NDATA <- if (length(args)) as.integer(args[1]) else 50L
MCMC_ITER <- 2000L; MCMC_BURN <- 500L; RSF_NTREE <- 500L; VB_MAXIT <- 300L
RSF_THREADS <- 1L; MCMC_BACKEND <- "builtin"
source("models.R")
OUT <- Sys.getenv("REV_OUT", "../out"); NCORE <- as.integer(Sys.getenv("REV_CORES", "2"))
gen <- function(p, s, seed, cr = 0.1, n = 300) {
  set.seed(seed)
  X <- matrix(rnorm(n * p), n, p); colnames(X) <- paste0("X", seq_len(p))
  active <- sort(sample(p, s)); beta <- numeric(p)
  beta[active] <- 0.3 * sample(c(-1, 1), s, TRUE)
  T <- rexp(n, exp(as.numeric(X %*% beta))); C <- rexp(n, cr)
  list(X = X, time = pmin(T, C), status = as.integer(T <= C), active = active, p = p)
}
methods <- get_methods(quiet = TRUE)
one <- function(dd) {
  d <- gen(100, 10, 5000 + dd)
  cvr <- repeated_cv_eval(d$X, d$time, d$status, methods, K = 10, repeats = 1,
                          seed = dd, verbose = FALSE)
  pr <- aggregate(cbind(Cindex, AUC) ~ method, data = cvr, FUN = function(x) mean(x, na.rm = TRUE),
                  na.action = na.pass)
  sr <- selection_eval_full(d$X, d$time, d$status, methods, active = d$active, p_total = 100)
  m <- merge(pr, sr, by = "method"); m$dataset <- dd; m$cens <- 1 - mean(d$status); m
}
## per-data-set checkpointing (results survive interruption)
dir.create(file.path(OUT, "weak"), showWarnings = FALSE)
todo <- Filter(function(dd) !file.exists(file.path(OUT, "weak", sprintf("weak_%03d.rds", dd))), seq_len(NDATA))
invisible(mclapply(todo, function(dd) { r <- tryCatch(one(dd), error = function(e) conditionMessage(e))
  saveRDS(r, file.path(OUT, "weak", sprintf("weak_%03d.rds", dd))) }, mc.cores = NCORE, mc.preschedule = FALSE))
res <- lapply(list.files(file.path(OUT, "weak"), full.names = TRUE), readRDS)
saveRDS(res, file.path(OUT, "rev_weak.rds")); cat("weak done\n")
