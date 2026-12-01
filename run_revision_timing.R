## =====================================================================
## run_revision_timing.R (second revision): like-for-like runtime of all
## fourteen methods on ONE machine, one core per fit, full-sample fits on
## the first 10 data sets of each (p, scenario) cell at lambda_c = 0.1.
## Time includes internal tuning (cv.glmnet / cv.ncvsurv) and screening.
## =====================================================================
.libPaths(c("~/Rlib", .libPaths()))
suppressMessages({ library(survival); library(MASS); library(parallel) })
MCMC_ITER <- 2000L; MCMC_BURN <- 500L; RSF_NTREE <- 500L; VB_MAXIT <- 300L
RSF_THREADS <- 1L; MCMC_BACKEND <- "builtin"
source("models.R")
OUT <- Sys.getenv("REV_OUT", "../out"); NCORE <- as.integer(Sys.getenv("REV_CORES", "2"))
generate_data <- function(n, p, scenario, rho = 0.7, sparsity, censor.rate, seed) {
  set.seed(seed)
  if (scenario == 1) X <- matrix(rnorm(n * p), n, p) else X <- MASS::mvrnorm(n, rep(0, p), toeplitz(rho^(0:(p - 1))))
  colnames(X) <- paste0("X", seq_len(p))
  active <- sort(sample(p, floor(p * sparsity))); s <- length(active); beta <- numeric(p)
  beta[active] <- runif(s, 1, 2) * sample(c(-1, 1), s, TRUE)
  T <- rexp(n, exp(as.numeric(X %*% beta))); C <- rexp(n, censor.rate)
  list(X = X, time = pmin(T, C), status = as.integer(T <= C), active = active)
}
methods <- get_methods(quiet = TRUE); methods$VBHorseshoe_CI <- NULL
jobs <- expand.grid(dd = 1:10, sc = 1:2, p = c(100, 1000))
one <- function(k) {
  p <- jobs$p[k]; sc <- jobs$sc[k]; dd <- jobs$dd[k]
  d <- generate_data(300, p, sc, sparsity = if (p == 100) 0.1 else 0.02, censor.rate = 0.1,
                     seed = 1000 * sc + 100 * dd + 1 + p)
  r <- selection_eval_full(d$X, d$time, d$status, methods, active = d$active, p_total = p)
  r$p <- p; r$sc <- sc; r$dd <- dd; r
}
res <- mclapply(seq_len(nrow(jobs)), function(k) tryCatch(one(k), error = function(e) conditionMessage(e)),
                mc.cores = NCORE, mc.preschedule = FALSE)
saveRDS(res, file.path(OUT, "rev_timing.rds")); cat("timing done\n")
