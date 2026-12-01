## =====================================================================
## run_revision_mcmc_diag.R (third revision): convergence diagnostics of the
## three MCMC samplers AT THE BUDGET USED THROUGHOUT (2,000 iterations, 500
## warm-up). Two independent chains per fit on the first 10 data sets of each
## (p, scenario) cell at censoring-time rate 0.1: Gelman-Rubin R-hat and ESS
## of the log partial likelihood, median ESS of the true-signal coefficients,
## HMC acceptance rate, and agreement of the two chains' selected sets.
## =====================================================================
.libPaths(c("~/Rlib", .libPaths()))
suppressMessages({ library(MASS); library(coda); library(parallel) })
source("mcmc_cox_hmc.R")
OUT <- Sys.getenv("REV_OUT", "../out"); NCORE <- as.integer(Sys.getenv("REV_CORES", "2"))
generate_data <- function(n, p, scenario, rho = 0.7, sparsity, censor.rate, seed) {
  set.seed(seed)
  if (scenario == 1) X <- matrix(rnorm(n * p), n, p) else X <- MASS::mvrnorm(n, rep(0, p), toeplitz(rho^(0:(p - 1))))
  active <- sort(sample(p, floor(p * sparsity))); s <- length(active); beta <- numeric(p)
  beta[active] <- runif(s, 1, 2) * sample(c(-1, 1), s, TRUE)
  T <- rexp(n, exp(as.numeric(X %*% beta))); C <- rexp(n, censor.rate)
  list(X = X, time = pmin(T, C), status = as.integer(T <= C), active = active)
}
jobs <- expand.grid(dd = 1:10, sc = 1:2, p = c(100, 1000), type = 1:3)
one <- function(k) {
  p <- jobs$p[k]; sc <- jobs$sc[k]; dd <- jobs$dd[k]; ty <- jobs$type[k]
  d <- generate_data(300, p, sc, sparsity = if (p == 100) 0.1 else 0.02, censor.rate = 0.1,
                     seed = 1000 * sc + 100 * dd + 1 + p)
  ch <- lapply(1:2, function(c) .hmc_run(d$X, d$time, d$status, ty, 2000L, 500L,
                                         c(1e-3, 1, 1, 1, 1, 1), seed = 1000 * k + c))
  Ls <- mcmc.list(lapply(ch, function(o) mcmc(o$loglik[501:2000])))
  rhat <- gelman.diag(Ls, autoburnin = FALSE)$psrf[1, 1]
  sm <- lapply(ch, function(o) .mcmc_summary(o, if (ty == 1) "pip" else "ci"))
  Bt <- rbind(ch[[1]]$beta, ch[[2]]$beta)
  data.frame(p = p, sc = sc, dd = dd, method = c("MCMC_SpikeSlab", "MCMC_Horseshoe", "BayesLasso")[ty],
             Rhat = rhat, ESS_logL = sum(effectiveSize(Ls)),
             ESS_active = median(effectiveSize(mcmc(Bt[, d$active]))),
             accept = mean(sapply(sm, `[[`, "accept")),
             agree = length(intersect(sm[[1]]$selected, sm[[2]]$selected)) /
                     max(1, length(union(sm[[1]]$selected, sm[[2]]$selected))))
}
res <- mclapply(seq_len(nrow(jobs)), function(k) tryCatch(one(k), error = function(e) conditionMessage(e)),
                mc.cores = NCORE, mc.preschedule = FALSE)
saveRDS(res, file.path(OUT, "mcmc_diag.rds")); cat("diag done\n")
