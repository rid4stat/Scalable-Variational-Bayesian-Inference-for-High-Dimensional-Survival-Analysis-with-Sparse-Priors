## =====================================================================
## run_revision_mcmc.R (third revision): re-runs the three MCMC baselines
## (HMC-within-Gibbs samplers of mcmc_cox_hmc.R; one chain, 2,000 iterations,
## 500 warm-up) on the SAME Monte-Carlo data sets and the SAME 10-fold
## partitions as run_revision_vb.R.
## Per data set: full-sample selection (TPR, FPR, FDR, FNR, #sel), runtime,
## ESS of the log partial likelihood and HMC acceptance rate; one 10-fold CV
## pass (C-index, AUC_delta). Results are checkpointed per data set.
## Usage: Rscript run_revision_mcmc.R <p> <scenario> <censor_rate> [ndata] [signal]
## =====================================================================
.libPaths(c("~/Rlib", .libPaths()))
suppressMessages({ library(survival); library(MASS); library(parallel) })
source("mcmc_cox_hmc.R")
args <- commandArgs(trailingOnly = TRUE)
P <- as.integer(args[1]); SC <- as.integer(args[2]); CR <- as.numeric(args[3])
NDATA <- if (length(args) >= 4) as.integer(args[4]) else if (P == 100) 100L else 50L
SIGNAL <- if (length(args) >= 5) args[5] else "strong"
OUT <- Sys.getenv("REV_OUT", "../out"); NCORE <- as.integer(Sys.getenv("REV_CORES", "2"))
K_FOLDS <- 10L; N <- 300L
tag <- sprintf("%s_p%d_sc%d_cr%.1f", SIGNAL, P, SC, CR)
CK <- file.path(OUT, "mcmc_ck", tag); dir.create(CK, showWarnings = FALSE, recursive = TRUE)

generate_data <- function(n, p, scenario, rho = 0.7, sparsity, censor.rate, signal = "strong", seed) {
  set.seed(seed)
  if (scenario == 1) X <- matrix(rnorm(n * p), n, p)
  else { Sigma <- toeplitz(rho^(0:(p - 1))); X <- MASS::mvrnorm(n, rep(0, p), Sigma) }
  colnames(X) <- paste0("X", seq_len(p))
  active <- sort(sample(p, floor(p * sparsity))); s <- length(active); beta <- numeric(p)
  beta[active] <- switch(signal, strong = runif(s, 1, 2) * sample(c(-1, 1), s, TRUE),
                         weak = 0.3 * sample(c(-1, 1), s, TRUE))
  T <- rexp(n, exp(as.numeric(X %*% beta))); C <- rexp(n, censor.rate)
  list(X = X, time = pmin(T, C), status = as.integer(T <= C), active = active, p = p)
}
c_index <- function(risk, time, status) {
  ev <- which(status == 1); conc <- disc <- tie <- 0
  for (i in ev) { later <- time > time[i]; if (!any(later)) next
    conc <- conc + sum(risk[i] > risk[later]); disc <- disc + sum(risk[i] < risk[later])
    tie <- tie + sum(risk[i] == risk[later]) }
  den <- conc + disc + tie; if (den == 0) NA_real_ else (conc + 0.5 * tie) / den
}
auc_event <- function(risk, status) {
  n1 <- sum(status == 1); n0 <- sum(status == 0); if (!n1 || !n0) return(NA_real_)
  r <- rank(risk); (sum(r[status == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
sel_metrics <- function(sel, active, p) {
  tp <- length(intersect(sel, active)); fn <- length(active) - tp; fp <- length(sel) - tp
  c(TPR = tp / length(active), FNR = fn / length(active), FPR = fp / (p - length(active)),
    FDR = if (length(sel)) fp / length(sel) else 0, NVARSEL = length(sel))
}
M <- list(MCMC_SpikeSlab = mcmc_cox_spikeslab, MCMC_Horseshoe = mcmc_cox_horseshoe,
          BayesLasso = mcmc_cox_bayeslasso)
run_one <- function(dd) {
  sp <- if (P == 100) 0.10 else 0.02
  seed <- if (SIGNAL == "strong") 1000 * SC + 100 * dd + round(CR * 10) + P else 5000 + dd
  d <- generate_data(N, P, SC, sparsity = sp, censor.rate = CR, signal = SIGNAL, seed = seed)
  sel <- list()
  for (mn in names(M)) {
    set.seed(100000 + dd)
    t0 <- proc.time()[3]; f <- M[[mn]](d$X, d$time, d$status); el <- proc.time()[3] - t0
    sel[[mn]] <- data.frame(method = mn, t(sel_metrics(f$selected, d$active, P)), Time = el,
                            ESS = f$ess_loglik, accept = f$accept)
  }
  set.seed(7 * dd + P)                                        # same folds as run_revision_vb.R
  folds <- sample(rep(seq_len(K_FOLDS), length.out = N)); pred <- list()
  for (fo in seq_len(K_FOLDS)) {
    te <- which(folds == fo); tr <- setdiff(seq_len(N), te)
    for (mn in names(M)) {
      set.seed(200000 + 100 * dd + fo)
      f <- M[[mn]](d$X[tr, ], d$time[tr], d$status[tr]); lp <- f$lp(d$X[te, ])
      pred[[length(pred) + 1]] <- data.frame(method = mn, fold = fo,
        Cindex = c_index(lp, d$time[te], d$status[te]), AUC = auc_event(lp, d$status[te]))
    }
  }
  pred <- do.call(rbind, pred)
  list(dataset = dd, sel = do.call(rbind, sel),
       pred = aggregate(cbind(Cindex, AUC) ~ method, data = pred, FUN = mean))
}
todo <- Filter(function(dd) !file.exists(file.path(CK, sprintf("%03d.rds", dd))), seq_len(NDATA))
invisible(mclapply(todo, function(dd) { r <- tryCatch(run_one(dd), error = function(e) conditionMessage(e))
  saveRDS(r, file.path(CK, sprintf("%03d.rds", dd))) }, mc.cores = NCORE, mc.preschedule = FALSE))
res <- lapply(sort(list.files(CK, full.names = TRUE)), readRDS)
saveRDS(res, file.path(OUT, sprintf("mcmc_%s.rds", tag))); cat("done", tag, "\n")
