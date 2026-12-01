## =====================================================================
## run_revision_vb.R  (second revision)
##
## Re-runs the variational family under MATCHED settings on the SAME
## Monte-Carlo data sets as run_simulation.R (identical generator and
## seeds), and computes threshold-free selection summaries.
##
## Matched settings (no ground-truth information is used anywhere):
##   all three VB variants:  tau ~ C+(0,1) inferred (tau_mode = "hier"),
##   spike variants:         theta ~ Beta(1,1) inferred (q(theta) Beta),
##   VB-Horseshoe:           two pre-specified rules, kappa (1-kappa>=0.5)
##                           and 90% credible interval, both reported.
##
## Per data set we record
##   * full-sample selection (TPR, FPR, FDR, FNR, #sel) and runtime,
##   * one 10-fold CV pass: held-out C-index and event-indicator AUC,
##   * ranking scores for precision-recall analysis: VB family, and the
##     penalised paths (Lasso / ElasticNet entry order, SCAD / MCP entry
##     order, Ridge |beta| at lambda.min),
##   * convergence diagnostics (iterations, fraction of monotone steps),
##   * the realised censoring proportion.
##
## Usage:  Rscript run_revision_vb.R <p> <scenario> <censor_rate> [ndata]
## =====================================================================
.libPaths(c("~/Rlib", .libPaths()))
suppressMessages({ library(survival); library(MASS); library(parallel) })
source("vb_cox_dh.R")
args <- commandArgs(trailingOnly = TRUE)
P <- as.integer(args[1]); SC <- as.integer(args[2]); CR <- as.numeric(args[3])
NDATA <- if (length(args) >= 4) as.integer(args[4]) else if (P == 100) 100L else 50L
SIGNAL <- if (length(args) >= 5) args[5] else "strong"
OUT <- Sys.getenv("REV_OUT", "../out")
NCORE <- as.integer(Sys.getenv("REV_CORES", "2"))
K_FOLDS <- 10L; N <- 300L
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

## identical generator to run_simulation.R
generate_data <- function(n, p, scenario, rho = 0.7, sparsity,
                          censor.rate, signal = "strong", seed) {
  set.seed(seed)
  if (scenario == 1) X <- matrix(rnorm(n * p), n, p)
  else { Sigma <- toeplitz(rho^(0:(p - 1))); X <- MASS::mvrnorm(n, rep(0, p), Sigma) }
  colnames(X) <- paste0("X", seq_len(p))
  active <- sort(sample(p, floor(p * sparsity))); s <- length(active)
  beta <- numeric(p)
  beta[active] <- switch(signal,
                         strong = runif(s, 1, 2) * sample(c(-1, 1), s, TRUE),
                         weak   = 0.3 * sample(c(-1, 1), s, TRUE))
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
## threshold-free summaries from a ranking score (higher = more likely active)
rank_summ <- function(score, active, p) {
  o <- order(score, decreasing = TRUE); hit <- o %in% active
  ctp <- cumsum(hit); k <- seq_along(o); s <- length(active)
  ap <- sum((ctp / k)[hit]) / s                       # average precision
  fdr_at <- function(t) { kk <- which(ctp >= ceiling(t * s))[1]; (kk - ctp[kk]) / kk }
  c(AP = ap, FDR_TPR90 = fdr_at(0.9), FDR_TPR100 = fdr_at(1.0),
    TPR_at_s = ctp[s] / s)                             # TPR = precision at |S| = s
}
## entry order along a regularisation path (larger = enters earlier)
entry_score <- function(B) {                           # B: p x nlambda
  e <- apply(B != 0, 1, function(z) { w <- which(z); if (length(w)) w[1] else Inf })
  -e + 1e-9 * abs(B[, ncol(B)])
}

VB <- list(
  BayesDH     = function(X, t, s) vb_cox_dh(X, t, s, spike = TRUE,  slab = "horseshoe"),
  VBSpikeSlab = function(X, t, s) vb_cox_dh(X, t, s, spike = TRUE,  slab = "gaussian"),
  VBHorseshoe = function(X, t, s) vb_cox_dh(X, t, s, spike = FALSE, slab = "horseshoe"))

run_one <- function(dd) {
  sp <- if (P == 100) 0.10 else 0.02
  seed <- if (SIGNAL == "strong") 1000 * SC + 100 * dd + round(CR * 10) + P else 5000 + dd
  d <- generate_data(N, P, SC, sparsity = sp, censor.rate = CR, signal = SIGNAL, seed = seed)
  rows <- list(); ranks <- list(); conv <- list()
  ## ---- full-sample selection ------------------------------------------
  for (mn in names(VB)) {
    t0 <- proc.time()[3]; f <- VB[[mn]](d$X, d$time, d$status); el <- proc.time()[3] - t0
    conv[[mn]] <- data.frame(method = mn, iters = f$iters, mono = mean(f$monotone),
                             Time = el, tau2 = f$tau2_mean, Etheta = f$Etheta)
    if (mn == "VBHorseshoe") {
      rows[["VBHorseshoe_kappa"]] <- c(sel_metrics(f$sel_kappa, d$active, P), Time = el)
      rows[["VBHorseshoe_ci"]]    <- c(sel_metrics(f$sel_ci,    d$active, P), Time = el)
    } else rows[[mn]] <- c(sel_metrics(f$selected, d$active, P), Time = el)
    ranks[[mn]] <- rank_summ(f$score, d$active, P)
  }
  ## ---- penalised paths for ranking only (selection rows: original runs)
  if (requireNamespace("glmnet", quietly = TRUE)) {
    y <- survival::Surv(d$time, d$status)
    for (a in c(1, 0.5)) {
      fit <- glmnet::glmnet(d$X, y, family = "cox", alpha = a)
      ranks[[if (a == 1) "Lasso" else "ElasticNet"]] <-
        rank_summ(entry_score(as.matrix(fit$beta)), d$active, P)
    }
    cvr <- glmnet::cv.glmnet(d$X, y, family = "cox", alpha = 0)
    br <- as.numeric(coef(cvr, s = "lambda.min"))
    ranks[["Ridge"]] <- rank_summ(abs(br), d$active, P)
  }
  if (requireNamespace("ncvreg", quietly = TRUE)) {
    y <- survival::Surv(d$time, d$status)
    for (pen in c("SCAD", "MCP")) {
      fit <- suppressWarnings(ncvreg::ncvsurv(d$X, y, penalty = pen))
      ranks[[pen]] <- rank_summ(entry_score(as.matrix(fit$beta)), d$active, P)
    }
  }
  ## ---- one 10-fold CV pass (prediction) ----------------------------------
  set.seed(7 * dd + P)
  folds <- sample(rep(seq_len(K_FOLDS), length.out = N)); pred <- list()
  for (fo in seq_len(K_FOLDS)) {
    te <- which(folds == fo); tr <- setdiff(seq_len(N), te)
    for (mn in names(VB)) {
      f <- VB[[mn]](d$X[tr, ], d$time[tr], d$status[tr]); lp <- f$lp(d$X[te, ])
      pred[[length(pred) + 1]] <- data.frame(method = mn, fold = fo,
        Cindex = c_index(lp, d$time[te], d$status[te]), AUC = auc_event(lp, d$status[te]))
    }
  }
  pred <- do.call(rbind, pred)
  pa <- aggregate(cbind(Cindex, AUC) ~ method, data = pred, FUN = mean)
  sel <- do.call(rbind, lapply(names(rows), function(z) data.frame(method = z, t(rows[[z]]))))
  rk  <- do.call(rbind, lapply(names(ranks), function(z) data.frame(method = z, t(ranks[[z]]))))
  list(dataset = dd, cens = 1 - mean(d$status), sel = sel, rank = rk, pred = pa,
       conv = do.call(rbind, conv))
}

tag <- sprintf("%s_p%d_sc%d_cr%.1f", SIGNAL, P, SC, CR)
res <- mclapply(seq_len(NDATA), function(dd) tryCatch(run_one(dd), error = function(e) conditionMessage(e)),
                mc.cores = NCORE, mc.preschedule = FALSE)
saveRDS(res, file.path(OUT, sprintf("rev_%s.rds", tag)))
cat("done", tag, "\n")
