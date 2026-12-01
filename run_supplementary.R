## NOTE (second revision): superseded by run_revision_weak.R and run_revision_sensitivity.R;
## kept for reference. tau is now on the standard-deviation scale.
## =====================================================================
## run_supplementary.R
##
## Supplementary analyses, with prediction and selection each assessed by
## the appropriate tool (see run_simulation.R header) and no time budget:
##
##   (A) Weak-signal regime (beta = 0.3): ALL methods. Prediction by
##       repeated 10-fold CV; selection by full-sample Monte-Carlo vs truth.
##   (B) tau sensitivity: expanded global-scale grid; FDR (full-sample MC)
##       plotted vs tau.
##   (C) theta-prior (a_theta, b_theta) sensitivity: expanded grid; FDR
##       (full-sample MC) plotted vs the prior.
##   (D) SELECTION-ASSESSMENT CHECK: side-by-side per-fold-CV vs full-sample
##       Monte-Carlo selection metrics, showing that CV (which refits on
##       (K-1)/K of the data across overlapping folds) is biased and
##       lower-variance for SELECTION and therefore reserved for PREDICTION.
##
## Plots use base R graphics (no ggplot2) and are written as PDF + PNG.
##
## Run:  Rscript run_supplementary.R
##       Rscript run_supplementary.R quick
## =====================================================================

suppressMessages({ library(survival) })
QUICK <- any(commandArgs(trailingOnly = TRUE) == "quick")

MCMC_ITER <- 2000L
MCMC_BURN <- 500L
RSF_NTREE <- if (QUICK) 100L else 300L
VB_MAXIT  <- 200L
source("models.R")

## ---- generator (independent predictors) ------------------------------
gen <- function(p, s, seed, cr = 0.1, sig = "strong", n = 300) {
  set.seed(seed)
  X <- matrix(rnorm(n * p), n, p); colnames(X) <- paste0("X", seq_len(p))
  active <- sort(sample(p, s)); beta <- numeric(p)
  beta[active] <- if (sig == "strong") runif(s, 1, 2) * sample(c(-1, 1), s, TRUE)
                  else 0.3 * sample(c(-1, 1), s, TRUE)
  T <- rexp(n, exp(as.numeric(X %*% beta))); C <- rexp(n, cr)
  list(X = X, time = pmin(T, C), status = as.integer(T <= C), active = active, p = p)
}

## BayesDH selection under (tau, a, b): FULL-SAMPLE fit scored vs truth,
## averaged over independent MC data sets (this is the correct selection
## assessment). C-index is a held-out (70/30) prediction reference.
bdh_metrics <- function(p, sparsity, tau, a = 1, b = 1, censor = 0.1,
                        n_sets = if (QUICK) 2L else 5L, seed0 = 1L) {
  s <- max(1L, floor(p * sparsity))
  agg <- matrix(NA_real_, n_sets, 4, dimnames = list(NULL, c("FDR", "TPR", "NV", "C")))
  for (dd in seq_len(n_sets)) {
    d <- gen(p, s, seed0 + dd + p, cr = censor)
    f <- vb_cox_dh(d$X, d$time, d$status, tau_mode = "fixed", tau = tau,
                   a_theta = a, b_theta = b, max_iter = VB_MAXIT)
    sm <- sel_metrics(f$selected, d$active, p)
    n <- length(d$time); set.seed(dd); vi <- sample(n, floor(0.3 * n)); ti <- setdiff(seq_len(n), vi)
    fp <- vb_cox_dh(d$X[ti, ], d$time[ti], d$status[ti], tau_mode = "fixed", tau = tau,
                    a_theta = a, b_theta = b, max_iter = VB_MAXIT)
    cc <- c_index(fp$lp(d$X[vi, ]), d$time[vi], d$status[vi])
    agg[dd, ] <- c(sm["FDR"], sm["TPR"], sm["NVARSEL"], cc)
  }
  colMeans(agg, na.rm = TRUE)
}

## =====================================================================
## (A) WEAK SIGNALS (beta = 0.3): prediction by CV, selection by MC
## =====================================================================
cat("=== (A) WEAK SIGNALS beta=0.3, p=100, ALL METHODS ===\n")
methods <- get_methods()
n_weak  <- if (QUICK) 2L else 5L
pred_rows <- list(); sel_rows <- list()
for (dd in seq_len(n_weak)) {
  d <- gen(100, 10, 5000 + dd, sig = "weak")
  cvr <- repeated_cv_eval(d$X, d$time, d$status, methods, active = NULL,
                          p_total = 100, K = 10, repeats = 1,
                          perfold_selection = FALSE, seed = dd, verbose = FALSE)
  pr <- aggregate(cbind(Cindex, AUC) ~ method, data = cvr,
                  FUN = function(x) mean(x, na.rm = TRUE), na.action = na.pass)
  pr$dataset <- dd; pred_rows[[dd]] <- pr
  sr <- selection_eval_full(d$X, d$time, d$status, methods, active = d$active, p_total = 100)
  sr$dataset <- dd; sel_rows[[dd]] <- sr
  cat(sprintf("  weak data set %d/%d done\n", dd, n_weak))
}
pred <- do.call(rbind, pred_rows); sel <- do.call(rbind, sel_rows)
predA <- aggregate(cbind(Cindex, AUC) ~ method, data = pred, FUN = function(x) round(mean(x, na.rm = TRUE), 3))
selA  <- aggregate(cbind(TPR, FDR, NVARSEL) ~ method, data = sel, FUN = function(x) round(mean(x, na.rm = TRUE), 3))
weak_summary <- merge(predA, selA, by = "method")
weak_summary <- weak_summary[order(match(weak_summary$method, METHOD_ORDER)), ]
print(weak_summary, row.names = FALSE)
saveRDS(list(pred = pred, sel = sel), "supp_weak.rds")
write.csv(weak_summary, "supp_weak_summary.csv", row.names = FALSE)

## =====================================================================
## (B) TAU SENSITIVITY (expanded grid) + FDR plot  (full-sample MC)
## =====================================================================
cat("\n=== (B) TAU SENSITIVITY (BayesDH; full-sample MC selection) ===\n")
taus <- if (QUICK) c(0.05, 0.5, 3) else c(0.01, 0.05, 0.1, 0.25, 0.5, 1, 2, 3, 5)
tau_rows <- list()
for (pp in c(100, 1000)) {
  sp <- if (pp == 100) 0.10 else 0.02
  for (tt in taus) {
    m <- bdh_metrics(pp, sp, tau = tt)
    tau_rows[[length(tau_rows) + 1]] <-
      data.frame(p = pp, tau = tt, FDR = m["FDR"], TPR = m["TPR"], NV = m["NV"], C = m["C"])
    cat(sprintf("  p=%4d tau=%5.2f  FDR=%.3f TPR=%.3f NV=%.1f C=%.3f\n",
                pp, tt, m["FDR"], m["TPR"], m["NV"], m["C"]))
  }
}
tau_df <- do.call(rbind, tau_rows); rownames(tau_df) <- NULL
saveRDS(tau_df, "supp_tau.rds"); write.csv(tau_df, "supp_tau.csv", row.names = FALSE)

plot_tau_fdr <- function() {
  d100 <- tau_df[tau_df$p == 100, ]; d1000 <- tau_df[tau_df$p == 1000, ]
  plot(d100$tau, d100$FDR, type = "b", pch = 19, log = "x", col = "#1f77b4",
       ylim = c(0, max(0.05, tau_df$FDR, na.rm = TRUE)),
       xlab = expression(tau ~ "(global scale, log axis)"),
       ylab = "False Discovery Rate (BayesDH, full-sample MC)",
       main = "FDR sensitivity to the global scale tau")
  lines(d1000$tau, d1000$FDR, type = "b", pch = 17, col = "#d62728")
  legend("topright", c("p = 100", "p = 1000"), col = c("#1f77b4", "#d62728"),
         pch = c(19, 17), lty = 1, bty = "n"); grid()
}
pdf("supp_tau_FDR.pdf", width = 7, height = 5); plot_tau_fdr(); dev.off()
png("supp_tau_FDR.png", width = 1000, height = 720, res = 140); plot_tau_fdr(); dev.off()
cat("  wrote supp_tau_FDR.pdf / .png\n")

## =====================================================================
## (C) THETA-PRIOR SENSITIVITY (expanded) + FDR plot  (full-sample MC)
## =====================================================================
cat("\n=== (C) THETA-PRIOR SENSITIVITY (BayesDH; full-sample MC, p=100) ===\n")
a_vals <- c(1, 2)
b_vals <- if (QUICK) c(1, 10, 50) else c(1, 2, 5, 10, 20, 50, 100)
theta_rows <- list()
for (a in a_vals) for (b in b_vals) {
  m <- bdh_metrics(100, 0.10, tau = 1, a = a, b = b)
  theta_rows[[length(theta_rows) + 1]] <-
    data.frame(a_theta = a, b_theta = b, FDR = m["FDR"], TPR = m["TPR"], NV = m["NV"], C = m["C"])
  cat(sprintf("  a=%d b=%3d  FDR=%.3f TPR=%.3f NV=%.1f\n", a, b, m["FDR"], m["TPR"], m["NV"]))
}
theta_df <- do.call(rbind, theta_rows); rownames(theta_df) <- NULL
saveRDS(theta_df, "supp_theta.rds"); write.csv(theta_df, "supp_theta.csv", row.names = FALSE)

plot_theta_fdr <- function() {
  cols <- c("#1f77b4", "#d62728"); ymax <- max(0.05, theta_df$FDR, na.rm = TRUE)
  plot(NA, xlim = range(b_vals), ylim = c(0, ymax), log = "x",
       xlab = expression(b[theta] ~ "(prior sparsity weight, log axis)"),
       ylab = "False Discovery Rate (BayesDH, full-sample MC)",
       main = expression("FDR sensitivity to the " * theta * "-prior (p = 100, " * tau * " = 1)"))
  for (i in seq_along(a_vals)) {
    sub <- theta_df[theta_df$a_theta == a_vals[i], ]
    lines(sub$b_theta, sub$FDR, type = "b", pch = 18 + i, col = cols[i])
  }
  legend("topright", paste0("a_theta = ", a_vals), col = cols[seq_along(a_vals)],
         pch = 18 + seq_along(a_vals), lty = 1, bty = "n"); grid()
}
pdf("supp_theta_FDR.pdf", width = 7, height = 5); plot_theta_fdr(); dev.off()
png("supp_theta_FDR.png", width = 1000, height = 720, res = 140); plot_theta_fdr(); dev.off()
cat("  wrote supp_theta_FDR.pdf / .png\n")

## =====================================================================
## (D) SELECTION-ASSESSMENT CHECK: per-fold CV vs full-sample MC
##
## For each independent data set we score selection two ways:
##   CV   : average of the per-fold selected sets (each fit on (K-1)/K of
##          the data) -- the quantity the old pipeline reported.
##   MC   : one full-sample fit scored against truth.
## We report each method's mean FDR/TPR/#sel under both, plus the across-
## data-set SD, to show CV selection is biased (smaller training n) and
## has understated variability. Hence CV is used for PREDICTION only.
## =====================================================================
cat("\n=== (D) SELECTION ASSESSMENT: per-fold CV vs full-sample MC (p=100) ===\n")
chk_methods <- get_methods(only = c("BayesDH", "VBSpikeSlab", "BayesLasso", "VBHorseshoe"))
n_chk <- if (QUICK) 2L else 5L
cv_by <- list(); mc_by <- list()
for (dd in seq_len(n_chk)) {
  d <- gen(100, 10, 8000 + dd, sig = "strong")
  cvr <- repeated_cv_eval(d$X, d$time, d$status, chk_methods, active = d$active,
                          p_total = 100, K = 10, repeats = 1,
                          perfold_selection = TRUE, seed = dd, verbose = FALSE)
  cvagg <- aggregate(cbind(TPR, FDR, NVARSEL) ~ method, data = cvr,
                     FUN = function(x) mean(x, na.rm = TRUE), na.action = na.pass)
  cvagg$dataset <- dd; cv_by[[dd]] <- cvagg
  mcr <- selection_eval_full(d$X, d$time, d$status, chk_methods, active = d$active, p_total = 100)
  mcr$dataset <- dd; mc_by[[dd]] <- mcr
}
cvall <- do.call(rbind, cv_by); mcall <- do.call(rbind, mc_by)
msd <- function(df, col) {
  a <- aggregate(df[[col]], list(method = df$method),
                 FUN = function(x) c(m = mean(x, na.rm = TRUE), s = sd(x, na.rm = TRUE)))
  data.frame(method = a$method, m = a$x[, "m"], s = a$x[, "s"])
}
cmp <- Reduce(function(a, b) merge(a, b, by = "method"), list(
  setNames(msd(cvall, "FDR"), c("method", "FDR_cv", "FDR_cv_sd")),
  setNames(msd(mcall, "FDR"), c("method", "FDR_mc", "FDR_mc_sd")),
  setNames(msd(cvall, "NVARSEL")[, c("method", "m")], c("method", "NV_cv")),
  setNames(msd(mcall, "NVARSEL")[, c("method", "m")], c("method", "NV_mc"))))
cmp <- cmp[order(match(cmp$method, METHOD_ORDER)), ]
numcols <- names(cmp)[vapply(cmp, is.numeric, logical(1))]
cmp[numcols] <- lapply(cmp[numcols], round, 3)
print(cmp, row.names = FALSE)
write.csv(cmp, "supp_selection_methodology.csv", row.names = FALSE)
cat("  wrote supp_selection_methodology.csv\n")
cat("  NOTE: CV fits on (K-1)/K of the data over overlapping folds; its\n",
    "  selection FDR/#sel differ from the full-sample MC values and its\n",
    "  across-data-set SD is understated. CV is therefore used for\n",
    "  PREDICTION; selection is judged by full-sample MC (simulation) or\n",
    "  subsampling stability (real data).\n", sep = "")

cat("\nSUPPLEMENTARY DONE.\n")
