## =====================================================================
## run_realdata_screened.R
##
## DLBCL survival analysis. PREDICTION is assessed by REPEATED 10-FOLD
## CROSS-VALIDATION with per-fold, TRAINING-ONLY univariate-Cox pre-
## screening to the top KSCREEN standardised genes (no leakage; the same
## screened set is given to every method for a fair comparison).
##
## VARIABLE SELECTION cannot be scored against a truth on real data, so it
## is assessed by SUBSAMPLING STABILITY (Meinshausen & Buhlmann 2010):
## each method is refitted on many 50% subsamples and we report each gene's
## selection frequency, the stable set (frequency >= STAB_PI), and the
## Nogueira selection-stability index. This is the truth-free analogue of
## the full-sample Monte-Carlo selection assessment used in the simulation.
##
## Every method in models.R is included: standard Cox, Lasso, Ridge,
## ElasticNet, SCAD, MCP, GBM, RSF, VB-SpikeSlab, VB-Horseshoe, BayesDH,
## and the two Bayesian MCMC models (spike-slab, horseshoe). BayesDH uses
## the internal-validation tau selector (vb_cox_dh_auto) on the real data.
##
## No time budget, no checkpointing.
##
## DATA: place your cohort as a CSV (default "chop.csv") in this folder,
## with one row per patient and columns:
##      <id> , survtime , status , gene_1 , gene_2 , ...
## i.e. survival time in column `TIME_COL`, event indicator (1=event) in
## `STATUS_COL`, and expression values from column `GENE_START_COL` on.
## Adjust the four settings below if your file differs.
##
## Run:  Rscript run_realdata_screened.R
##       Rscript run_realdata_screened.R quick
## =====================================================================

suppressMessages({ library(survival) })
QUICK <- any(commandArgs(trailingOnly = TRUE) == "quick")

## ---- data / analysis settings ---------------------------------------
DATA_FILE      <- Sys.getenv("BAYESDH_DATA_FILE", "chop.csv")  # cohort CSV (see header)
TIME_COL       <- "survtime"     # survival-time column name
STATUS_COL     <- "status"       # event-indicator column name (1 = event)
GENE_START_COL <- 4L             # first expression column (1-based)
KSCREEN        <- if (QUICK) 200L else 1000L   # genes kept after screening
K_FOLDS        <- if (QUICK) 3L else 10L
REPEATS        <- 1L             # increase for repeated 10-fold CV (e.g. 3)
STAB_B         <- if (QUICK) 20L else 100L     # subsamples for stability selection
STAB_FRAC      <- 0.5            # subsample fraction (Meinshausen-Buhlmann)
STAB_PI        <- 0.6            # stable-set inclusion-frequency threshold

MCMC_ITER <- 2000L
MCMC_BURN <- 500L
RSF_NTREE <- if (QUICK) 200L else 500L
VB_MAXIT  <- 300L
if (!exists("RSF_THREADS")) RSF_THREADS <- 1L
source("models.R")

if (!file.exists(DATA_FILE))
  stop(sprintf(paste0("Data file '%s' not found in %s.\n",
       "Put your DLBCL cohort CSV here (id, %s, %s, genes from col %d), ",
       "or edit DATA_FILE / TIME_COL / STATUS_COL / GENE_START_COL at the top."),
       DATA_FILE, getwd(), TIME_COL, STATUS_COL, GENE_START_COL))

d <- read.csv(DATA_FILE, check.names = FALSE)
stopifnot(TIME_COL %in% names(d), STATUS_COL %in% names(d))
time <- as.numeric(d[[TIME_COL]]); status <- as.integer(d[[STATUS_COL]])
time[time <= 0] <- min(time[time > 0], na.rm = TRUE) * 0.5
G <- scale(as.matrix(d[, GENE_START_COL:ncol(d)])); G[is.na(G)] <- 0
genes <- colnames(G); n <- nrow(G)
cat(sprintf("Loaded %s: n=%d patients, %d genes, %d events. Screen to top %d/fold.\n",
            DATA_FILE, n, ncol(G), sum(status == 1), KSCREEN))

## Per-fold, training-only univariate-Cox score screening -> column indices.
screen_fn <- function(tr) {
  sc <- .cox_g_hdiag(rep(0, ncol(G)), G[tr, , drop = FALSE], time[tr], status[tr])
  order(abs(sc$g) / sqrt(sc$h), decreasing = TRUE)[seq_len(min(KSCREEN, ncol(G)))]
}

## Methods. Second revision: every method uses its own default settings; the
## three variational variants use the matched hierarchy of vb_cox_dh.R
## (tau ~ C+(0,1), theta ~ Beta(1,1)); no tau grid / internal validation.
## Set BAYESDH_REAL_METHODS (comma separated) to restrict the run, e.g. to
## re-run only the variational family.
.only <- Sys.getenv("BAYESDH_REAL_METHODS", "")
methods <- get_methods(only = if (nzchar(.only)) strsplit(.only, ",")[[1]] else NULL)
cat(sprintf("Methods: %s\n\n", paste(names(methods), collapse = ", ")))

## ---- (1) PREDICTION: repeated K-fold CV (held-out C-index / AUC) -----
## CV is the right tool for prediction; on real data there is no ground
## truth, so selection is assessed separately by stability (below).
res <- repeated_cv_eval(G, time, status, methods, active = NULL,
                        p_total = ncol(G), K = K_FOLDS, repeats = REPEATS,
                        screen_fn = screen_fn, var_names = genes,
                        perfold_selection = FALSE,
                        seed = 2024, verbose = TRUE)
saveRDS(res, "real_scr_rows.rds")

fmt <- function(x) sprintf("%.3f (%.3f)", mean(x, na.rm = TRUE), sd(x, na.rm = TRUE))
methods_present <- intersect(METHOD_ORDER, unique(res$method))
predtab <- do.call(rbind, lapply(methods_present, function(mn) {
  sub <- res[res$method == mn, ]
  data.frame(method = mn, Cindex = fmt(sub$Cindex), AUC = fmt(sub$AUC),
             Time = round(mean(sub$Time, na.rm = TRUE), 2))
}))

## ---- (2) SELECTION: subsampling stability (no ground truth) ----------
## Meinshausen-Buhlmann stability selection: refit on STAB_B subsamples,
## record per-gene selection frequency, report the stable set and the
## Nogueira stability index. Screening is re-run inside each subsample.
cat("\nRunning stability selection (", STAB_B, " subsamples)...\n", sep = "")
stab <- stability_selection_eval(G, time, status, methods, B = STAB_B,
                                 subsample_frac = STAB_FRAC, pi_thr = STAB_PI,
                                 screen_fn = screen_fn, var_names = genes,
                                 seed = 2024, verbose = FALSE)
saveRDS(stab, "real_stability.rds")
sm <- stab$summary
sm <- sm[match(intersect(METHOD_ORDER, sm$method), sm$method), ]

## ---- combined summary table -----------------------------------------
tab <- merge(predtab, sm[, c("method", "AvgNsel", "NStable", "Stability")],
             by = "method")
tab <- tab[match(intersect(METHOD_ORDER, tab$method), tab$method), ]
write.csv(tab, "tab_dlbcl.csv", row.names = FALSE)
cat("\n=== DLBCL: CV prediction + selection stability (all methods) ===\n")
print(tab, row.names = FALSE)
cat("\nStable gene sets (selection frequency >=", STAB_PI, "across subsamples):\n")
for (mn in tab$method) {
  gv <- sm$StableVars[sm$method == mn][[1]]
  if (length(gv)) cat(sprintf("  %-15s %s\n", mn, paste(gv, collapse = ", ")))
}

## ---- full-cohort BayesDH signature (hypothesis-generating) -----------
cat("\n=== Full-cohort BayesDH signature (screened) ===\n")
top_full <- screen_fn(seq_len(n))
fit_full <- vb_cox_dh(G[, top_full, drop = FALSE], time, status, max_iter = VB_MAXIT)
sigidx <- fit_full$selected
if (length(sigidx) > 0) {
  sig <- data.frame(gene = genes[top_full][sigidx],
                    PIP = round(fit_full$alpha[sigidx], 3),
                    coef = round(fit_full$coef[sigidx], 3))
  sig <- sig[order(-sig$PIP), ]
  write.csv(sig, "dlbcl_signature.csv", row.names = FALSE)
  print(sig, row.names = FALSE)
} else cat("  (no genes passed the median-probability threshold on the full cohort)\n")

cat("\nREAL-DATA ANALYSIS DONE. Wrote real_scr_rows.rds, real_stability.rds,",
    "tab_dlbcl.csv, dlbcl_signature.csv\n")
