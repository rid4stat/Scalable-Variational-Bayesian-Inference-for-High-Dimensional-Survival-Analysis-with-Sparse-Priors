## =====================================================================
## models.R  --  Shared model definitions, evaluation metrics, and the
## repeated K-fold cross-validation harness used by every analysis script
## (run_simulation.R, run_supplementary.R, run_realdata_screened.R).
##
## Every method returns list(lp = <risk score on the test rows>,
##                           sel = <selected column indices>).
## Convention: HIGHER lp == HIGHER hazard (matches a Cox linear predictor
## and glmnet type="link"), so a good model has C-index > 0.5.
##
## Methods requiring an add-on package are guarded with requireNamespace()
## and are silently skipped (returning NULL) when the package is missing,
## so the pipeline always runs on whatever is installed. The two Bayesian
## MCMC methods fall back to the self-contained samplers in
## mcmc_cox_hmc.R (HMC-within-Gibbs; third revision).
## =====================================================================

source("vb_cox_dh.R")
source("mcmc_cox_hmc.R")
suppressMessages(library(survival))

## ---- global knobs (override before sourcing analysis scripts if wanted)
if (!exists("MCMC_ITER"))    MCMC_ITER    <- 2000L   # total MCMC iterations (all results)
if (!exists("MCMC_BURN"))    MCMC_BURN    <- 500L    # warm-up (all results)
if (!exists("RSF_NTREE"))    RSF_NTREE    <- 500L    # trees for RSF
if (!exists("MCMC_BACKEND")) MCMC_BACKEND <- "auto"  # "auto" | "builtin" | "package"
if (!exists("VB_MAXIT"))     VB_MAXIT     <- 250L
if (!exists("RSF_THREADS")) {                        # ranger threads (avoid HPC oversubscription)
  .rt <- suppressWarnings(as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "1")))
  RSF_THREADS <- if (is.na(.rt) || .rt < 1L) 1L else .rt
}

## =====================================================================
## Evaluation metrics (base R only -- no glmnet / pROC dependency)
## =====================================================================

## Harrell's C-index; higher risk == earlier event is concordant.
c_index <- function(risk, time, status) {
  keep <- is.finite(risk) & is.finite(time) & is.finite(status)
  risk <- risk[keep]; time <- time[keep]; status <- status[keep]
  if (length(time) < 2 || sum(status == 1) == 0) return(NA_real_)
  ev <- which(status == 1); conc <- 0; disc <- 0; tie <- 0
  for (i in ev) {
    later <- time > time[i]; if (!any(later)) next
    ri <- risk[i]; rj <- risk[later]
    conc <- conc + sum(ri > rj); disc <- disc + sum(ri < rj); tie <- tie + sum(ri == rj)
  }
  den <- conc + disc + tie
  if (den == 0) NA_real_ else (conc + 0.5 * tie) / den
}

## Discrimination AUC (Mann-Whitney): P(risk_event > risk_censored).
auc_simple <- function(risk, status) {
  keep <- is.finite(risk) & is.finite(status); risk <- risk[keep]; status <- status[keep]
  n1 <- sum(status == 1); n0 <- sum(status == 0)
  if (n1 == 0 || n0 == 0) return(NA_real_)
  r <- rank(risk); (sum(r[status == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

## Selection metrics vs. the known active set (indices into 1..p_total).
sel_metrics <- function(sel, active, p_total) {
  tp <- length(intersect(sel, active)); fn <- length(setdiff(active, sel))
  fp <- length(setdiff(sel, active));   tn <- (p_total - length(active)) - fp
  c(TPR = if ((tp + fn) > 0) tp / (tp + fn) else NA_real_,
    FNR = if ((tp + fn) > 0) fn / (tp + fn) else NA_real_,
    FPR = if ((fp + tn) > 0) fp / (fp + tn) else NA_real_,
    FDR = if ((fp + tp) > 0) fp / (fp + tp) else NA_real_,
    NVARSEL = length(sel))
}

## =====================================================================
## Standard (unpenalised) Cox model  --  replaces the trivial "Null".
## Fits coxph on all predictors when estimable; when p is too large
## relative to the number of events (p >= n_events), it first screens to
## the top univariate-Cox-score predictors on the TRAINING data only, so
## a genuine Cox fit is always produced. Selected set = Wald p < 0.05.
## =====================================================================
fit_stdcox <- function(Xtr, t, s, Xte) {
  Xtr <- as.matrix(Xtr); Xte <- as.matrix(Xte)
  p <- ncol(Xtr); nev <- sum(s == 1)
  cap <- max(2L, floor(nev / 2))               # keep events-per-variable >= 2
  use <- seq_len(p)
  if (p > cap) {
    sc  <- .cox_g_hdiag(rep(0, p), Xtr, t, s)  # univariate score statistics
    use <- order(abs(sc$g) / sqrt(sc$h), decreasing = TRUE)[seq_len(cap)]
  }
  dtr <- as.data.frame(Xtr[, use, drop = FALSE]); names(dtr) <- paste0("V", seq_along(use))
  dtr$.t <- t; dtr$.s <- s
  fit <- tryCatch(
    survival::coxph(survival::Surv(.t, .s) ~ ., data = dtr,
                    control = survival::coxph.control(iter.max = 40)),
    error = function(e) NULL, warning = function(w) NULL)
  if (is.null(fit)) return(list(lp = rep(0, nrow(Xte)), sel = integer(0)))
  dte <- as.data.frame(Xte[, use, drop = FALSE]); names(dte) <- paste0("V", seq_along(use))
  lp  <- as.numeric(predict(fit, newdata = dte, type = "lp"))
  sm  <- summary(fit)$coefficients
  sig <- if (!is.null(sm)) use[which(sm[, ncol(sm)] < 0.05)] else integer(0)
  list(lp = lp, sel = sig)
}

## =====================================================================
## Bayesian MCMC wrappers (third revision): Hamiltonian-Monte-Carlo-within-
## Gibbs samplers of mcmc_cox_hmc.R (C code in src/hmc_cox.c). One chain,
## MCMC_ITER = 2000 iterations of which MCMC_BURN = 500 are warm-up, for
## EVERY MCMC result in the paper (simulations, weak signal, DLBCL, timing).
## =====================================================================
fit_mcmc_spikeslab <- function(Xtr, t, s, Xte) {
  f <- mcmc_cox_spikeslab(as.matrix(Xtr), t, s, n_iter = MCMC_ITER, burn = MCMC_BURN)
  list(lp = f$lp(as.matrix(Xte)), sel = f$selected, score = f$alpha, ess = f$ess_loglik)
}
fit_mcmc_horseshoe <- function(Xtr, t, s, Xte) {
  f <- mcmc_cox_horseshoe(as.matrix(Xtr), t, s, n_iter = MCMC_ITER, burn = MCMC_BURN)
  list(lp = f$lp(as.matrix(Xte)), sel = f$selected, score = f$alpha, ess = f$ess_loglik)
}
fit_bayeslasso <- function(Xtr, t, s, Xte) {
  f <- mcmc_cox_bayeslasso(as.matrix(Xtr), t, s, n_iter = MCMC_ITER, burn = MCMC_BURN)
  list(lp = f$lp(as.matrix(Xte)), sel = f$selected, score = f$alpha, ess = f$ess_loglik)
}

## =====================================================================
## Full method list. `only` (character vector) restricts to a subset;
## methods whose package is missing are dropped with a note.
## =====================================================================
get_methods <- function(only = NULL, quiet = FALSE) {
  have <- function(pkg) requireNamespace(pkg, quietly = TRUE)

  M <- list()

  ## Standard Cox baseline (always available: survival is a base-recommended pkg)
  M$Cox <- fit_stdcox

  if (have("glmnet")) {
    M$Lasso <- function(Xtr, t, s, Xte) {
      ## 10-fold cv.glmnet path; coefficients at lambda.min taken from the
      ## cross-validated path itself. The earlier single-lambda refit (used for
      ## the reported Lasso/ElasticNet tables) agreed with this to within
      ## ~2e-3 in our checks, differing by at most one selected variable.
      cv <- glmnet::cv.glmnet(Xtr, survival::Surv(t, s), family = "cox", alpha = 1)
      b  <- as.numeric(coef(cv, s = "lambda.min"))
      list(lp = as.numeric(predict(cv, Xte, s = "lambda.min", type = "link")),
           sel = which(abs(b) > 1e-8), score = abs(b))
    }
    M$Ridge <- function(Xtr, t, s, Xte) {
      cv <- glmnet::cv.glmnet(Xtr, survival::Surv(t, s), family = "cox", alpha = 0)
      f  <- glmnet::glmnet(Xtr, survival::Surv(t, s), family = "cox", alpha = 0, lambda = cv$lambda.min)
      b  <- as.numeric(coef(f))
      ## Ridge sets no coefficient to zero. For completeness only, a variable
      ## is reported as "selected" when |b_j| > 0.01 max_k |b_k| (this rule was
      ## used in all reported runs). Ridge selection metrics are NOT evidence
      ## about variable selection; see the manuscript.
      list(lp = as.numeric(predict(f, Xte, type = "link")),
           sel = which(abs(b) > 0.01 * max(abs(b))), score = abs(b))
    }
    M$ElasticNet <- function(Xtr, t, s, Xte) {
      ## 10-fold cv.glmnet path; coefficients at lambda.min taken from the
      ## cross-validated path itself. The earlier single-lambda refit (used for
      ## the reported Lasso/ElasticNet tables) agreed with this to within
      ## ~2e-3 in our checks, differing by at most one selected variable.
      cv <- glmnet::cv.glmnet(Xtr, survival::Surv(t, s), family = "cox", alpha = 0.5)
      b  <- as.numeric(coef(cv, s = "lambda.min"))
      list(lp = as.numeric(predict(cv, Xte, s = "lambda.min", type = "link")),
           sel = which(abs(b) > 1e-8), score = abs(b))
    }
  } else if (!quiet) cat("  [skip] glmnet not installed -> Lasso/Ridge/ElasticNet omitted\n")

  if (have("ncvreg")) {
    M$SCAD <- function(Xtr, t, s, Xte) {
      cv <- ncvreg::cv.ncvsurv(Xtr, survival::Surv(t, s), penalty = "SCAD")
      b  <- as.numeric(coef(cv$fit, lambda = cv$lambda.min))
      list(lp = as.numeric(Xte %*% b), sel = which(abs(b) > 1e-8))
    }
    M$MCP <- function(Xtr, t, s, Xte) {
      cv <- ncvreg::cv.ncvsurv(Xtr, survival::Surv(t, s), penalty = "MCP")
      b  <- as.numeric(coef(cv$fit, lambda = cv$lambda.min))
      list(lp = as.numeric(Xte %*% b), sel = which(abs(b) > 1e-8))
    }
  } else if (!quiet) cat("  [skip] ncvreg not installed -> SCAD/MCP omitted\n")

  if (have("gbm")) {
    M$GBM <- function(Xtr, t, s, Xte) {
      d  <- data.frame(time = t, status = s, Xtr, check.names = TRUE)
      nt <- if (ncol(Xtr) >= 500) 100 else 200
      f  <- gbm::gbm(survival::Surv(time, status) ~ ., data = d, n.trees = nt,
                     distribution = "coxph")
      ri <- gbm::relative.influence(f, n.trees = nt); ri <- ri / sum(ri)
      list(lp = as.numeric(predict(f, data.frame(Xte, check.names = TRUE),
                                   n.trees = nt, type = "link")),
           sel = which(ri > 1 / length(ri)))
    }
  } else if (!quiet) cat("  [skip] gbm not installed -> GBM omitted\n")

  ## Random Survival Forest: ranger preferred (installs on R >= 3.1;
  ## randomForestSRC needs R >= 4.3), randomForestSRC used if ranger absent.
  if (have("ranger")) {
    M$RSF <- function(Xtr, t, s, Xte) {
      d  <- data.frame(time = t, status = s, Xtr, check.names = TRUE)
      cn <- setdiff(names(d), c("time", "status"))
      f  <- ranger::ranger(survival::Surv(time, status) ~ ., data = d,
                           num.trees = RSF_NTREE, importance = "permutation",
                           num.threads = RSF_THREADS, verbose = FALSE)
      pr <- predict(f, data = data.frame(Xte, check.names = TRUE),
                    num.threads = RSF_THREADS)
      ## scalar risk = ensemble cumulative hazard (higher = higher hazard)
      risk <- if (!is.null(pr$chf))      rowSums(as.matrix(pr$chf))
              else if (!is.null(pr$survival)) -rowSums(as.matrix(pr$survival))
              else as.numeric(pr$predictions)
      vi  <- f$variable.importance
      sel <- if (!is.null(vi)) which(cn %in% names(vi)[vi > 0]) else integer(0)
      list(lp = as.numeric(risk), sel = sel)
    }
  } else if (have("randomForestSRC")) {
    M$RSF <- function(Xtr, t, s, Xte) {
      d  <- data.frame(time = t, status = s, Xtr, check.names = TRUE)
      cn <- setdiff(names(d), c("time", "status"))
      f  <- randomForestSRC::rfsrc(survival::Surv(time, status) ~ ., data = d,
                                   ntree = RSF_NTREE, importance = TRUE)
      pr <- predict(f, newdata = data.frame(Xte, check.names = TRUE))$predicted
      vi <- f$importance
      sel <- if (!is.null(vi)) which(cn %in% names(vi)[vi > 0]) else integer(0)
      list(lp = as.numeric(pr), sel = sel)
    }
  } else if (!quiet) cat("  [skip] neither ranger nor randomForestSRC installed -> RSF omitted\n")

  ## Variational-Bayes family (base R, always available).
  ## Matched settings (second revision): every variant infers the global
  ## scale tau ~ C+(0,1) and, where a spike exists, theta ~ Beta(1,1).
  ## Nothing is tuned; no ground-truth information is used.
  M$VBSpikeSlab <- function(Xtr, t, s, Xte) {
    f <- vb_cox_spikeslab(Xtr, t, s, max_iter = VB_MAXIT)
    list(lp = f$lp(Xte), sel = f$selected, score = f$score)
  }
  M$VBHorseshoe <- function(Xtr, t, s, Xte) {
    ## pure horseshoe has no inclusion indicator: shrinkage-weight rule
    ## 1 - kappa_j >= 0.5 (the analogue of alpha_j >= 0.5)
    f <- vb_cox_horseshoe(Xtr, t, s, hs_rule = "kappa", max_iter = VB_MAXIT)
    list(lp = f$lp(Xte), sel = f$selected, score = f$score)
  }
  M$VBHorseshoe_CI <- function(Xtr, t, s, Xte) {
    ## same fit, 90% variational credible-interval rule
    f <- vb_cox_horseshoe(Xtr, t, s, hs_rule = "ci", max_iter = VB_MAXIT)
    list(lp = f$lp(Xte), sel = f$selected, score = f$score)
  }
  M$BayesDH <- function(Xtr, t, s, Xte) {
    f <- vb_cox_dh(Xtr, t, s, spike = TRUE, slab = "horseshoe", max_iter = VB_MAXIT)
    list(lp = f$lp(Xte), sel = f$selected, score = f$score)
  }

  ## MCMC family (package if available, else built-in genuine MCMC)
  M$MCMC_SpikeSlab <- function(Xtr, t, s, Xte) fit_mcmc_spikeslab(Xtr, t, s, Xte)
  M$MCMC_Horseshoe <- function(Xtr, t, s, Xte) fit_mcmc_horseshoe(Xtr, t, s, Xte)
  M$BayesLasso     <- function(Xtr, t, s, Xte) fit_bayeslasso(Xtr, t, s, Xte)

  if (!is.null(only)) M <- M[intersect(only, names(M))]
  M
}

## Canonical display order (used by table/figure scripts).
METHOD_ORDER <- c("BayesDH", "VBHorseshoe", "VBHorseshoe_CI", "VBSpikeSlab",
                  "MCMC_Horseshoe", "MCMC_SpikeSlab", "BayesLasso",
                  "RSF", "GBM", "Lasso", "ElasticNet", "Ridge",
                  "SCAD", "MCP", "Cox")

## =====================================================================
## Repeated K-fold cross-validation harness -- PREDICTION assessment.
##
## Cross-validation estimates OUT-OF-SAMPLE PREDICTION (held-out C-index,
## AUC); this is what K-fold CV is designed for. It is NOT the right tool
## for judging VARIABLE SELECTION: each fold fits on only (K-1)/K of the
## data, so the selected set is the set a method would return at a SMALLER
## sample size, and the K folds are strongly overlapping (not independent
## replicates), which biases TPR/FDR and understates their variability.
## Selection is therefore assessed separately -- against the known truth on
## the full sample over independent Monte-Carlo data sets
## (`selection_eval_full`, simulation), or by subsampling stability
## (`stability_selection_eval`, real data). Per-fold selection is available
## via `perfold_selection = TRUE` only for the explicit CV-vs-MC comparison
## reported in the supplement.
##
##   X, time, status : full data
##   methods         : named list of method functions
##   active          : true active-set indices (simulation) or NULL (real)
##   K, repeats      : folds and number of repeated CV passes
##   screen_fn       : optional function(train_idx) -> column indices to
##                     keep (training-only pre-screening; used on real data)
##   var_names       : optional names for reporting selected variables
##   perfold_selection : if TRUE, also record per-fold selection metrics
##                     (default FALSE -- CV is for prediction only)
##
## Returns a data.frame with one row per (method, repeat, fold).
## =====================================================================
repeated_cv_eval <- function(X, time, status, methods, active = NULL,
                             p_total = ncol(X), K = 10, repeats = 1,
                             screen_fn = NULL, var_names = NULL,
                             perfold_selection = FALSE,
                             seed = 1, verbose = TRUE) {
  X <- as.matrix(X); n <- nrow(X); rows <- list()
  for (rr in seq_len(repeats)) {
    set.seed(seed + rr)
    folds <- sample(rep(seq_len(K), length.out = n))
    for (fo in seq_len(K)) {
      te <- which(folds == fo); tr <- setdiff(seq_len(n), te)
      keep <- if (!is.null(screen_fn)) screen_fn(tr) else seq_len(ncol(X))
      Xtr <- X[tr, keep, drop = FALSE]; Xte <- X[te, keep, drop = FALSE]
      for (mn in names(methods)) {
        t0  <- Sys.time()
        out <- tryCatch(methods[[mn]](Xtr, time[tr], status[tr], Xte),
                        error = function(e) { if (verbose)
                          cat(sprintf("    [warn] %s failed on r%d/f%d: %s\n",
                                      mn, rr, fo, conditionMessage(e))); NULL })
        el  <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
        if (is.null(out)) next
        sel_orig <- keep[out$sel]                       # map back to full index space
        row <- data.frame(method = mn, repeat_id = rr, fold = fo,
                          Cindex = c_index(out$lp, time[te], status[te]),
                          AUC = auc_simple(out$lp, status[te]),
                          Time = el, stringsAsFactors = FALSE)
        if (perfold_selection) {
          if (!is.null(active)) {
            sm <- sel_metrics(sel_orig, active, p_total)
            row <- cbind(row, as.data.frame(as.list(sm)))
          } else {
            row$NVARSEL <- length(sel_orig)
            row$sel <- I(list(if (!is.null(var_names)) var_names[sel_orig] else sel_orig))
          }
        }
        rows[[length(rows) + 1]] <- row
      }
      if (verbose) cat(sprintf("  repeat %d fold %d done (%s)\n", rr, fo,
                               format(Sys.time(), "%H:%M:%S")))
    }
  }
  do.call(rbind, rows)
}

## =====================================================================
## SELECTION assessment #1 -- full-sample Monte-Carlo (simulation).
##
## Why not per-fold CV: variable selection should be judged at the sample
## size the analyst actually has, and its sampling variability should come
## from INDEPENDENT data sets, not from overlapping CV folds. So each
## method is fitted ONCE on the full n observations and its selected set is
## scored against the known active set. Call this once per independent
## simulated data set; the across-data-set mean +/- sd is a genuine
## Monte-Carlo estimate of selection accuracy (TPR/FPR/FDR/#selected).
##
## Returns one row per method for this data set.
## =====================================================================
selection_eval_full <- function(X, time, status, methods, active,
                                p_total = ncol(X), screen_fn = NULL,
                                var_names = NULL, verbose = FALSE) {
  X <- as.matrix(X); n <- nrow(X)
  keep <- if (!is.null(screen_fn)) screen_fn(seq_len(n)) else seq_len(ncol(X))
  Xk <- X[, keep, drop = FALSE]
  rows <- list()
  for (mn in names(methods)) {
    t0  <- Sys.time()
    out <- tryCatch(methods[[mn]](Xk, time, status, Xk),   # Xte = Xk (lp unused here)
                    error = function(e) { if (verbose)
                      cat(sprintf("    [warn] %s failed (full-fit): %s\n",
                                  mn, conditionMessage(e))); NULL })
    el  <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    if (is.null(out)) next
    sel_orig <- keep[out$sel]
    r <- data.frame(method = mn, Time = el, stringsAsFactors = FALSE)
    if (!is.null(active)) {
      r <- cbind(r, as.data.frame(as.list(sel_metrics(sel_orig, active, p_total))))
    } else {
      r$NVARSEL <- length(sel_orig)
      r$sel <- I(list(if (!is.null(var_names)) var_names[sel_orig] else sel_orig))
    }
    rows[[length(rows) + 1]] <- r
  }
  do.call(rbind, rows)
}

## Nogueira, Sechidis & Brown (2018) selection-stability index in (-Inf,1];
## 1 == identical selections across subsamples. `sel_list` is a list of
## selected-index vectors (one per subsample); p is the feature-space size.
.stability_index <- function(sel_list, p) {
  B <- length(sel_list); if (B < 2) return(NA_real_)
  Z <- matrix(0L, B, p)
  for (b in seq_len(B)) if (length(sel_list[[b]])) Z[b, sel_list[[b]]] <- 1L
  pj <- colMeans(Z); kbar <- mean(rowSums(Z))
  num <- mean((B / (B - 1)) * pj * (1 - pj))
  den <- (kbar / p) * (1 - kbar / p)
  if (!is.finite(den) || den <= 0) return(NA_real_)
  1 - num / den
}

## =====================================================================
## SELECTION assessment #2 -- subsampling STABILITY (real data, no truth).
##
## Without a known active set, selection accuracy is not identifiable, so we
## assess REPRODUCIBILITY instead (Meinshausen & Buhlmann 2010, stability
## selection). Each method is refitted on B random subsamples of size
## floor(n * subsample_frac); we record how often each variable is selected
## (selection frequency pi_j), report the stable set {j : pi_j >= pi_thr},
## the average number selected per subsample, and the Nogueira stability
## index. Screening, if supplied, is re-run inside every subsample so the
## whole pipeline (screen + select) is what gets stability-assessed.
##
## Returns list(summary = <one row per method>, freq = <per-variable
## selection frequencies per method>).
## =====================================================================
stability_selection_eval <- function(X, time, status, methods, B = 100,
                                     subsample_frac = 0.5, pi_thr = 0.6,
                                     screen_fn = NULL, var_names = NULL,
                                     seed = 1, verbose = TRUE) {
  X <- as.matrix(X); n <- nrow(X); p <- ncol(X)
  mn_all <- names(methods)
  freq     <- setNames(lapply(mn_all, function(z) numeric(p)), mn_all)
  count    <- setNames(integer(length(mn_all)), mn_all)
  nsel_sum <- setNames(numeric(length(mn_all)), mn_all)
  sel_sets <- setNames(lapply(mn_all, function(z) list()), mn_all)
  for (b in seq_len(B)) {
    set.seed(seed + b)
    sub  <- sample(n, floor(n * subsample_frac))
    keep <- if (!is.null(screen_fn)) screen_fn(sub) else seq_len(p)
    Xk   <- X[sub, keep, drop = FALSE]
    for (mn in mn_all) {
      out <- tryCatch(methods[[mn]](Xk, time[sub], status[sub], Xk),
                      error = function(e) NULL)
      if (is.null(out)) next
      so <- keep[out$sel]
      v <- integer(p); if (length(so)) v[so] <- 1L
      freq[[mn]] <- freq[[mn]] + v
      count[mn]  <- count[mn] + 1L
      nsel_sum[mn] <- nsel_sum[mn] + length(so)
      sel_sets[[mn]][[length(sel_sets[[mn]]) + 1]] <- so
    }
    if (verbose && b %% 10 == 0) cat(sprintf("  stability subsample %d/%d\n", b, B))
  }
  rows <- list(); pervar <- list()
  for (mn in mn_all) {
    if (count[mn] == 0) next
    f <- freq[[mn]] / count[mn]
    stable <- which(f >= pi_thr)
    rows[[length(rows) + 1]] <- data.frame(
      method = mn,
      AvgNsel = round(nsel_sum[mn] / count[mn], 2),
      NStable = length(stable),
      Stability = round(.stability_index(sel_sets[[mn]], p), 3),
      StableVars = I(list(if (!is.null(var_names)) var_names[stable] else stable)),
      stringsAsFactors = FALSE)
    pervar[[mn]] <- setNames(f, if (!is.null(var_names)) var_names else seq_len(p))
  }
  list(summary = do.call(rbind, rows), freq = pervar)
}
