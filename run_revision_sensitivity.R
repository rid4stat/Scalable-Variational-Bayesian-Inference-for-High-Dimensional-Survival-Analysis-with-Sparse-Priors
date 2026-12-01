## =====================================================================
## run_revision_sensitivity.R (second revision): hyperparameter sensitivity
## for ALL THREE variational variants on an extended grid (beyond the
## previous boundaries). Reported as sensitivity only; nothing here is used
## to choose the settings of the main comparison.
##   (B) fixed tau in {0.01,...,100} (tau_mode = "fixed", theta ~ Beta(1,1));
##       the ELBO-maximising tau (a data-driven rule) is also recorded.
##   (C) theta prior b_theta in {1,...,1000} (a_theta = 1, tau inferred).
## R = 20 data sets per grid point, scenario 1, censoring-time rate 0.1.
## =====================================================================
.libPaths(c("~/Rlib", .libPaths()))
suppressMessages({ library(survival); library(parallel) })
source("vb_cox_dh.R")
OUT <- Sys.getenv("REV_OUT", "../out"); NCORE <- as.integer(Sys.getenv("REV_CORES", "2"))
RS <- 20L
gen <- function(p, s, seed, cr = 0.1, n = 300) {
  set.seed(seed)
  X <- matrix(rnorm(n * p), n, p); active <- sort(sample(p, s)); beta <- numeric(p)
  beta[active] <- runif(s, 1, 2) * sample(c(-1, 1), s, TRUE)
  T <- rexp(n, exp(as.numeric(X %*% beta))); C <- rexp(n, cr)
  list(X = X, time = pmin(T, C), status = as.integer(T <= C), active = active)
}
sm <- function(sel, act, p) { tp <- length(intersect(sel, act)); fp <- length(sel) - tp
  c(TPR = tp / length(act), FDR = if (length(sel)) fp / length(sel) else 0, NV = length(sel)) }
V <- list(BayesDH = list(spike = TRUE, slab = "horseshoe"),
          VBSpikeSlab = list(spike = TRUE, slab = "gaussian"),
          VBHorseshoe = list(spike = FALSE, slab = "horseshoe"))
taus <- c(0.01, 0.03, 0.1, 0.3, 1, 3, 10, 30, 100)
bths <- c(1, 3, 10, 30, 100, 300, 1000)
jobs <- expand.grid(p = c(100, 1000), dd = seq_len(RS))
one <- function(k) {
  p <- jobs$p[k]; dd <- jobs$dd[k]; s <- if (p == 100) 10 else 20
  d <- gen(p, s, 20000 + 37 * dd + p); out <- list()
  for (v in names(V)) {
    for (tt in taus) {
      f <- vb_cox_dh(d$X, d$time, d$status, spike = V[[v]]$spike, slab = V[[v]]$slab,
                     tau_mode = "fixed", tau = tt)
      sel <- if (v == "VBHorseshoe") f$sel_kappa else f$selected
      out[[length(out) + 1]] <- data.frame(study = "tau", p = p, dd = dd, method = v, value = tt,
        t(sm(sel, d$active, p)), ELBO = tail(f$elbo, 1))
    }
    if (V[[v]]$spike) for (bb in bths) {
      f <- vb_cox_dh(d$X, d$time, d$status, spike = TRUE, slab = V[[v]]$slab, a_theta = 1, b_theta = bb)
      out[[length(out) + 1]] <- data.frame(study = "btheta", p = p, dd = dd, method = v, value = bb,
        t(sm(f$selected, d$active, p)), ELBO = tail(f$elbo, 1))
    }
    f <- vb_cox_dh(d$X, d$time, d$status, spike = V[[v]]$spike, slab = V[[v]]$slab)
    sel <- if (v == "VBHorseshoe") f$sel_kappa else f$selected
    out[[length(out) + 1]] <- data.frame(study = "hier", p = p, dd = dd, method = v, value = NA,
        t(sm(sel, d$active, p)), ELBO = tail(f$elbo, 1))
  }
  do.call(rbind, out)
}
res <- mclapply(seq_len(nrow(jobs)), function(k) tryCatch(one(k), error = function(e) conditionMessage(e)),
                mc.cores = NCORE, mc.preschedule = FALSE)
saveRDS(res, file.path(OUT, "rev_sens.rds")); cat("sens done\n")
