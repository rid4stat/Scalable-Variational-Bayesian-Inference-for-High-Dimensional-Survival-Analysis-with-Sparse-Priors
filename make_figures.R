## =====================================================================
## make_figures.R  (base R graphics; no ggplot2/dplyr dependency)
##
## Fig 1  : surrogate-ELBO convergence of BayesDH across p x scenario.
## Figs 2-3: mean-error (1 - C-index) boxplots per method, by censoring.
## All figures written as PDF (+ PNG).
## =====================================================================

suppressMessages({ library(survival); library(MASS) })
source("vb_cox_dh.R")

## ---------- Fig 1: ELBO convergence ----------------------------------
gen <- function(p, scenario, seed = 1, sparsity) {
  set.seed(seed); n <- 300
  X <- if (scenario == 1) matrix(rnorm(n * p), n, p)
       else MASS::mvrnorm(n, rep(0, p), toeplitz(0.7^(0:(p - 1))))
  active <- sort(sample(p, floor(p * sparsity))); s <- length(active)
  beta <- numeric(p); beta[active] <- runif(s, 1, 2) * sample(c(-1, 1), s, TRUE)
  T <- rexp(n, exp(as.numeric(X %*% beta))); C <- rexp(n, 0.1)
  list(X = X, time = pmin(T, C), status = as.integer(T <= C))
}
cfgs <- list(c(100, 1), c(100, 2), c(1000, 1), c(1000, 2))
elbos <- lapply(cfgs, function(cfg) {
  p <- cfg[1]; sc <- cfg[2]; spar <- if (p == 100) 0.10 else 0.02
  d <- gen(p, sc, sparsity = spar)
  f <- vb_cox_dh(d$X, d$time, d$status, max_iter = 200)
  list(elbo = f$elbo, lab = sprintf("Scenario %d, p=%d", sc, p))
})
draw_elbo <- function() {
  op <- par(mfrow = c(2, 2), mar = c(4, 4.2, 2.5, 1)); on.exit(par(op))
  for (e in elbos)
    plot(seq_along(e$elbo), e$elbo, type = "l", lwd = 1.6, col = "#2c3e50",
         xlab = "Iteration", ylab = "Surrogate ELBO", main = e$lab)
}
pdf("ELBO_conv_plot.pdf", width = 8, height = 5.5); draw_elbo(); dev.off()
png("ELBO_conv_plot.png", width = 1100, height = 780, res = 130); draw_elbo(); dev.off()
cat("ELBO figure done. Monotone fraction per setting:\n")
for (e in elbos) cat(sprintf("  %-20s mono=%.3f (%d iters)\n",
    e$lab, mean(diff(e$elbo) >= -1e-6), length(e$elbo)))

## ---------- Figs 2-3: mean-error boxplots ----------------------------
d <- readRDS("sim_main.rds"); d$ME <- 1 - d$Cindex
ord <- c("BayesDH", "VBHorseshoe", "VBSpikeSlab", "MCMC_Horseshoe",
         "MCMC_SpikeSlab", "BayesLasso", "RSF", "GBM", "Lasso",
         "ElasticNet", "Ridge", "SCAD", "MCP", "Cox")
ord <- intersect(ord, unique(d$method))

mk <- function(cn, fname) {
  sub <- d[d$censor == cn, ]
  panels <- sort(unique(interaction(sub$scenario, sub$p, drop = TRUE)))
  draw <- function() {
    np <- length(unique(sub$p)) * length(unique(sub$scenario))
    op <- par(mfrow = c(ceiling(np / 2), 2), mar = c(4, 8, 2.5, 1)); on.exit(par(op))
    for (sc in sort(unique(sub$scenario))) for (pp in sort(unique(sub$p))) {
      cell <- sub[sub$scenario == sc & sub$p == pp, ]
      if (!nrow(cell)) next
      meth <- intersect(ord, unique(cell$method))
      meds <- sapply(meth, function(mn) median(cell$ME[cell$method == mn], na.rm = TRUE))
      meth <- meth[order(-meds)]         # worst at top; best (lowest ME) at bottom
      vals <- lapply(meth, function(mn) cell$ME[cell$method == mn])
      cols <- ifelse(meth == "BayesDH", "#d62728", "grey80")
      boxplot(vals, names = meth, horizontal = TRUE, las = 1, col = cols,
              outcex = 0.4, xlab = "Mean Error (1 - C-index)",
              main = sprintf("Scenario %d, p=%d", sc, pp), cex.axis = 0.8)
    }
  }
  pdf(fname, width = 8.5, height = 6); draw(); dev.off()
  png(sub("\\.pdf$", ".png", fname), width = 1150, height = 820, res = 120); draw(); dev.off()
}
mk(0.1, "VBDH_compare_plot1.pdf")
if (0.4 %in% d$censor) mk(0.4, "VBDH_compare_plot2.pdf")
cat("Mean-error figures done.\n")
