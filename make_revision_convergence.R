## Figure 1 (revised): monitored objective Ltilde(q) by iteration for the three
## variational variants, data set 1 of each p x scenario cell (censoring-time rate 0.1).
.libPaths(c("~/Rlib", .libPaths())); suppressMessages(library(MASS)); source("vb_cox_dh.R")
OUT <- Sys.getenv("REV_OUT", "../out")
generate_data <- function(n, p, scenario, rho = 0.7, sparsity, censor.rate, seed) {
  set.seed(seed)
  if (scenario == 1) X <- matrix(rnorm(n * p), n, p) else X <- MASS::mvrnorm(n, rep(0, p), toeplitz(rho^(0:(p - 1))))
  active <- sort(sample(p, floor(p * sparsity))); s <- length(active); beta <- numeric(p)
  beta[active] <- runif(s, 1, 2) * sample(c(-1, 1), s, TRUE)
  T <- rexp(n, exp(as.numeric(X %*% beta))); C <- rexp(n, censor.rate)
  list(X = X, time = pmin(T, C), status = as.integer(T <= C))
}
cfg <- list(c(100, 1), c(100, 2), c(1000, 1), c(1000, 2)); tr <- list()
for (cc in cfg) {
  p <- cc[1]; sc <- cc[2]
  d <- generate_data(300, p, sc, sparsity = if (p == 100) 0.1 else 0.02, censor.rate = 0.1,
                     seed = 1000 * sc + 100 * 1 + 1 + p)
  tr[[sprintf("p=%d, Scenario %d", p, sc)]] <- list(
    BayesDH = vb_cox_dh(d$X, d$time, d$status)$elbo,
    VBSpikeSlab = vb_cox_dh(d$X, d$time, d$status, slab = "gaussian")$elbo,
    VBHorseshoe = vb_cox_dh(d$X, d$time, d$status, spike = FALSE)$elbo)
}
saveRDS(tr, file.path(OUT, "rev_conv.rds"))
draw <- function() {
  op <- par(mfrow = c(2, 2), mar = c(4, 4.5, 2.5, 1)); cols <- c("#1b6ca8", "#d1495b", "#3d9970")
  for (nm in names(tr)) {
    z <- tr[[nm]]; yl <- range(unlist(lapply(z, function(v) v[-(1:min(2, length(v) - 1))])))
    plot(NA, xlim = c(1, max(lengths(z))), ylim = yl, xlab = "Iteration",
         ylab = expression(tilde(L)(q)), main = nm)
    for (i in seq_along(z)) lines(seq_along(z[[i]]), z[[i]], col = cols[i], lwd = 2)
    legend("bottomright", names(z), col = cols, lwd = 2, bty = "n", cex = 0.85)
  }
  par(op)
}
pdf(file.path(OUT, "ELBO_conv_plot.pdf"), width = 8, height = 6); draw(); dev.off()
cat("conv done\n")
