## =====================================================================
## mcmc_cox_hmc.R -- MCMC baselines for the Cox model (third revision).
##
## Hamiltonian-Monte-Carlo-within-Gibbs samplers (C code in src/hmc_cox.c):
## the coefficient vector is updated jointly by an HMC transition with a
## diagonal mass matrix (curvature + prior precision; step size tuned by
## dual averaging during warm-up only), and the prior scale parameters by
## exact Gibbs draws. These replace the elliptical-slice samplers of the
## previous version, which mixed poorly at p = 1000.
##
##   mcmc_cox_spikeslab()  continuous spike-and-slab (SSVS): v0 = 1e-3,
##                         v1 = 1, theta ~ Beta(1, 1); select PIP >= 0.5
##   mcmc_cox_horseshoe()  horseshoe, tau, lambda_j ~ C+(0, 1);
##                         select if the central 90% interval excludes 0
##   mcmc_cox_bayeslasso() Bayesian Lasso (Park & Casella), lambda^2 ~ Ga(1,1);
##                         same 90% interval rule
##
## Budget used for EVERY MCMC result in the paper: one chain, 2,000
## iterations of which 500 are warm-up (MCMC_ITER / MCMC_BURN below).
## =====================================================================
MCMC_ITER_DEFAULT <- 2000L
MCMC_BURN_DEFAULT <- 500L

.hmc_so <- local({
  here <- tryCatch(dirname(sys.frame(1)$ofile), error = function(e) ".")
  cand <- c(file.path(here, "src", "hmc_cox.so"), file.path("src", "hmc_cox.so"))
  cand[file.exists(cand)][1]
})
if (is.na(.hmc_so)) {   # compile on first use
  src <- if (file.exists("src/hmc_cox.c")) "src/hmc_cox.c" else stop("src/hmc_cox.c not found")
  system(paste("R CMD SHLIB -o src/hmc_cox.so", src), ignore.stdout = TRUE)
  .hmc_so <- "src/hmc_cox.so"
}
dyn.load(.hmc_so)

.prep_cox <- function(X, time, status) {
  ord <- order(time, -status)
  t <- time[ord]; n <- length(t)
  grp <- cumsum(c(TRUE, diff(t) != 0))               # tie groups (ascending time)
  first <- match(grp, grp) - 1L
  last  <- as.integer(n - match(grp, rev(grp)))      # 0-based last index
  list(X = X[ord, , drop = FALSE], d = as.integer(status[ord]),
       gf = as.integer(first), gl = last, ord = ord)
}

## Deterministic sparse starting value: a posterior mode found by EM.
##  - spike-and-slab and horseshoe chains start at the EMVS mode of the SSVS
##    posterior (Rockova & George 2014): E-step inclusion probabilities, M-step
##    weighted-ridge Cox fit (L-BFGS), theta updated;
##  - Bayesian-Lasso chains start at the Laplace-prior mode (EM / adaptive ridge
##    with the lambda update of the Ga(r, delta) prior).
.cox_fg <- function(pr) {
  X <- pr$X; d <- pr$d; gf <- pr$gf + 1L; gl <- pr$gl + 1L
  function(b, wp, grad = FALSE) {
    eta <- as.numeric(X %*% b); m <- max(eta); w <- exp(eta - m)
    S0 <- rev(cumsum(rev(w)))[gf]
    if (!grad) return(-(sum(d * (eta - m - log(S0))) - 0.5 * sum(wp * b^2)))
    A <- cumsum(d / S0)[gl]; u <- d - w * A
    -(as.numeric(crossprod(X, u)) - wp * b)
  }
}
.em_init <- function(pr, type = c("ss", "bl"), v0 = 1e-3, v1 = 1, r = 1, delta = 1, K = 25) {
  type <- match.arg(type); fg <- .cox_fg(pr); p <- ncol(pr$X)
  b <- rep(0, p); theta <- 0.5; lam <- 1
  wp <- if (type == "ss") rep(1 / v1, p) else rep(1, p)
  for (k in seq_len(K)) {
    o <- optim(b, function(x) fg(x, wp), function(x) fg(x, wp, TRUE), method = "L-BFGS-B",
               control = list(maxit = 100))
    b <- o$par
    if (type == "ss") {
      l1 <- log(theta) + dnorm(b, 0, sqrt(v1), log = TRUE)
      l0 <- log1p(-theta) + dnorm(b, 0, sqrt(v0), log = TRUE)
      pj <- 1 / (1 + exp(l0 - l1)); theta <- (1 + sum(pj) - 1) / (p)   # Beta(1,1) mode
      theta <- min(max(theta, 1 / p), 1 - 1 / p)
      wp <- pj / v1 + (1 - pj) / v0
    } else {
      sab <- sum(abs(b)); a <- p + 2 * r - 1
      lam <- (-sab + sqrt(sab^2 + 8 * delta * a)) / (4 * delta)
      wp <- lam / pmax(abs(b), 1e-4)
    }
  }
  b
}

.hmc_run <- function(X, time, status, prior, n_iter, burn, hyp, traj = 1.5, seed = NULL, init = NULL) {
  if (!is.null(seed)) set.seed(seed)
  X <- as.matrix(X); storage.mode(X) <- "double"
  pr <- .prep_cox(X, time, status)
  if (is.null(init)) init <- switch(as.character(prior),
                                    "1" = .em_init(pr, "ss"),     # SSVS: EMVS mode
                                    "2" = rep(0, ncol(X)),        # horseshoe: beta = 0
                                    "3" = .em_init(pr, "bl"))     # Bayesian Lasso: Laplace mode
  if (length(hyp) < 7) hyp <- c(hyp, rep(0, 7 - length(hyp)))   # h[6] = 0: SSVS indicators start in the spike;
                                                                # they are redrawn given beta after the first HMC step
  out <- .Call("hmc_cox", pr$X, pr$d, pr$gf, pr$gl, as.integer(prior), as.integer(n_iter),
               as.integer(burn), as.double(hyp), as.double(traj), as.double(init))
  names(out) <- c("beta", "gamma", "loglik", "accept", "step")
  out
}

.mcmc_summary <- function(o, rule = c("pip", "ci"), sel_ci = 0.90) {
  rule <- match.arg(rule); B <- o$beta
  cbar <- colMeans(B)
  if (rule == "pip") { pip <- colMeans(o$gamma); sel <- which(pip >= 0.5) }
  else {
    lo <- apply(B, 2, quantile, (1 - sel_ci) / 2); hi <- apply(B, 2, quantile, 1 - (1 - sel_ci) / 2)
    sel <- which(lo > 0 | hi < 0); pip <- pmax(colMeans(B > 0), colMeans(B < 0))
  }
  ll <- o$loglik[-seq_len(length(o$loglik) - nrow(B))]
  ess_ll <- if (requireNamespace("coda", quietly = TRUE)) as.numeric(coda::effectiveSize(ll)) else NA
  list(coef = cbar, beta_mean = cbar, alpha = pip, selected = sel, draws = B,
       loglik = ll, ess_loglik = ess_ll, accept = mean(o$accept[-(1:(length(o$accept) - nrow(B)))]),
       step = o$step,
       lp = function(Xnew) as.numeric(as.matrix(Xnew) %*% cbar))
}

mcmc_cox_spikeslab <- function(X, time, status, n_iter = MCMC_ITER_DEFAULT, burn = MCMC_BURN_DEFAULT,
                               v0 = 1e-3, v1 = 1, a_theta = 1, b_theta = 1, seed = NULL, ...) {
  o <- .hmc_run(X, time, status, 1L, n_iter, burn, c(v0, v1, a_theta, b_theta, 1, 1), seed = seed)
  .mcmc_summary(o, "pip")
}
mcmc_cox_horseshoe <- function(X, time, status, n_iter = MCMC_ITER_DEFAULT, burn = MCMC_BURN_DEFAULT,
                               sel_ci = 0.90, seed = NULL, ...) {
  o <- .hmc_run(X, time, status, 2L, n_iter, burn, c(1e-3, 1, 1, 1, 1, 1), seed = seed)
  .mcmc_summary(o, "ci", sel_ci)
}
mcmc_cox_bayeslasso <- function(X, time, status, n_iter = MCMC_ITER_DEFAULT, burn = MCMC_BURN_DEFAULT,
                                r = 1, delta = 1, sel_ci = 0.90, seed = NULL, ...) {
  o <- .hmc_run(X, time, status, 3L, n_iter, burn, c(1e-3, 1, 1, 1, r, delta), seed = seed)
  .mcmc_summary(o, "ci", sel_ci)
}
