## Numerical verification of the variational objective and updates (Appendix B)
source(if (file.exists("vb_cox_dh.R")) "vb_cox_dh.R" else "../vb_cox_dh.R")
set.seed(11); n <- 60; p <- 5
X <- matrix(rnorm(n*p), n, p); beta0 <- c(1.2, -0.8, 0, 0, 0)
T <- rexp(n, exp(X %*% beta0)); C <- rexp(n, 0.3)
time <- pmin(T, C); status <- as.integer(T <= C)
res <- list()
for (cfg in list(list(spike=TRUE, slab="horseshoe", name="BayesDH"),
                 list(spike=TRUE, slab="gaussian",  name="VB-SpikeSlab"),
                 list(spike=FALSE, slab="horseshoe", name="VB-Horseshoe"))) {
  f <- vb_cox_dh(X, time, status, spike=cfg$spike, slab=cfg$slab, tol=1e-12, max_iter=5000)
  st <- f$state; b <- st$alpha*st$mu
  uw <- .cox_uw(as.numeric(X%*%b), time, status)
  Fb <- function(st2) .vb_elbo(st2, X, time, status, b=b, ub=uw$u, wb=uw$w)
  ## parameter handles (unconstrained): mu, log s2, logit alpha, log a/b/c, log at/bt
  pars <- c(sprintf("mu[%d]",1:p), sprintf("logs2[%d]",1:p))
  if (cfg$spike) pars <- c(pars, sprintf("logitalpha[%d]",1:p), "log at", "log bt")
  if (cfg$slab=="horseshoe") pars <- c(pars, sprintf("log a_lam[%d]",1:p), sprintf("log b_lam[%d]",1:p), sprintf("log c_nu[%d]",1:p))
  pars <- c(pars, "log a_tau", "log b_tau", "log c_xi")
  setp <- function(s, nm, h) {
    j <- as.integer(sub(".*\\[(\\d+)\\]", "\\1", nm))
    if (startsWith(nm,"mu[")) s$mu[j] <- s$mu[j]+h
    else if (startsWith(nm,"logs2")) s$s2[j] <- s$s2[j]*exp(h)
    else if (startsWith(nm,"logitalpha")) { l <- qlogis(s$alpha[j])+h; s$alpha[j] <- plogis(l) }
    else if (startsWith(nm,"log a_lam")) s$a_lam[j] <- s$a_lam[j]*exp(h)
    else if (startsWith(nm,"log b_lam")) s$b_lam[j] <- s$b_lam[j]*exp(h)
    else if (startsWith(nm,"log c_nu"))  s$c_nu[j]  <- s$c_nu[j]*exp(h)
    else if (nm=="log at") s$at <- s$at*exp(h) else if (nm=="log bt") s$bt <- s$bt*exp(h)
    else if (nm=="log a_tau") s$a_tau <- s$a_tau*exp(h) else if (nm=="log b_tau") s$b_tau <- s$b_tau*exp(h)
    else if (nm=="log c_xi") s$c_xi <- s$c_xi*exp(h)
    s }
  h <- 1e-5
  g <- sapply(pars, function(nm) (Fb(setp(st,nm,h)) - Fb(setp(st,nm,-h)))/(2*h))
  ## (b) inclusion log-odds: dF/dalpha_j = psi_j - logit(alpha_j) at an arbitrary alpha
  psi_err <- NA
  if (cfg$spike) {
    st2 <- st; st2$alpha <- c(0.3,0.6,0.2,0.7,0.45)
    Elam <- if (cfg$slab=="horseshoe") .Einv(st2$a_lam,st2$b_lam) else rep(1,p)
    Ellam <- if (cfg$slab=="horseshoe") .Elog(st2$a_lam,st2$b_lam) else rep(0,p)
    Etau <- .Einv(st2$a_tau,st2$b_tau); Eltau <- .Elog(st2$a_tau,st2$b_tau)
    d <- colSums(uw$w*X^2); m2 <- st2$alpha*st2$mu
    errs <- sapply(1:p, function(j) {
      ## coordinate-optimal (mu_j, s2_j) given the others, then compare analytic psi
      rj <- sum(uw$w*X[,j]*(uw$u/uw$w - X%*%(m2-b))) + d[j]*m2[j]
      s2j <- 1/(d[j]+Elam[j]*Etau); muj <- s2j*rj
      st3 <- st2; st3$mu[j] <- muj; st3$s2[j] <- s2j
      psi <- digamma(st3$at)-digamma(st3$bt) + 0.5*log(s2j) - 0.5*(Ellam[j]+Eltau) + 0.5*muj^2/s2j
      fa <- function(a) { s <- st3; s$alpha[j] <- a; Fb(s) }
      fd <- (fa(st3$alpha[j]+1e-6)-fa(st3$alpha[j]-1e-6))/2e-6
      abs(fd - (psi - qlogis(st3$alpha[j])))
    })
    psi_err <- max(errs)
  }
  ## (c) surrogate vs Monte-Carlo expected log partial likelihood, and its mu-gradient
  R <- 200000; set.seed(3)
  Z <- matrix(rnorm(R*p), R, p); G <- matrix(runif(R*p) < rep(st$alpha, each=R), R, p)
  mcE <- function(mu) { B <- G * (rep(mu,each=R) + Z*rep(sqrt(st$s2),each=R))
    eta <- X %*% t(B); ord <- order(time); so <- status[ord]; eo <- eta[ord,,drop=FALSE]
    lc <- apply(eo, 2, function(e){ mm<-max(e); log(rev(cumsum(rev(exp(e-mm)))))+mm })
    mean(colSums(so*(eo-lc))) }
  mcE_val <- mcE(st$mu)
  Vb <- st$alpha*(st$mu^2+st$s2)-(st$alpha*st$mu)^2
  sur <- .cox_loglik(b,X,time,status) - 0.5*sum(colSums(uw$w*X^2)*Vb)
  gs <- sapply(1:p, function(j){e<-numeric(p);e[j]<-1e-3;(mcE(st$mu+e)-mcE(st$mu-e))/2e-3})
  ## surrogate gradient in mu at b = m: d/dmu_j [u'X(m-b) - .5(m-b)'H(m-b) - .5 sum d Var]
  gsur <- st$alpha*colSums(uw$u*X) - 0.5*colSums(uw$w*X^2)*(2*st$alpha*st$mu - 2*st$alpha^2*st$mu)
  res[[cfg$name]] <- list(maxabs_grad = max(abs(g)), which = names(g)[which.max(abs(g))],
     psi_err = psi_err, mcE = mcE_val, sur = sur, rel = (sur-mcE_val)/abs(mcE_val),
     gmc = gs, gsur = gsur, iters=f$iters, mono=mean(f$monotone), alpha=f$alpha, mu=f$mu)
  cat(sprintf("%-13s iters=%d mono=%.3f | max|dF_b/dpar| at fixed point = %.2e (%s) | max|FD - (psi-logit a)| = %.2e\n",
      cfg$name, f$iters, mean(f$monotone), max(abs(g)), names(g)[which.max(abs(g))], psi_err))
  cat(sprintf("     E_q log L: Monte-Carlo %.4f (MCSE %.4f), surrogate %.4f, rel.diff %.2e\n", mcE_val, NA, sur, (sur-mcE_val)/abs(mcE_val)))
  cat("     d/dmu E_q log L (MC, CRN):", sprintf("%.4f", gs), "\n     surrogate              :", sprintf("%.4f", gsur), "\n")
}
saveRDS(res, "numcheck.rds")
