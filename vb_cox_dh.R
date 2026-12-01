## =====================================================================
## vb_cox_dh.R -- Mean-field variational Bayes for the Cox PH model under
## the Dirac--Horseshoe (DH) prior.  This file implements Algorithm 1 of
## the revised manuscript line by line (equation numbers refer to Section
## 4.1 / Appendix A of the manuscript).
##
## One code path yields the three variational estimators of the paper:
##   spike = TRUE,  slab = "horseshoe" -> BayesDH       (proposed)
##   spike = FALSE, slab = "horseshoe" -> VB-Horseshoe  (spike removed)
##   spike = TRUE,  slab = "gaussian"  -> VB-SpikeSlab  (horseshoe removed)
## All three share the SAME hierarchy for the global scale tau and (where a
## spike exists) the SAME Beta(a_theta, b_theta) inclusion prior, so the
## ablations differ only in the ingredient being removed.
##
## Hierarchy (Makalic & Schmidt 2016 augmentation of the half-Cauchy):
##   beta_j | gamma_j, v_j ~ gamma_j N(0, v_j) + (1 - gamma_j) delta_0
##   v_j = lambda_j^2 tau^2  (horseshoe slab)  or  v_j = tau^2 (Gaussian)
##   gamma_j | theta ~ Bernoulli(theta),  theta ~ Beta(a_theta, b_theta)
##   lambda_j^2 | nu_j ~ IG(1/2, 1/nu_j),  nu_j ~ IG(1/2, 1)
##   tau^2 | xi ~ IG(1/2, 1/xi),  xi ~ IG(1/2, 1/A^2)    (tau ~ C+(0, A))
## With tau_mode = "fixed", tau is a fixed tuning constant (standard-
## deviation scale) and the (tau, xi) factors are dropped.
##
## Variational family (mean field):
##   q(beta_j, gamma_j) = alpha_j N(beta_j; mu_j, s2_j) [gamma_j = 1]
##                        + (1 - alpha_j) delta_0(beta_j) [gamma_j = 0]
##   q(lambda_j^2) = IG(a_j, b_j),  q(nu_j) = IG(1, c_j)
##   q(tau^2) = IG(a_tau, b_tau),   q(xi) = IG(1, c_xi)
##   q(theta) = Beta(at, bt)
##
## Objective. The expected log partial likelihood E_q[log L(beta)] is
## replaced by E_q[Q_b(beta)], where Q_b is the second-order (IRLS /
## "coxnet") expansion of log L about b in the linear predictor eta = X b:
##   Q_b(beta) = l(b) + u' X (beta - b) - 1/2 (beta - b)' X' W X (beta - b),
## u = d l / d eta at eta_b, W = diag(w), w_i = -d^2 l / d eta_i^2 (the
## diagonal of the eta-space information).  Under the mean-field q,
##   E_q Q_b = l(b) + u' X (m - b) - 1/2 (m - b)' X'WX (m - b)
##             - 1/2 sum_j d_j Var_q(beta_j),                     (A.2)
## with m_j = E_q beta_j = alpha_j mu_j, d_j = x_j' W x_j and
## Var_q(beta_j) = alpha_j (mu_j^2 + s2_j) - alpha_j^2 mu_j^2.
## F_b(q) = E_q Q_b + E_q[log prior] + entropy is the surrogate ELBO; for
## fixed b every update below is its EXACT coordinate-wise maximiser.  The
## outer iteration re-expands at the current marginal mean b <- m.  The
## monitored objective is  Ltilde(q) = F_{m(q)}(q).
##
## Selection rules
##   spike models : median-probability model, alpha_j >= 0.5
##   VB-Horseshoe : (i) "ci"    : |mu_j| >= z_{(1+level)/2} s_j
##                  (ii) "kappa": 1 - kappa_j = d_j s2_j >= 0.5 (shrinkage
##                   weight; the horseshoe analogue of alpha_j >= 0.5)
##   Threshold-free ranking scores are returned in $score for PR curves.
## =====================================================================

## ---- Cox (Breslow) log partial likelihood -----------------------------
.cox_loglik <- function(b, X, time, status) {
  eta <- as.numeric(X %*% b); ord <- order(time)
  eo <- eta[ord]; so <- status[ord]; m <- max(eo)
  sum(so * (eo - (log(rev(cumsum(rev(exp(eo - m))))) + m)))
}

## Cox gradient and diagonal of the coefficient-space information at b
## (used only for univariate score screening of the Cox baseline).
.cox_g_hdiag <- function(b, X, time, status) {
  eta <- as.numeric(X %*% b)
  ord <- order(time)
  Xo <- X[ord, , drop = FALSE]; so <- status[ord]
  m  <- max(eta); w <- exp(eta[ord] - m)
  S0 <- rev(cumsum(rev(w)))
  S1 <- apply(Xo * w, 2, function(c) rev(cumsum(rev(c))))
  S2 <- apply((Xo^2) * w, 2, function(c) rev(cumsum(rev(c))))
  ev <- which(so == 1)
  if (length(ev) == 0) return(list(g = rep(0, ncol(X)), h = rep(1e-6, ncol(X))))
  Ex  <- S1[ev, , drop = FALSE] / S0[ev]
  Ex2 <- S2[ev, , drop = FALSE] / S0[ev]
  g <- colSums(Xo[ev, , drop = FALSE] - Ex)
  h <- pmax(colSums(Ex2 - Ex^2), 1e-6)
  list(g = g, h = h)
}

## ---- eta-space gradient u and diagonal information w (Breslow) ------
## Exact for data without tied event times; with ties the Breslow risk
## sets are used.  u_i = d l/d eta_i, w_i = -d^2 l / d eta_i^2 >= 0.
.cox_uw <- function(eta, time, status) {
  n <- length(eta); ord <- order(time)
  eo <- eta[ord]; so <- status[ord]
  m <- max(eo); e <- exp(eo - m)
  S0 <- rev(cumsum(rev(e)))
  A  <- cumsum(so / S0)
  B  <- cumsum(so / S0^2)
  u  <- so - e * A
  w  <- e * A - e^2 * B
  uu <- ww <- numeric(n); uu[ord] <- u; ww[ord] <- pmax(w, 1e-10)
  list(u = uu, w = ww)
}

## ---- expectations under inverse-gamma / beta factors ---------------
.Einv  <- function(a, b) a / b                    # E[1/x],  x ~ IG(a, b)
.Elog  <- function(a, b) log(b) - digamma(a)      # E[log x]
.Hig   <- function(a, b) a + log(b) + lgamma(a) - (1 + a) * digamma(a)  # entropy
## E_q log IG(x; s, r) where r may itself be random: pass E[log r], E[r]
.ElogIG <- function(s, Elog_r, E_r, Elogx, Einvx)
  s * Elog_r - lgamma(s) - (s + 1) * Elogx - E_r * Einvx

## ---- surrogate ELBO  Ltilde(q) = F_{b}(q) at b (A.2 + prior + entropy)
.vb_elbo <- function(st, X, time, status, b = NULL, ub = NULL, wb = NULL) {
  with(st, {
    p <- length(mu)
    m <- alpha * mu
    Eb2 <- alpha * (mu^2 + s2)
    Vb  <- Eb2 - m^2
    ## likelihood surrogate
    if (is.null(b)) {                      # re-expanded at m: linear term 0
      eta <- as.numeric(X %*% m)
      wm  <- .cox_uw(eta, time, status)$w
      d   <- colSums(wm * X^2)
      ell <- .cox_loglik(m, X, time, status) - 0.5 * sum(d * Vb)
    } else {
      eta_b <- as.numeric(X %*% b); dm <- as.numeric(X %*% (m - b))
      d   <- colSums(wb * X^2)
      ell <- .cox_loglik(b, X, time, status) + sum(ub * dm) -
             0.5 * sum(wb * dm^2) - 0.5 * sum(d * Vb)
    }
    ## log-variance pieces of the slab
    if (slab == "horseshoe") { Elam <- .Einv(a_lam, b_lam); Ellam <- .Elog(a_lam, b_lam) }
    else { Elam <- rep(1, p); Ellam <- rep(0, p) }
    if (tau_mode == "fixed") { Etau <- 1 / tau^2; Eltau <- log(tau^2) }
    else { Etau <- .Einv(a_tau, b_tau); Eltau <- .Elog(a_tau, b_tau) }
    Eprec <- Elam * Etau; Elogv <- Ellam + Eltau
    ## beta/gamma prior + entropy (point-mass parts cancel exactly)
    bg <- sum(alpha * (-0.5 * Elogv - 0.5 * Eprec * (mu^2 + s2) + 0.5 * log(s2) + 0.5))
    if (spike) {
      Elt <- digamma(at) - digamma(at + bt); El1t <- digamma(bt) - digamma(at + bt)
      ent <- -sum(ifelse(alpha > 0, alpha * log(alpha), 0) +
                  ifelse(alpha < 1, (1 - alpha) * log(1 - alpha), 0))
      bg <- bg + sum(alpha) * Elt + (p - sum(alpha)) * El1t + ent
      ## theta: E log Beta prior - E log q
      bg <- bg + (lbeta(at, bt) - lbeta(a_theta, b_theta)) +
            (a_theta - at) * Elt + (b_theta - bt) * El1t
    }
    ## local scales lambda_j^2 | nu_j, and nu_j
    sc <- 0
    if (slab == "horseshoe") {
      Elnu <- .Elog(1, c_nu); Einu <- .Einv(1, c_nu)
      sc <- sc + sum(.ElogIG(0.5, -Elnu, Einu, Ellam, Elam) + .Hig(a_lam, b_lam))
      sc <- sc + sum(.ElogIG(0.5, 0, 1, Elnu, Einu) + .Hig(1, c_nu))
    }
    if (tau_mode == "hier") {
      Elxi <- .Elog(1, c_xi); Eixi <- .Einv(1, c_xi)
      sc <- sc + .ElogIG(0.5, -Elxi, Eixi, Eltau, Etau) + .Hig(a_tau, b_tau)
      sc <- sc + .ElogIG(0.5, -2 * log(A_tau), 1 / A_tau^2, Elxi, Eixi) + .Hig(1, c_xi)
    }
    ell + bg + sc
  })
}

## =====================================================================
## Main fitting function (Algorithm 1)
## =====================================================================
vb_cox_dh <- function(X, time, status,
                      spike = TRUE, slab = c("horseshoe", "gaussian"),
                      tau_mode = c("hier", "fixed"), tau = 1, A_tau = 1,
                      a_theta = 1, b_theta = 1,
                      max_iter = 300, tol = 1e-6, n_sweep = 1L,
                      hs_rule = c("kappa", "ci"), ci_level = 0.90,
                      keep_trace = TRUE, verbose = FALSE) {
  slab <- match.arg(slab); tau_mode <- match.arg(tau_mode); hs_rule <- match.arg(hs_rule)
  X <- as.matrix(X); storage.mode(X) <- "double"
  n <- nrow(X); p <- ncol(X); X2 <- X^2
  ## ---- line 1: initialisation ----------------------------------------
  st <- list(mu = rep(0, p), s2 = rep(1, p),
             alpha = if (spike) rep(a_theta / (a_theta + b_theta), p) else rep(1, p),
             a_lam = rep(1, p), b_lam = rep(1, p), c_nu = rep(2, p),
             a_tau = 1, b_tau = 1, c_xi = 1 / A_tau^2 + 1,
             at = a_theta, bt = b_theta,
             spike = spike, slab = slab, tau_mode = tau_mode, tau = tau,
             A_tau = A_tau, a_theta = a_theta, b_theta = b_theta)
  if (!spike) st$mu <- rep(0, p)
  m   <- st$alpha * st$mu
  eta <- as.numeric(X %*% m)
  trace <- numeric(0); L_old <- -Inf; mono <- logical(0)

  for (it in seq_len(max_iter)) {
    ## ---- lines 3-4: expansion at b = m (current marginal mean) -------
    b <- m; uw <- .cox_uw(eta, time, status); u <- uw$u; w <- uw$w
    d <- colSums(w * X2)                    # d_j = x_j' W x_j
    ## working residual  rho = W^{-1} u - X (m - b)  (= W^{-1}u at start)
    rho <- u / w
    ## ---- line 5: expectations of the slab precision / log-variance --
    if (slab == "horseshoe") { Elam <- .Einv(st$a_lam, st$b_lam); Ellam <- .Elog(st$a_lam, st$b_lam) }
    else { Elam <- rep(1, p); Ellam <- rep(0, p) }
    if (tau_mode == "fixed") { Etau <- 1 / tau^2; Eltau <- log(tau^2) }
    else { Etau <- .Einv(st$a_tau, st$b_tau); Eltau <- .Elog(st$a_tau, st$b_tau) }
    Eprec <- Elam * Etau; Elogv <- Ellam + Eltau
    lodds0 <- if (spike) (digamma(st$at) - digamma(st$bt)) else 0
    mu <- st$mu; s2 <- st$s2; alpha <- st$alpha
    ## ---- lines 6-11: cyclic coordinate updates of q(beta_j, gamma_j) --
    for (sw in seq_len(n_sweep)) {
      for (j in seq_len(p)) {
        xj <- X[, j]
        ## r_j = g_j + d_j b_j - sum_{k != j} H_jk (m_k - b_k)       (A.4)
        ##     = x_j' W rho + d_j m_j,  rho = W^{-1}u - X(m - b)      (A.5)
        rj <- sum(w * xj * rho) + d[j] * m[j]
        s2[j] <- 1 / (d[j] + Eprec[j])                         # (A.6)
        mu[j] <- s2[j] * rj                                    # (A.6)
        if (spike) {
          psi <- lodds0 + 0.5 * log(s2[j]) - 0.5 * Elogv[j] +
                 0.5 * mu[j]^2 / s2[j]                         # (A.7)
          alpha[j] <- 1 / (1 + exp(-max(min(psi, 35), -35)))
        }
        mnew <- alpha[j] * mu[j]; del <- mnew - m[j]
        if (del != 0) rho <- rho - xj * del
        m[j] <- mnew
      }
    }
    st$mu <- mu; st$s2 <- s2; st$alpha <- alpha
    Eb2 <- alpha * (mu^2 + s2)
    ## ---- lines 12-15: local scales q(lambda_j^2), q(nu_j) -------------
    if (slab == "horseshoe") {
      Einu <- 1 / st$c_nu
      st$a_lam <- 0.5 + 0.5 * alpha                            # (A.8)
      st$b_lam <- Einu + 0.5 * Etau * Eb2                      # (A.8)
      Elam <- .Einv(st$a_lam, st$b_lam)
      st$c_nu  <- 1 + Elam                                     # (A.9)
    }
    ## ---- lines 16-18: global scale q(tau^2), q(xi) --------------------
    if (tau_mode == "hier") {
      Eixi <- 1 / st$c_xi
      st$a_tau <- 0.5 + 0.5 * sum(alpha)                       # (A.10)
      st$b_tau <- Eixi + 0.5 * sum(Elam * Eb2)                 # (A.10)
      st$c_xi  <- 1 / A_tau^2 + .Einv(st$a_tau, st$b_tau)      # (A.11)
    }
    ## ---- line 19: inclusion probability q(theta) ----------------------
    if (spike) { st$at <- a_theta + sum(alpha); st$bt <- b_theta + p - sum(alpha) }  # (A.12)
    ## ---- line 20: monitored objective Ltilde(q) = F_{m}(q) -------------
    eta <- as.numeric(X %*% m)
    Lq <- .vb_elbo(st, X, time, status)
    if (!is.finite(Lq)) break
    if (keep_trace) trace <- c(trace, Lq)
    if (is.finite(L_old)) mono <- c(mono, Lq >= L_old - 1e-8 * abs(L_old))
    if (verbose && it %% 25 == 0) cat(sprintf("  it %d  Ltilde %.4f\n", it, Lq))
    if (is.finite(L_old) && abs(Lq - L_old) < tol * (abs(L_old) + tol)) { L_old <- Lq; break }
    L_old <- Lq
  }
  ## ---- selection -------------------------------------------------------
  zq <- qnorm(1 - (1 - ci_level) / 2)
  eta <- as.numeric(X %*% m); w <- .cox_uw(eta, time, status)$w
  d <- colSums(w * X2); shrink_w <- d * st$s2           # 1 - kappa_j
  if (spike) {
    selected <- which(st$alpha >= 0.5)
    score <- st$alpha + 1e-6 * abs(st$mu) / sqrt(st$s2)  # tie-break near 1
  } else {
    selected <- if (hs_rule == "ci") which(abs(st$mu) >= zq * sqrt(st$s2))
                else which(shrink_w >= 0.5)
    score <- abs(st$mu) / sqrt(st$s2)
  }
  coef_hat <- st$alpha * st$mu
  list(mu = st$mu, s2 = st$s2, alpha = st$alpha, coef = coef_hat,
       selected = selected, score = score, shrink_w = shrink_w,
       sel_ci = which(abs(st$mu) >= zq * sqrt(st$s2)),
       sel_kappa = which(shrink_w >= 0.5),
       tau2_mean = if (tau_mode == "hier") st$b_tau / (st$a_tau - 1 + 1e-12) else tau^2,
       Etheta = if (spike) st$at / (st$at + st$bt) else NA_real_,
       elbo = trace, iters = length(trace), monotone = mono, state = st,
       lp = function(Xnew) as.numeric(as.matrix(Xnew) %*% coef_hat))
}

vb_cox_horseshoe <- function(X, time, status, ...)
  vb_cox_dh(X, time, status, spike = FALSE, slab = "horseshoe", ...)
vb_cox_spikeslab <- function(X, time, status, ...)
  vb_cox_dh(X, time, status, spike = TRUE, slab = "gaussian", ...)

## Data-driven fixed-tau rule (optional; NOT used for the main results):
## choose tau on a grid by maximising the converged surrogate ELBO Ltilde.
vb_cox_dh_elbo_tau <- function(X, time, status, tau_grid = c(0.1, 0.3, 1, 3, 10), ...) {
  fits <- lapply(tau_grid, function(tt) vb_cox_dh(X, time, status, tau_mode = "fixed", tau = tt, ...))
  L <- sapply(fits, function(f) tail(f$elbo, 1))
  k <- which.max(L); f <- fits[[k]]; f$tau_selected <- tau_grid[k]; f$tau_elbo <- setNames(L, tau_grid); f
}
