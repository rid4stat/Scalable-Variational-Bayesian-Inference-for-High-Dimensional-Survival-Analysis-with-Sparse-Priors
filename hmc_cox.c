/* =====================================================================
 * hmc_cox.c -- Hamiltonian-Monte-Carlo-within-Gibbs samplers for the Cox
 * proportional-hazards model (Breslow partial likelihood) under three
 * shrinkage priors (third revision; replaces the elliptical-slice samplers).
 *
 *   prior = 1  continuous spike-and-slab (SSVS; George & McCulloch 1993):
 *              beta_j | g_j ~ N(0, g_j v1 + (1-g_j) v0), g_j ~ Bern(theta),
 *              theta ~ Beta(a_t, b_t)
 *   prior = 2  horseshoe (Makalic & Schmidt 2016 augmentation):
 *              beta_j ~ N(0, lam_j^2 tau^2), lam_j, tau ~ C+(0,1)
 *   prior = 3  Bayesian Lasso (Park & Casella 2008):
 *              beta_j ~ N(0, s_j), s_j ~ Exp(lam^2/2), lam^2 ~ Ga(r, delta)
 *
 * Each iteration: (1) beta | scales by one HMC transition (leapfrog, diagonal
 * mass m_j = d_j + 1/v_j where v_j is the current prior variance and d_j a
 * curvature reference frozen after warm-up); (2) scales | beta by exact Gibbs
 * draws.  During warm-up (iterations <= burn) the step size is tuned by dual
 * averaging (target acceptance 0.80) and d_j is refreshed at the current
 * state; both are frozen afterwards, so the post-warm-up chain is a valid
 * MCMC for the joint posterior.
 * ===================================================================== */
#include <R.h>
#include <Rinternals.h>
#include <Rmath.h>
#include <R_ext/BLAS.h>
#include <math.h>
#include <string.h>

typedef struct {
  int n, p, ne;
  const double *X;      /* n x p column-major, rows in ASCENDING time order */
  const int *d;         /* status (sorted) */
  const int *gfirst;    /* first index of tie group (ascending order) */
  const int *glast;     /* last index of tie group */
  double *w, *S0, *A, *u, *eta, *tmp;
} cox_t;

/* log partial likelihood and eta-gradient u (Breslow, ties via groups) */
static double cox_eval(cox_t *C, const double *beta, int need_grad) {
  int n = C->n, p = C->p, one = 1; double a1 = 1.0, b0 = 0.0;
  F77_CALL(dgemv)("N", &n, &p, &a1, C->X, &n, beta, &one, &b0, C->eta, &one FCONE);
  double mx = C->eta[0];
  for (int i = 1; i < n; i++) if (C->eta[i] > mx) mx = C->eta[i];
  for (int i = 0; i < n; i++) C->w[i] = exp(C->eta[i] - mx);
  /* reverse cumulative sums: tmp[i] = sum_{k >= i} w_k */
  double s = 0.0;
  for (int i = n - 1; i >= 0; i--) { s += C->w[i]; C->tmp[i] = s; }
  double ll = 0.0;
  for (int i = 0; i < n; i++) {
    C->S0[i] = C->tmp[C->gfirst[i]];               /* risk set includes ties */
    if (C->d[i]) ll += C->eta[i] - mx - log(C->S0[i]);
  }
  if (need_grad) {
    double acc = 0.0;
    for (int i = 0; i < n; i++) { if (C->d[i]) acc += 1.0 / C->S0[i]; C->tmp[i] = acc; }
    for (int i = 0; i < n; i++) {
      C->A[i] = C->tmp[C->glast[i]];               /* events with t_i <= t_k */
      C->u[i] = C->d[i] - C->w[i] * C->A[i];
    }
  }
  return ll;
}

/* gradient of log target: X'u - beta/v */
static void grad_target(cox_t *C, const double *beta, const double *v, double *g) {
  int n = C->n, p = C->p, one = 1; double a1 = 1.0, b0 = 0.0;
  F77_CALL(dgemv)("T", &n, &p, &a1, C->X, &n, C->u, &one, &b0, g, &one FCONE);
  for (int j = 0; j < p; j++) g[j] -= beta[j] / v[j];
}

/* diagonal curvature reference d_j = sum_i w_i^(eta) x_ij^2 at current state */
static void curvature(cox_t *C, double *dref) {
  int n = C->n, p = C->p;
  double acc = 0.0, acc2 = 0.0;
  /* w_i^(eta) = e_i A_i - e_i^2 B_i, B_i = sum_{events t<=t_i} 1/S0^2 */
  for (int i = 0; i < n; i++) { if (C->d[i]) acc2 += 1.0 / (C->S0[i] * C->S0[i]); C->tmp[i] = acc2; }
  for (int i = 0; i < n; i++) {
    double B = C->tmp[C->glast[i]];
    double ww = C->w[i] * C->A[i] - C->w[i] * C->w[i] * B;
    C->tmp[i] = ww > 1e-10 ? ww : 1e-10;
  }
  (void)acc;
  for (int j = 0; j < p; j++) {
    const double *xj = C->X + (size_t)j * n; double s = 0.0;
    for (int i = 0; i < n; i++) s += C->tmp[i] * xj[i] * xj[i];
    dref[j] = s;
  }
}

static double rinvgauss(double mu, double lambda) {     /* Michael et al. 1976 */
  double nu = norm_rand(), y = nu * nu;
  double x = mu + mu * mu * y / (2 * lambda) - mu / (2 * lambda) * sqrt(4 * mu * lambda * y + mu * mu * y * y);
  return (unif_rand() <= mu / (mu + x)) ? x : mu * mu / x;
}
static double rinvgamma(double shape, double rate) { return 1.0 / rgamma(shape, 1.0 / rate); }

/* log density of x = log(lambda) under p(lambda | beta) propto
   lambda^(a-1) exp(-b lambda - dl lambda^2)   (s_j integrated out) */
static double lf_lam(double x, double a, double b, double dl) {
  double l = exp(x); return a * x - b * l - dl * l * l;
}
/* univariate slice sampler with stepping out (Neal 2003) */
static double slice_loglam(double x0, double a, double b, double dl) {
  double w = 0.5, y = lf_lam(x0, a, b, dl) - exp_rand();
  double L = x0 - w * unif_rand(), R = L + w; int k = 50;
  while (k-- > 0 && lf_lam(L, a, b, dl) > y) L -= w;
  k = 50; while (k-- > 0 && lf_lam(R, a, b, dl) > y) R += w;
  for (int it = 0; it < 200; it++) {
    double x1 = L + unif_rand() * (R - L);
    if (lf_lam(x1, a, b, dl) > y) return x1;
    if (x1 < x0) L = x1; else R = x1;
  }
  return x0;
}

SEXP hmc_cox(SEXP Xs, SEXP ds, SEXP gfs, SEXP gls, SEXP priors, SEXP itS, SEXP burnS,
             SEXP hyp, SEXP trajS, SEXP initS) {
  int n = nrows(Xs), p = ncols(Xs), prior = asInteger(priors);
  int n_iter = asInteger(itS), burn = asInteger(burnS), nk = n_iter - burn;
  double *h = REAL(hyp), traj = asReal(trajS);
  cox_t C; C.n = n; C.p = p; C.X = REAL(Xs); C.d = INTEGER(ds);
  C.gfirst = INTEGER(gfs); C.glast = INTEGER(gls);
  C.w = R_Calloc(n, double); C.S0 = R_Calloc(n, double); C.A = R_Calloc(n, double);
  C.u = R_Calloc(n, double); C.eta = R_Calloc(n, double); C.tmp = R_Calloc(n, double);
  double *beta = R_Calloc(p, double), *b1 = R_Calloc(p, double), *mom = R_Calloc(p, double),
         *g = R_Calloc(p, double), *v = R_Calloc(p, double), *m = R_Calloc(p, double),
         *dref = R_Calloc(p, double), *lam2 = R_Calloc(p, double), *nu = R_Calloc(p, double);
  int *gam = R_Calloc(p, int);
  memcpy(beta, REAL(initS), p * sizeof(double));
  /* hyper-parameters */
  double v0 = h[0], v1 = h[1], at = h[2], bt = h[3], r_bl = h[4], d_bl = h[5];
  double theta = 0.5, tau2 = 1.0, xi = 1.0, lamb2 = 1.0;
  for (int j = 0; j < p; j++) { gam[j] = 0; lam2[j] = 1.0; nu[j] = 1.0;
    v[j] = (prior == 1) ? v0 : 1.0; }
  if (prior == 1) for (int j = 0; j < p; j++) v[j] = (h[6] > 0.5) ? v1 : v0;   /* start in slab or spike */

  SEXP Bd = PROTECT(allocMatrix(REALSXP, nk, p));
  SEXP Gd = PROTECT(allocMatrix(INTSXP, prior == 1 ? nk : 1, prior == 1 ? p : 1));
  SEXP Ld = PROTECT(allocVector(REALSXP, n_iter));
  SEXP Ad = PROTECT(allocVector(REALSXP, n_iter));
  SEXP Sd = PROTECT(allocVector(REALSXP, 3));
  double *B = REAL(Bd), *LL = REAL(Ld), *ACC = REAL(Ad);
  int *G = INTEGER(Gd);

  GetRNGstate();
  double ll = cox_eval(&C, beta, 1);
  curvature(&C, dref);
  /* dual averaging (Hoffman & Gelman 2014) */
  double eps = 0.1, mu_da = log(10 * 0.1), Hbar = 0.0, logeps_bar = 0.0, delta = 0.80;
  double gamma_da = 0.05, t0 = 10.0, kappa = 0.75; int L = 10;
  for (int it = 1; it <= n_iter; it++) {
    /* ---------- (1) beta | scales: one HMC transition ---------- */
    for (int j = 0; j < p; j++) m[j] = dref[j] + 1.0 / v[j];
    double lp0 = ll; for (int j = 0; j < p; j++) lp0 -= 0.5 * beta[j] * beta[j] / v[j];
    double K0 = 0.0;
    for (int j = 0; j < p; j++) { mom[j] = norm_rand() * sqrt(m[j]); K0 += 0.5 * mom[j] * mom[j] / m[j]; }
    double e = (it > burn) ? eps * (0.8 + 0.4 * unif_rand()) : eps;
    L = (int)ceil(traj / eps); if (L < 3) L = 3; if (L > 64) L = 64;
    memcpy(b1, beta, p * sizeof(double));
    cox_eval(&C, b1, 1); grad_target(&C, b1, v, g);
    int bad = 0; double l1 = ll;
    for (int l = 0; l < L && !bad; l++) {
      for (int j = 0; j < p; j++) mom[j] += 0.5 * e * g[j];
      for (int j = 0; j < p; j++) b1[j] += e * mom[j] / m[j];
      l1 = cox_eval(&C, b1, 1);
      if (!R_FINITE(l1)) { bad = 1; break; }
      grad_target(&C, b1, v, g);
      for (int j = 0; j < p; j++) mom[j] += 0.5 * e * g[j];
    }
    double acc = 0.0, llnew = R_NegInf;
    if (!bad) {
      llnew = l1;
      double lp1 = llnew, K1 = 0.0;
      for (int j = 0; j < p; j++) { lp1 -= 0.5 * b1[j] * b1[j] / v[j]; K1 += 0.5 * mom[j] * mom[j] / m[j]; }
      double logr = (lp1 - K1) - (lp0 - K0);
      acc = R_FINITE(logr) ? (logr > 0 ? 1.0 : exp(logr)) : 0.0;
      if (unif_rand() < acc) { memcpy(beta, b1, p * sizeof(double)); ll = llnew; }
    }
    ACC[it - 1] = acc;
    if (it <= burn) {                                   /* adaptation */
      double eta_w = 1.0 / (it + t0);
      Hbar = (1 - eta_w) * Hbar + eta_w * (delta - acc);
      double logeps = mu_da - sqrt((double)it) / gamma_da * Hbar;
      double wk = pow((double)it, -kappa);
      logeps_bar = wk * logeps + (1 - wk) * logeps_bar;
      eps = exp(logeps);
      if (it == burn) eps = exp(logeps_bar);
      if (it == 50 || it == 150 || it == 300 || it == burn) {   /* refresh curvature, restart DA */
        cox_eval(&C, beta, 1); curvature(&C, dref);
        if (it < burn) { mu_da = log(10 * eps); Hbar = 0; logeps_bar = 0; }
      }
    }
    /* ---------- (2) scales | beta: Gibbs ---------- */
    if (prior == 1) {
      int sg = 0; double c0 = 1.0 / sqrt(v0), c1 = 1.0 / sqrt(v1);
      for (int j = 0; j < p; j++) {
        double l1 = log(theta) + log(c1) - 0.5 * beta[j] * beta[j] / v1;
        double l0 = log1p(-theta) + log(c0) - 0.5 * beta[j] * beta[j] / v0;
        double pr = 1.0 / (1.0 + exp(l0 - l1));
        gam[j] = unif_rand() < pr; sg += gam[j]; v[j] = gam[j] ? v1 : v0;
      }
      theta = rbeta(at + sg, bt + p - sg);
      if (theta < 1e-6) theta = 1e-6; if (theta > 1 - 1e-6) theta = 1 - 1e-6;
    } else if (prior == 2) {
      double ss = 0.0;
      for (int j = 0; j < p; j++) {
        lam2[j] = rinvgamma(1.0, 1.0 / nu[j] + beta[j] * beta[j] / (2 * tau2));
        nu[j] = rinvgamma(1.0, 1.0 + 1.0 / lam2[j]);
        ss += beta[j] * beta[j] / lam2[j];
      }
      tau2 = rinvgamma(0.5 * (p + 1), 1.0 / xi + 0.5 * ss);
      xi = rinvgamma(1.0, 1.0 + 1.0 / tau2);
      for (int j = 0; j < p; j++) { v[j] = lam2[j] * tau2; if (v[j] < 1e-12) v[j] = 1e-12; }
    } else {
      /* blocked draw of (lambda, s) | beta: lambda | beta with the s_j
         integrated out (Laplace prior), then s_j | beta_j, lambda */
      double sab = 0.0;
      for (int j = 0; j < p; j++) sab += fabs(beta[j]);
      double x = slice_loglam(0.5 * log(lamb2), p + 2.0 * r_bl, sab, d_bl);
      lamb2 = exp(2.0 * x);
      for (int j = 0; j < p; j++) {
        double ab = fabs(beta[j]); if (ab < 1e-8) ab = 1e-8;
        double inv = rinvgauss(sqrt(lamb2) / ab, lamb2);
        v[j] = 1.0 / inv; if (v[j] < 1e-12) v[j] = 1e-12;
      }
    }
    LL[it - 1] = ll;
    if (it > burn) {
      int k = it - burn - 1;
      for (int j = 0; j < p; j++) B[k + (size_t)j * nk] = beta[j];
      if (prior == 1) for (int j = 0; j < p; j++) G[k + (size_t)j * nk] = gam[j];
    }
  }
  PutRNGstate();
  REAL(Sd)[0] = eps; REAL(Sd)[1] = (double)L; REAL(Sd)[2] = 0.0;
  SEXP out = PROTECT(allocVector(VECSXP, 5));
  SET_VECTOR_ELT(out, 0, Bd); SET_VECTOR_ELT(out, 1, Gd); SET_VECTOR_ELT(out, 2, Ld);
  SET_VECTOR_ELT(out, 3, Ad); SET_VECTOR_ELT(out, 4, Sd);
  R_Free(C.w); R_Free(C.S0); R_Free(C.A); R_Free(C.u); R_Free(C.eta); R_Free(C.tmp);
  R_Free(beta); R_Free(b1); R_Free(mom); R_Free(g); R_Free(v); R_Free(m); R_Free(dref);
  R_Free(lam2); R_Free(nu); R_Free(gam);
  UNPROTECT(6);
  return out;
}
