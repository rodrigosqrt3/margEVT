// Compiled kernels for the two hot loops of margEVT:
//
//   nhpp_eval_cpp()  negative log-likelihood of the point-process model and
//                    its gradient, in one pass over the observations
//                    (R wrapper: .nhpp_eval() in likelihood.R);
//   nhpp_hess_cpp()  the same with the per-period Hessian weights
//                    (R wrapper: .nhpp_hessian() in newton.R);
//   marg_paths_cpp() pathwise annual non-exceedance probabilities and their
//                    derivatives in the level (R wrapper: .marg_paths() in
//                    marginalize.R).
//
// They reproduce the R definitions (.nhpp_eval_ref(),
// .tail_measure_at_level(), .tail_measure_derivative()) to rounding error.
//
// Numerical form near xi = 0. With a = xi * w and z = 1 + a,
//   log tau          = -w * phi(a),   phi(a)  = log1p(a) / a,
//   d log tau / dxi  =  w^2 psi1(a),  psi1(a) = (log1p(a) - a/(1+a)) / a^2,
//   d2 log tau / dxi2 = w^3 psi2(a),
//                     psi2(a) = (-2 log1p(a) + 2a/(1+a) + a^2/(1+a)^2) / a^3.
// The closed forms of psi1 and psi2 cancel catastrophically for small a
// (psi2 loses about -3 log10|a| digits), so a Taylor series is used for
// |a| < 0.05. xi = 0 is then an ordinary point (the Gumbel limit) and no
// separate branch is needed.

#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <vector>

using namespace Rcpp;

static const double SERIES_CUT = 0.05;
static const int    SERIES_TERMS = 16;   // |a|^16 < 2e-21 below the cut

// log1p(a) / a, equal to 1 at a = 0.
static inline double phi_fn(double a) {
  return a == 0.0 ? 1.0 : std::log1p(a) / a;
}

// psi1(a) = sum_j (-1)^j (j+1)/(j+2) a^j.
static inline double psi1_fn(double a) {
  if (std::fabs(a) >= SERIES_CUT) {
    const double l = std::log1p(a);
    return (l - a / (1.0 + a)) / (a * a);
  }
  double s = 0.0;
  for (int j = SERIES_TERMS - 1; j >= 0; --j) {
    const double c = ((j % 2) ? -1.0 : 1.0) * (j + 1.0) / (j + 2.0);
    s = c + a * s;
  }
  return s;
}

// psi2(a) = sum_j (-1)^(j+1) (j+1)(j+2)/(j+3) a^j.
static inline double psi2_fn(double a) {
  if (std::fabs(a) >= SERIES_CUT) {
    const double l = std::log1p(a), r = a / (1.0 + a);
    return (-2.0 * l + 2.0 * r + r * r) / (a * a * a);
  }
  double s = 0.0;
  for (int j = SERIES_TERMS - 1; j >= 0; --j) {
    const double c = ((j % 2) ? 1.0 : -1.0) * (j + 1.0) * (j + 2.0) / (j + 3.0);
    s = c + a * s;
  }
  return s;
}

// Linear predictor X %*% b for a column-major matrix, skipping zero
// coefficients (most of them after selection).
static void lin_pred(const NumericMatrix &X, const double *b,
                     std::vector<double> &out) {
  const R_xlen_t n = X.nrow();
  const int p = X.ncol();
  out.assign(n, 0.0);
  const double *x = X.begin();
  for (int j = 0; j < p; ++j) {
    const double bj = b[j];
    if (bj == 0.0) continue;
    const double *col = x + (R_xlen_t)j * n;
    for (R_xlen_t i = 0; i < n; ++i) out[i] += col[i] * bj;
  }
}

static void cross_prod(const NumericMatrix &X, const std::vector<double> &g,
                       double *out) {
  const R_xlen_t n = X.nrow();
  const int p = X.ncol();
  const double *x = X.begin();
  for (int j = 0; j < p; ++j) {
    const double *col = x + (R_xlen_t)j * n;
    double acc = 0.0;
    for (R_xlen_t i = 0; i < n; ++i) acc += col[i] * g[i];
    out[j] = acc;
  }
}

// status: 0 = value (and gradient) computed; 1 = outside the model support
// or non-finite parameters (value 1e9; with grad = TRUE the R wrapper takes
// the masked gradient from .nhpp_eval_ref()).
// [[Rcpp::export]]
List nhpp_eval_cpp(NumericVector par, NumericMatrix Xm, NumericMatrix Xs,
                   NumericMatrix Xx, NumericVector y, double u, double ny,
                   bool grad, double shape_lower) {
  const R_xlen_t n = y.size();
  const int pm = Xm.ncol(), ps = Xs.ncol(), px = Xx.ncol();
  const double *b = par.begin();
  std::vector<double> mu, ls, xi;
  lin_pred(Xm, b, mu);
  lin_pred(Xs, b + pm, ls);
  lin_pred(Xx, b + pm + ps, xi);

  std::vector<double> gm, gs, gx;
  if (grad) { gm.assign(n, 0.0); gs.assign(n, 0.0); gx.assign(n, 0.0); }
  const List outside = List::create(_["status"] = 1, _["value"] = 1e9);

  double lam = 0.0, logf = 0.0;
  const double *yy = y.begin();
  for (R_xlen_t i = 0; i < n; ++i) {
    const double s = std::exp(ls[i]), k = xi[i];
    if (!std::isfinite(mu[i]) || !std::isfinite(s) || s <= 0.0 ||
        !std::isfinite(k) || k < shape_lower - 1e-10) return outside;
    const double wu = (u - mu[i]) / s, au = k * wu, zu = 1.0 + au;
    if (!std::isfinite(zu) || (k > 0.0 && zu <= 0.0)) return outside;
    if (zu > 0.0) {
      const double tau = std::exp(-wu * phi_fn(au));
      lam += tau;
      if (grad) {
        const double t = tau / ny;
        gm[i] = t / (s * zu);
        gs[i] = t * wu / zu;
        gx[i] = t * wu * wu * psi1_fn(au);
      }
    }
    if (yy[i] > u) {
      const double v = (yy[i] - mu[i]) / s, av = k * v, se = 1.0 + av;
      if (!std::isfinite(se) || se <= 0.0) return outside;
      // (1 + 1/xi) log(se) = log1p(av) + v phi(av)
      logf += -ls[i] - (std::log1p(av) + v * phi_fn(av));
      if (grad) {
        const double c = (1.0 + k) / se;
        gm[i] -= c / s;
        gs[i] += 1.0 - c * v;
        gx[i] += v / se - v * v * psi1_fn(av);
      }
    }
  }
  const double value = lam / ny - logf;
  if (!grad) return List::create(_["status"] = 0, _["value"] = value);

  NumericVector g(pm + ps + px);
  cross_prod(Xm, gm, g.begin());
  cross_prod(Xs, gs, g.begin() + pm);
  cross_prod(Xx, gx, g.begin() + pm + ps);
  return List::create(_["status"] = 0, _["value"] = value, _["grad"] = g);
}

// Value, gradient and the six per-period weights of the Hessian of the
// negative log-likelihood with respect to the linear predictors
// (mu, log sigma, xi): h_mm, h_ms, h_mx, h_ss, h_sx, h_xx. The Hessian in the
// coefficients is then sum_t J_t' h_t J_t (assembled in R). Status 1
// (outside the support) is returned as in nhpp_eval_cpp().
//
// Compensator: with w = (u - mu)/sigma, z = 1 + xi w and L = log tau, period
// t contributes tau (L_a L_b + L_ab) / n_y, where
//   L_m = 1/(sigma z), L_s = w/z, L_x = w^2 psi1(xi w),
//   L_mm = xi/(sigma z)^2, L_ms = -1/(sigma z^2), L_ss = -w/z^2,
//   L_mx = -w/(sigma z^2), L_sx = -w^2/z^2, L_xx = w^3 psi2(xi w).
// Exceedance: with v = (y - mu)/sigma and s = 1 + xi v, the term
// log sigma + (1 + 1/xi) log s has second derivatives
//   mm: -xi(1+xi)/(sigma s)^2, ms: (1+xi)/(sigma s^2), ss: (1+xi) v/s^2,
//   mx: (v-1)/(sigma s^2),     sx: v(v-1)/s^2,
//   xx: -v^2/s^2 - v^3 psi2(xi v).
// [[Rcpp::export]]
List nhpp_hess_cpp(NumericVector par, NumericMatrix Xm, NumericMatrix Xs,
                   NumericMatrix Xx, NumericVector y, double u, double ny,
                   double shape_lower) {
  const R_xlen_t n = y.size();
  const int pm = Xm.ncol(), ps = Xs.ncol(), px = Xx.ncol();
  const double *b = par.begin();
  std::vector<double> mu, ls, xi;
  lin_pred(Xm, b, mu);
  lin_pred(Xs, b + pm, ls);
  lin_pred(Xx, b + pm + ps, xi);

  std::vector<double> gm(n, 0.0), gs(n, 0.0), gx(n, 0.0);
  NumericVector hmm(n), hms(n), hmx(n), hss(n), hsx(n), hxx(n);
  const List outside = List::create(_["status"] = 1, _["value"] = 1e9);
  double lam = 0.0, logf = 0.0;
  const double *yy = y.begin();
  for (R_xlen_t i = 0; i < n; ++i) {
    const double s = std::exp(ls[i]), k = xi[i];
    if (!std::isfinite(mu[i]) || !std::isfinite(s) || s <= 0.0 ||
        !std::isfinite(k) || k < shape_lower - 1e-10) return outside;
    const double w = (u - mu[i]) / s, a = k * w, z = 1.0 + a;
    if (!std::isfinite(z) || (k > 0.0 && z <= 0.0)) return outside;
    if (z > 0.0) {
      const double tau = std::exp(-w * phi_fn(a)), t = tau / ny;
      lam += tau;
      const double z2 = z * z;
      const double Lm = 1.0 / (s * z), Ls = w / z, Lx = w * w * psi1_fn(a);
      const double Lmm = k / (s * s * z2),
        Lms = -1.0 / (s * z2),
        Lmx = -w / (s * z2),
        Lss = -w / z2,
        Lsx = -w * w / z2,
        Lxx = w * w * w * psi2_fn(a);
      gm[i] = t * Lm; gs[i] = t * Ls; gx[i] = t * Lx;
      hmm[i] = t * (Lm * Lm + Lmm); hms[i] = t * (Lm * Ls + Lms);
      hmx[i] = t * (Lm * Lx + Lmx); hss[i] = t * (Ls * Ls + Lss);
      hsx[i] = t * (Ls * Lx + Lsx); hxx[i] = t * (Lx * Lx + Lxx);
    }
    if (yy[i] > u) {
      const double v = (yy[i] - mu[i]) / s, av = k * v, se = 1.0 + av;
      if (!std::isfinite(se) || se <= 0.0) return outside;
      logf += -ls[i] - (std::log1p(av) + v * phi_fn(av));
      const double se2 = se * se, kp = 1.0 + k;
      gm[i] += -kp / (s * se);
      gs[i] += 1.0 - kp * v / se;
      gx[i] += v / se - v * v * psi1_fn(av);
      hmm[i] += -k * kp / (s * s * se2);
      hms[i] += kp / (s * se2);
      hss[i] += kp * v / se2;
      hmx[i] += (v - 1.0) / (s * se2);
      hsx[i] += v * (v - 1.0) / se2;
      hxx[i] += -v * v / se2 - v * v * v * psi2_fn(av);
    }
  }
  NumericVector g(pm + ps + px);
  cross_prod(Xm, gm, g.begin());
  cross_prod(Xs, gs, g.begin() + pm);
  cross_prod(Xx, gx, g.begin() + pm + ps);
  return List::create(_["status"] = 0, _["value"] = lam / ny - logf,
                      _["grad"] = g, _["hmm"] = hmm, _["hms"] = hms,
                      _["hmx"] = hmx, _["hss"] = hss, _["hsx"] = hsx,
                      _["hxx"] = hxx);
}

// For a stack of paths of n_rows consecutive periods, the probability that
// level z is not exceeded along each path, G_b = exp(-sum_t tau_t(z) / n_obs),
// and (deriv = TRUE) its derivative in z, dG_b = -G_b sum_t tau_t'(z) / n_obs
// (zero when G_b = 0). tau_t(z) = [1 + xi_t (z - mu_t) / sigma_t]^(-1/xi_t),
// computed as exp(-w phi(xi w)) (continuous through the Gumbel limit
// xi = 0): infinite below the lower endpoint (xi_t > 0), zero above the
// upper endpoint (xi_t < 0). Parameters are validated in R (finite, positive
// scales).
// [[Rcpp::export]]
List marg_paths_cpp(double z, NumericVector mu, NumericVector sigma,
                    NumericVector xi, int n_rows, double n_obs, bool deriv) {
  const R_xlen_t n = mu.size();
  const R_xlen_t B = n / n_rows;
  NumericVector G(B), dG(deriv ? B : 0);
  const double *m = mu.begin(), *s = sigma.begin(), *k = xi.begin();
  for (R_xlen_t b = 0; b < B; ++b) {
    double S = 0.0, D = 0.0;
    bool infinite = false;
    const R_xlen_t lo = b * n_rows, hi = lo + n_rows;
    for (R_xlen_t i = lo; i < hi; ++i) {
      const double w = (z - m[i]) / s[i], a = k[i] * w, inner = 1.0 + a;
      if (inner > 0.0) {
        const double t = std::exp(-w * phi_fn(a));
        S += t;
        D -= t / inner / s[i];
      } else if (k[i] > 0.0) {
        infinite = true;
      }
    }
    if (infinite || !std::isfinite(S)) {
      G[b] = 0.0;
      if (deriv) dG[b] = 0.0;
    } else {
      G[b] = std::exp(-S / n_obs);
      if (deriv) dG[b] = G[b] > 0.0 ? -G[b] * D / n_obs : 0.0;
    }
  }
  return List::create(_["G"] = G, _["dG"] = dG);
}

// psi1 and psi2 for the R reference implementation and the tests.
// [[Rcpp::export]]
NumericVector psi_cpp(NumericVector a, int order) {
  NumericVector out(a.size());
  for (R_xlen_t i = 0; i < a.size(); ++i)
    out[i] = order == 1 ? psi1_fn(a[i]) : psi2_fn(a[i]);
  return out;
}

// Cyclic coordinate descent with soft thresholding for the penalized quadratic
// model of a proximal Newton step (.cd_quadratic() in newton.R): minimizes
// g'(b - theta) + (b - theta)' H (b - theta) / 2 + penalty(b), b >= lower.
// [[Rcpp::export]]
NumericVector cd_quadratic_cpp(NumericVector theta, NumericVector g,
                               NumericMatrix H, NumericVector l1,
                               NumericVector l2, NumericVector lower,
                               int max_sweeps, double tol) {
  const int p = theta.size();
  NumericVector b = clone(theta);
  std::vector<double> d(p, 0.0), Hd(p, 0.0);
  for (int sweep = 0; sweep < max_sweeps; ++sweep) {
    double moved = 0.0;
    for (int j = 0; j < p; ++j) {
      const double hd = H(j, j);
      const double zj = hd * theta[j] - (g[j] + Hd[j] - hd * d[j]);
      double bj = zj;
      if (l1[j] > 0.0)
        bj = (zj > 0.0 ? 1.0 : (zj < 0.0 ? -1.0 : 0.0)) *
          std::max(0.0, std::fabs(zj) - l1[j]);
      bj /= hd + l2[j];
      if (bj < lower[j]) bj = lower[j];
      if (!std::isfinite(bj)) stop("cd_quadratic: non-finite update");
      const double delta = bj - b[j];
      if (delta != 0.0) {
        b[j] = bj;
        d[j] += delta;
        const double *col = &H(0, j);
        for (int i = 0; i < p; ++i) Hd[i] += col[i] * delta;
        moved = std::max(moved, std::fabs(delta));
      }
    }
    double top = 0.0;
    for (int j = 0; j < p; ++j) top = std::max(top, std::fabs(b[j]));
    if (moved < tol * std::max(1.0, top)) break;
  }
  b.attr("names") = theta.attr("names");
  return b;
}

// t(A) %*% diag(w) %*% B written into H at (r0, c0). Each entry is a plain
// sequential sum over the rows (the order of R's reference BLAS); speed comes
// from running four columns of B in one pass and from skipping, in a diagonal
// block, the entries below the diagonal.
static void weighted_block(const NumericMatrix &A, const NumericVector &w,
                           const NumericMatrix &B, NumericMatrix &H,
                           int r0, int c0, bool diagonal,
                           std::vector<double> &t) {
  const int n = A.nrow(), pa = A.ncol(), pb = B.ncol();
  if (pa == 0 || pb == 0) return;
  for (int j = 0; j < pa; ++j) {
    const double *a = &A(0, j);
    for (int i = 0; i < n; ++i) t[i] = a[i] * w[i];
    int k = diagonal ? j : 0;
    for (; k + 3 < pb; k += 4) {
      const double *b0 = &B(0, k), *b1 = &B(0, k + 1),
                   *b2 = &B(0, k + 2), *b3 = &B(0, k + 3);
      double s0 = 0.0, s1 = 0.0, s2 = 0.0, s3 = 0.0;
      for (int i = 0; i < n; ++i) {
        const double v = t[i];
        s0 += v * b0[i]; s1 += v * b1[i]; s2 += v * b2[i]; s3 += v * b3[i];
      }
      H(r0 + j, c0 + k)     = s0; H(r0 + j, c0 + k + 1) = s1;
      H(r0 + j, c0 + k + 2) = s2; H(r0 + j, c0 + k + 3) = s3;
    }
    for (; k < pb; ++k) {
      const double *b = &B(0, k);
      double s = 0.0;
      for (int i = 0; i < n; ++i) s += t[i] * b[i];
      H(r0 + j, c0 + k) = s;
    }
  }
}

// Hessian in the coefficients from the per-row second derivatives returned by
// nhpp_hess_cpp(): symmetric, blocks (mu, sigma, xi).
// [[Rcpp::export]]
NumericMatrix hess_blocks_cpp(NumericMatrix Xm, NumericMatrix Xs,
                              NumericMatrix Xx, NumericVector hmm,
                              NumericVector hms, NumericVector hmx,
                              NumericVector hss, NumericVector hsx,
                              NumericVector hxx) {
  const int pm = Xm.ncol(), ps = Xs.ncol(), px = Xx.ncol();
  const int p = pm + ps + px;
  NumericMatrix H(p, p);
  std::vector<double> t(Xm.nrow());
  weighted_block(Xm, hmm, Xm, H, 0, 0, true, t);
  weighted_block(Xm, hms, Xs, H, 0, pm, false, t);
  weighted_block(Xm, hmx, Xx, H, 0, pm + ps, false, t);
  weighted_block(Xs, hss, Xs, H, pm, pm, true, t);
  weighted_block(Xs, hsx, Xx, H, pm, pm + ps, false, t);
  weighted_block(Xx, hxx, Xx, H, pm + ps, pm + ps, true, t);
  for (int j = 0; j < p; ++j)
    for (int i = 0; i < j; ++i) H(j, i) = H(i, j);
  return H;
}
