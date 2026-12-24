# =============================================================================
# newton.R
# Proximal Newton solver for the penalized point-process likelihood
# (fit_nhpp(solver = "newton")).
#
# At each iteration the negative log-likelihood is replaced by its
# second-order expansion (analytical Hessian, nhpp_hess_cpp()), the
# elastic-net penalty is kept exact, and the resulting penalized quadratic
# is minimized by cyclic coordinate descent with soft thresholding, as in
# glmnet. A backtracking line search on the exact objective guarantees
# descent. Penalized coefficients reach exact zeros, which the smoothed-L1
# BFGS solver only approaches slowly. Convergence is declared with the same
# KKT check as the BFGS solver.
#
#   - .nhpp_hessian() : value, gradient and Hessian in the coefficients
#   - .cd_quadratic() : coordinate descent for the penalized quadratic model
#   - .prox_newton()  : the solver
# =============================================================================

# Value, gradient and Hessian of the unpenalized negative log-likelihood in
# the coefficients, or NULL outside the model support. The kernel is exact
# through the Gumbel limit xi = 0.
.nhpp_hessian <- function(par, dm, y, threshold, obs_per_year, shape_lower) {
  r <- nhpp_hess_cpp(as.numeric(par), dm$X_mu, dm$X_sigma, dm$X_xi,
                     as.numeric(y), as.numeric(threshold),
                     as.numeric(obs_per_year), as.numeric(shape_lower))
  if (r$status != 0L) return(NULL)
  H <- hess_blocks_cpp(dm$X_mu, dm$X_sigma, dm$X_xi,
                       r$hmm, r$hms, r$hmx, r$hss, r$hsx, r$hxx)
  list(value = r$value, grad = r$grad, hessian = H)
}

# Exact elastic-net penalty sum_k lam_k (alp_k |b_k| + (1 - alp_k) b_k^2 / 2).
.penalty_exact <- function(b, pv)
  sum(pv$lam * (pv$alp * abs(b) + 0.5 * (1 - pv$alp) * b^2))

# Minimizes g'(b - theta) + (b - theta)' H (b - theta) / 2 + penalty(b)
# subject to b >= lower, by cyclic coordinate descent with soft thresholding.
.cd_quadratic <- function(theta, g, H, pv, lower, max_sweeps = 1000L,
                          tol = 1e-12) {
  cd_quadratic_cpp(as.numeric(theta), as.numeric(g), H,
                   as.numeric(pv$lam * pv$alp),
                   as.numeric(pv$lam * (1 - pv$alp)), as.numeric(lower),
                   as.integer(max_sweeps), tol)
}

# Proximal Newton for one penalty level. Returns a list like a run of
# .fit_at_lambda()'s optimizers (par, value, kkt), or NULL when the solver
# does not apply or fails, so that the caller falls back to BFGS.
# The shape bound is handled as a box when the shape design is an intercept
# only; with shape covariates under a finite bound the solver is not used.
# Newton steps converge quadratically near the solution, so the iterations
# continue until the KKT violation is 1e-4 times the tolerance (one or two
# extra steps, giving estimates as precise as BFGS with reltol = 1e-10); a
# solution that passes the tolerance itself is returned if the predicted gain
# is negligible, or if the line search or the iteration limit stops the solver
# first.
.prox_newton <- function(init, dm, y, threshold, pv, obs_per_year,
                         shape_lower, bmap, tol_abs, active_tol,
                         max_iter = 200L) {
  p_mu <- ncol(dm$X_mu); p_sig <- ncol(dm$X_sigma); p_xi <- ncol(dm$X_xi)
  lower <- rep(-Inf, p_mu + p_sig + p_xi)
  if (is.finite(shape_lower)) {
    if (is.null(bmap) || p_xi != 1L) return(NULL)
    lower[bmap$idx] <- shape_lower
  }
  objective <- function(b) {
    v <- .nhpp_eval(b, dm, y, threshold, obs_per_year, grad = FALSE,
                    shape_lower = shape_lower)$value
    if (!is.finite(v) || v >= 1e9) Inf else v + .penalty_exact(b, pv)
  }
  par <- pmax(as.numeric(init), lower)
  f   <- objective(par)
  if (!is.finite(f)) return(NULL)
  target <- tol_abs * 1e-4
  done <- function(kkt, it) {
    if (is.finite(kkt) && kkt <= tol_abs)
      list(par = stats::setNames(par, names(init)), value = f, kkt = kkt,
           convergence = 0L, iterations = it) else NULL
  }
  kkt <- Inf
  for (it in seq_len(max_iter)) {
    h <- .nhpp_hessian(par, dm, y, threshold, obs_per_year, shape_lower)
    if (is.null(h)) return(NULL)
    g_tot <- h$grad + .penalty_value_grad(par, pv)$grad
    kkt <- .kkt_violation_bounded(par, g_tot, pv, active_tol, bmap)
    if (kkt <= target) return(done(kkt, it - 1L))
    H  <- h$hessian
    ev <- eigen(H, symmetric = TRUE, only.values = TRUE)$values
    floor_ev <- 1e-8 * max(abs(ev), 1)
    if (min(ev) < floor_ev) diag(H) <- diag(H) + floor_ev - min(ev)
    b <- .cd_quadratic(par, h$grad, H, pv, lower)
    d <- b - par
    if (max(abs(d)) < 1e-14) return(done(kkt, it - 1L))
    decrease <- sum(h$grad * d) + .penalty_exact(b, pv) -
      .penalty_exact(par, pv)
    # the KKT check already passes and the model predicts a gain below the
    # rounding of the objective: chasing `target` further is wasted work
    if (kkt <= tol_abs && -decrease <= 1e-13 * max(1, abs(f)))
      return(done(kkt, it - 1L))
    step <- 1
    repeat {
      cand <- par + step * d
      f_c  <- objective(cand)
      # the slack absorbs rounding in f, without which the search halves the
      # step dozens of times next to the solution
      if (is.finite(f_c) &&
          f_c <= f + 1e-4 * step * min(decrease, 0) + 1e-13 * abs(f)) break
      step <- step / 2
      if (step < 1e-12) return(done(kkt, it - 1L))
    }
    par <- cand
    f   <- f_c
  }
  h <- .nhpp_hessian(par, dm, y, threshold, obs_per_year, shape_lower)
  if (is.null(h)) return(NULL)
  done(.kkt_violation_bounded(par, h$grad + .penalty_value_grad(par, pv)$grad,
                              pv, active_tol, bmap), max_iter)
}
