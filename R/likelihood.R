# =============================================================================
# likelihood.R
# Penalized negative log-likelihood and exact analytical gradient for the
# non-homogeneous point process extreme value model.
#
# Contents:
#   - .resolve_block()        : block-level control lookup (internal)
#   - .penalty_vectors()      : coordinate-wise lambda and alpha (internal)
#   - .nhpp_eval()            : unpenalized value and gradient (internal)
#   - .penalty_value_grad()   : smooth elastic-net value and gradient (internal)
#   - .objective_factory()    : cached fn/gr pair for optim() (internal)
#   - .kkt_violation()        : KKT-based stationarity measure (internal)
#   - .shape_bound_map()      : box reparametrization of the shape bound (internal)
#   - .kkt_violation_bounded(): KKT measure under the shape bound (internal)
#   - pp_nllh(), pp_grad()    : exported value and gradient
# =============================================================================

# Block-level control lookup. Accepts a scalar, a named vector c(mu=, sigma=,
# xi=), or an unnamed length-3 vector in the order mu, sigma, xi.
.resolve_block <- function(x, block) {
  if (length(x) == 1L) return(unname(x))
  if (!is.null(names(x)) && block %in% names(x)) return(unname(x[[block]]))
  unname(x[[match(block, c("mu", "sigma", "xi"))]])
}

# Coordinate-wise penalty strength and mixing parameter. Unpenalized
# coordinates receive lambda = 0. Optional penalty weights multiply lambda
# coordinate by coordinate (adaptive LASSO and user-supplied weights).
.penalty_vectors <- function(dm, lambda, alpha, pen_xi,
                             penalty_weights = NULL) {
  p_mu  <- ncol(dm$X_mu)
  p_sig <- ncol(dm$X_sigma)
  p_xi  <- ncol(dm$X_xi)
  p     <- p_mu + p_sig + p_xi
  lam <- numeric(p)
  alp <- numeric(p)

  idx_mu  <- dm$idx_pen_mu
  idx_sig <- p_mu + dm$idx_pen_sigma
  idx_xi  <- if (isTRUE(pen_xi)) p_mu + p_sig + dm$idx_pen_xi else integer(0L)

  lam[idx_mu]  <- .resolve_block(lambda, "mu")
  lam[idx_sig] <- .resolve_block(lambda, "sigma")
  lam[idx_xi]  <- .resolve_block(lambda, "xi")
  alp[idx_mu]  <- .resolve_block(alpha, "mu")
  alp[idx_sig] <- .resolve_block(alpha, "sigma")
  alp[idx_xi]  <- .resolve_block(alpha, "xi")

  if (!is.null(penalty_weights)) lam <- lam * as.numeric(penalty_weights)
  list(lam = lam, alp = alp)
}

# Unpenalized negative log-likelihood and its exact gradient.
# The integrated intensity follows the point-process definition
# Lambda = sum_t [1 + xi_t (u - mu_t) / sigma_t]_+^(-1/xi_t) / n_y:
# when xi_t < 0 and the upper endpoint mu_t - sigma_t / xi_t lies below u,
# the intensity vanishes above u and period t contributes zero. The value is
# 1e9 only outside the model support: an exceedance beyond the upper endpoint,
# a threshold below the lower endpoint (xi_t > 0), or xi_t < shape_lower.
#
# This is the fast path, used for every evaluation: one compiled pass over
# the observations (nhpp_eval_cpp() in src/kernels.cpp). Outside the support
# it returns 1e9 directly when only the value is requested (line-search
# trials); with grad = TRUE it defers to .nhpp_eval_ref() for the masked
# gradient. Both use forms that are continuous through the Gumbel limit
# xi_t = 0 (see .log1p_ratio() and .psi1()) and agree to rounding error
# (test-likelihood.R).
.nhpp_eval <- function(par, dm, y, threshold, obs_per_year = 365.25,
                       grad = TRUE, shape_lower = -Inf) {
  grad <- isTRUE(grad)
  r <- nhpp_eval_cpp(as.numeric(par), dm$X_mu, dm$X_sigma, dm$X_xi,
                     as.numeric(y), as.numeric(threshold),
                     as.numeric(obs_per_year), grad, as.numeric(shape_lower))
  if (r$status == 0L) return(list(value = r$value, grad = r$grad))
  if (!grad) return(list(value = 1e9, grad = NULL))
  .nhpp_eval_ref(par, dm, y, threshold, obs_per_year, grad, shape_lower)
}

# log1p(a) / a, equal to 1 at a = 0: with a = xi w, -w * .log1p_ratio(a) is
# log [1 + xi w]^(-1/xi), continuous through xi = 0 (where it is -w).
.log1p_ratio <- function(a) {
  out <- rep(1, length(a))
  nz <- a != 0
  out[nz] <- log1p(a[nz]) / a[nz]
  out
}

# psi1(a) = (log1p(a) - a / (1 + a)) / a^2, so that
# d/dxi log [1 + xi w]^(-1/xi) = w^2 psi1(xi w). The closed form cancels for
# small a; there the Taylor series sum_j (-1)^j (j+1)/(j+2) a^j is used.
.psi1 <- function(a) {
  out <- numeric(length(a))
  small <- abs(a) < 0.05
  j <- 15:0
  coef <- (-1)^j * (j + 1) / (j + 2)
  if (any(small)) {
    s <- numeric(sum(small))
    for (cj in coef) s <- cj + a[small] * s
    out[small] <- s
  }
  big <- !small
  out[big] <- (log1p(a[big]) - a[big] / (1 + a[big])) / a[big]^2
  out
}

# Reference implementation (used by .nhpp_eval() for support violations with
# grad = TRUE, and by the tests). The gradient uses the support masks; tau_t
# and its derivatives vanish continuously at z_u = 0 when -1 < xi_t < 0.
.nhpp_eval_ref <- function(par, dm, y, threshold, obs_per_year = 365.25,
                           grad = TRUE, shape_lower = -Inf) {
  X_mu    <- dm$X_mu
  X_sigma <- dm$X_sigma
  X_xi    <- dm$X_xi
  p_mu    <- ncol(X_mu)
  p_sig   <- ncol(X_sigma)
  p_xi    <- ncol(X_xi)
  n       <- nrow(X_mu)

  beta_mu    <- par[seq_len(p_mu)]
  beta_sigma <- par[p_mu + seq_len(p_sig)]
  beta_xi    <- par[p_mu + p_sig + seq_len(p_xi)]

  mu_t  <- as.numeric(X_mu    %*% beta_mu)
  sig_t <- exp(as.numeric(X_sigma %*% beta_sigma))
  xi_t  <- as.numeric(X_xi    %*% beta_xi)

  exc_idx <- which(y > threshold)

  # ---- value --------------------------------------------------------------
  value <- NA_real_
  if (any(!is.finite(mu_t)) || any(!is.finite(sig_t)) ||
      any(sig_t <= 0) || any(!is.finite(xi_t)) ||
      any(xi_t < shape_lower - 1e-10)) {
    value <- 1e9
  } else {
    wu  <- (threshold - mu_t) / sig_t
    z_u <- 1 + xi_t * wu
    if (any(!is.finite(z_u)) || any(xi_t > 0 & z_u <= 0)) {
      value <- 1e9
    } else {
      tau <- numeric(n)
      pos <- z_u > 0
      tau[pos] <- exp(-wu[pos] * .log1p_ratio(xi_t[pos] * wu[pos]))
      Lambda <- sum(tau) / obs_per_year
      log_f  <- 0
      if (length(exc_idx) > 0L) {
        sig_e <- sig_t[exc_idx]
        xi_e  <- xi_t[exc_idx]
        we    <- (y[exc_idx] - mu_t[exc_idx]) / sig_e
        z_e   <- 1 + xi_e * we
        if (any(!is.finite(z_e)) || any(z_e <= 0)) {
          value <- 1e9
        } else {
          # (1 + 1/xi) log z_e = log1p(xi we) + we * log1p(xi we) / (xi we)
          a_e <- xi_e * we
          log_f <- sum(-log(sig_e) - log1p(a_e) - we * .log1p_ratio(a_e))
        }
      }
      if (is.na(value)) value <- Lambda - log_f
    }
  }
  if (!isTRUE(grad)) return(list(value = value, grad = NULL))

  # ---- gradient -----------------------------------------------------------
  g_mu   <- numeric(n)
  g_lsig <- numeric(n)
  g_xi   <- numeric(n)

  wu    <- (threshold - mu_t) / sig_t
  z_u   <- 1 + xi_t * wu
  valid <- is.finite(z_u) & (z_u > 0)

  if (any(valid)) {
    a   <- xi_t[valid] * wu[valid]
    tau <- exp(-wu[valid] * .log1p_ratio(a))
    g_mu[valid]   <- tau / (sig_t[valid] * z_u[valid]) / obs_per_year
    g_lsig[valid] <- tau * wu[valid] / z_u[valid] / obs_per_year
    g_xi[valid]   <- tau * wu[valid]^2 * .psi1(a) / obs_per_year
  }

  if (length(exc_idx) > 0L) {
    sig_e <- sig_t[exc_idx]
    xi_e  <- xi_t[exc_idx]
    we    <- (y[exc_idx] - mu_t[exc_idx]) / sig_e
    z_raw <- 1 + xi_e * we
    # Outside the support (z <= 0) the gradient is masked by z >= 1e-6.
    z_e   <- pmax(z_raw, 1e-6)

    g_mu[exc_idx]   <- g_mu[exc_idx] - (1 + xi_e) / (sig_e * z_e)
    g_lsig[exc_idx] <- g_lsig[exc_idx] + 1 - (1 + xi_e) * we / z_e

    dn_dxi <- numeric(length(exc_idx))
    ok <- is.finite(z_raw) & z_raw >= 1e-6
    dn_dxi[ok] <- we[ok] / z_e[ok] - we[ok]^2 * .psi1(xi_e[ok] * we[ok])
    # masked points (outside the support, so xi_e != 0 there)
    if (any(!ok)) {
      dn_dxi[!ok] <- -log(z_e[!ok]) / xi_e[!ok]^2 +
        (1 + 1 / xi_e[!ok]) * we[!ok] / z_e[!ok]
    }
    g_xi[exc_idx] <- g_xi[exc_idx] + dn_dxi
  }

  list(value = value,
       grad  = c(as.numeric(crossprod(X_mu,    g_mu)),
                 as.numeric(crossprod(X_sigma, g_lsig)),
                 as.numeric(crossprod(X_xi,    g_xi))))
}

# Smooth elastic-net penalty value and gradient for coordinate vectors.
.penalty_value_grad <- function(par, pv, eps_l1 = 1e-10) {
  k <- which(pv$lam > 0)
  grad <- numeric(length(par))
  if (length(k) == 0L) return(list(value = 0, grad = grad))
  g <- par[k]
  value <- sum(pv$lam[k] * (pv$alp[k] * sqrt(g^2 + eps_l1) +
                              0.5 * (1 - pv$alp[k]) * g^2))
  grad[k] <- pv$lam[k] * (pv$alp[k] * g / sqrt(g^2 + eps_l1) +
                            (1 - pv$alp[k]) * g)
  list(value = value, grad = grad)
}

# Cached objective for optim(). fn computes only the value, since optim()
# calls it at every line-search trial (many of which fall outside the
# support); gr computes value and gradient and caches both, so fn at an
# accepted point is free.
.objective_factory <- function(dm, y, threshold, pv, eps_l1 = 1e-10,
                               obs_per_year = 365.25, shape_lower = -Inf) {
  v_par <- NULL; v_val <- NULL
  g_par <- NULL; g_val <- NULL
  fn <- function(par) {
    if (!is.null(g_par) && identical(par, g_par)) return(g_val$value)
    if (!is.null(v_par) && identical(par, v_par)) return(v_val)
    core <- .nhpp_eval(par, dm, y, threshold, obs_per_year, grad = FALSE,
                       shape_lower = shape_lower)
    val <- if (core$value >= 1e9) 1e9 else
      core$value + .penalty_value_grad(par, pv, eps_l1)$value
    v_par <<- par; v_val <<- val
    val
  }
  gr <- function(par) {
    if (!is.null(g_par) && identical(par, g_par)) return(g_val$grad)
    core <- .nhpp_eval(par, dm, y, threshold, obs_per_year, grad = TRUE,
                       shape_lower = shape_lower)
    pen  <- .penalty_value_grad(par, pv, eps_l1)
    value <- if (core$value >= 1e9) 1e9 else core$value + pen$value
    g_val <<- list(value = value, grad = core$grad + pen$grad)
    g_par <<- par
    g_val$grad
  }
  list(fn = fn, gr = gr)
}

# KKT-based stationarity measure for the smoothed elastic-net objective.
# For penalized coordinates numerically at zero (|theta| < active_tol), the
# subgradient condition |d(-loglik + ridge)/d theta| <= lambda * alpha is
# checked; every other coordinate must have a near-zero gradient.
.kkt_violation <- function(par, grad_total, pv, active_tol, eps_l1 = 1e-10) {
  if (any(!is.finite(grad_total))) return(Inf)
  v <- abs(grad_total)
  at_zero <- pv$lam > 0 & pv$alp > 0 & abs(par) < active_tol
  if (any(at_zero)) {
    l1_part <- pv$lam * pv$alp * par / sqrt(par^2 + eps_l1)
    g_smooth <- grad_total - l1_part
    v[at_zero] <- pmax(0, abs(g_smooth[at_zero]) -
                         pv$lam[at_zero] * pv$alp[at_zero])
  }
  max(v)
}

# Linear map for the lower bound on the shape parameter. With a shape design
# made of an intercept and at most one covariate x, xi_t >= shape_lower for
# every t holds iff it holds at the rows where x is smallest and largest, so
# v = A beta_xi (shape at those rows) turns the constraint into box bounds
# v >= shape_lower. Returns NULL when there is no bound or the design has
# more shape covariates (the bound is then enforced only as a barrier).
.shape_bound_map <- function(dm, shape_lower) {
  if (!is.finite(shape_lower)) return(NULL)
  X    <- dm$X_xi
  p_xi <- ncol(X)
  if (p_xi > 2L || any(X[, 1L] != 1)) return(NULL)
  rows <- if (p_xi == 1L) 1L else c(which.min(X[, 2L]), which.max(X[, 2L]))
  A <- X[rows, , drop = FALSE]
  if (abs(det(A)) < 1e-12) return(NULL)
  list(A = A, Ainv = solve(A),
       idx = ncol(dm$X_mu) + ncol(dm$X_sigma) + seq_len(p_xi),
       lower = shape_lower)
}

# KKT multipliers of the shape block under the bound. The gradient is mapped
# to the bounded coordinates v (h = Ainv' g); a coordinate at its bound must
# have h >= 0 (its multiplier), an interior one h = 0. A penalized shape
# covariate at zero contributes the subgradient lambda * alpha * s,
# s in [-1, 1]. The violation max_j viol_j(s) is convex and piecewise linear
# in s, so its minimum is attained at an endpoint, at a root of some h_j(s),
# or where two pieces cross; all such candidates are evaluated exactly (a
# grid fails when lambda * w is large, as with adaptive weights).
# Returns the violation, the multipliers h at the best s, and the bound flags.
.shape_kkt <- function(par, grad_total, pv, active_tol, bmap,
                       eps_l1 = 1e-10) {
  S <- bmap$idx
  v <- drop(bmap$A %*% par[S])
  at_bound <- v - bmap$lower < 1e-7
  l1   <- pv$lam[S] * pv$alp[S] * par[S] / sqrt(par[S]^2 + eps_l1)
  kink <- pv$lam[S] > 0 & pv$alp[S] > 0 & abs(par[S]) < active_tol
  base <- grad_total[S] - l1
  base[!kink] <- base[!kink] + l1[!kink]          # smooth part off the kink
  h0 <- drop(crossprod(bmap$Ainv, base))
  e  <- numeric(length(S))
  e[kink] <- pv$lam[S][kink] * pv$alp[S][kink]
  hc <- drop(crossprod(bmap$Ainv, e))
  cand <- 0
  if (any(kink)) {
    cand <- c(-1, 0, 1)
    nz <- abs(hc) > 0
    cand <- c(cand, -h0[nz] / hc[nz])
    m <- length(h0)
    for (i in seq_len(m)) for (j in seq_len(m)) if (i < j)
      for (sg in c(1, -1)) {
        den <- hc[i] - sg * hc[j]
        if (abs(den) > 0) cand <- c(cand, (sg * h0[j] - h0[i]) / den)
      }
    cand <- unique(pmin(1, pmax(-1, cand)))
  }
  viol <- function(s) {
    h <- h0 + s * hc
    max(ifelse(at_bound, pmax(0, -h), abs(h)))
  }
  vals <- vapply(cand, viol, numeric(1L))
  s <- cand[which.min(vals)]
  list(violation = min(vals), h = h0 + s * hc, at_bound = at_bound)
}

# KKT violation under the shape bound: .kkt_violation() outside the shape
# block, .shape_kkt() inside it.
.kkt_violation_bounded <- function(par, grad_total, pv, active_tol, bmap,
                                   eps_l1 = 1e-10) {
  if (is.null(bmap)) return(.kkt_violation(par, grad_total, pv, active_tol, eps_l1))
  if (any(!is.finite(grad_total))) return(Inf)
  S <- bmap$idx
  v <- drop(bmap$A %*% par[S])
  if (!any(v - bmap$lower < 1e-7))
    return(.kkt_violation(par, grad_total, pv, active_tol, eps_l1))
  # The location and scale intercepts are never in the shape block, so
  # `other` is never empty.
  other <- setdiff(seq_along(par), S)
  v_other <- .kkt_violation(par[other], grad_total[other],
                            list(lam = pv$lam[other], alp = pv$alp[other]),
                            active_tol, eps_l1)
  max(v_other, .shape_kkt(par, grad_total, pv, active_tol, bmap, eps_l1)$violation)
}


#' Penalized negative log-likelihood for the NHPP model
#'
#' Evaluates the negative log-likelihood of the non-homogeneous Poisson
#' process (point-process) representation of threshold exceedances, plus a
#' smoothed elastic-net penalty on the penalized coefficients.
#'
#' @param par Numeric vector of parameters: c(beta_mu, beta_sigma, beta_xi).
#' @param dm Design matrix list from \code{\link{build_design_matrices}}.
#' @param y Numeric vector of observations.
#' @param threshold Numeric scalar. The extreme value threshold u.
#' @param lambda Penalty strength. Either a scalar or a vector
#'   \code{c(mu=, sigma=, xi=)} (named, or unnamed in that order).
#' @param alpha Elastic-net mixing parameter in [0,1]. 1 = LASSO, 0 = ridge.
#'   Either a scalar or a vector \code{c(mu=, sigma=, xi=)}.
#' @param pen_xi Logical. Should the shape parameter covariates be penalized?
#' @param eps_l1 Small positive constant for smooth L1 approximation.
#' @param obs_per_year Number of observations per year (e.g. 365.25 for daily).
#' @param penalty_weights Optional non-negative numeric vector of length
#'   \code{length(par)} multiplying \code{lambda} coordinate by coordinate
#'   (e.g. adaptive-LASSO weights). \code{NULL} (default) means unit weights.
#' @param shape_lower Lower bound for the shape parameter at every period;
#'   parameter vectors with some \eqn{\xi_t} below it return \code{1e9}.
#'   Default \code{-Inf} (no bound).
#'
#' @details The integrated intensity is
#'   \eqn{\Lambda = n_y^{-1}\sum_t [1 + \xi_t (u - \mu_t)/\sigma_t]_+^{-1/\xi_t}},
#'   so that, when \eqn{\xi_t < 0} and the upper endpoint
#'   \eqn{\mu_t - \sigma_t/\xi_t} lies below \eqn{u}, period \eqn{t}
#'   contributes zero (the intensity vanishes above the threshold).
#'
#' @return Scalar. The penalized negative log-likelihood value. Parameter
#'   vectors outside the point-process support (an exceedance beyond the
#'   upper endpoint, or a threshold below the lower endpoint) return
#'   \code{1e9}.
#'
#' @examples
#' set.seed(1)
#' df <- data.frame(y = c(rexp(300), runif(30, 5, 10)), x = rnorm(330))
#' dm <- build_design_matrices(df, loc_vars = "x")
#' par <- c(6, 0.1, log(1.5), 0.1)
#' pp_nllh(par, dm, df$y, threshold = 4, lambda = 0)
#' pp_nllh(par, dm, df$y, threshold = 4, lambda = 1)
#'
#' @export
pp_nllh <- function(par, dm, y, threshold,
                    lambda = 0.1, alpha = 0.5,
                    pen_xi = TRUE, eps_l1 = 1e-10,
                    obs_per_year = 365.25,
                    penalty_weights = NULL,
                    shape_lower = -Inf) {
  core <- .nhpp_eval(par, dm, y, threshold, obs_per_year, grad = FALSE,
                     shape_lower = shape_lower)
  if (core$value >= 1e9) return(1e9)
  pv <- .penalty_vectors(dm, lambda, alpha, pen_xi, penalty_weights)
  core$value + .penalty_value_grad(par, pv, eps_l1)$value
}


#' Analytical gradient of the penalized negative log-likelihood
#'
#' @inheritParams pp_nllh
#'
#' @return Numeric vector of length \code{length(par)}.
#'
#' @examples
#' set.seed(1)
#' df <- data.frame(y = c(rexp(300), runif(30, 5, 10)), x = rnorm(330))
#' dm <- build_design_matrices(df, loc_vars = "x")
#' pp_grad(c(6, 0.1, log(1.5), 0.1), dm, df$y, threshold = 4, lambda = 0)
#'
#' @export
pp_grad <- function(par, dm, y, threshold,
                    lambda = 0.1, alpha = 0.5,
                    pen_xi = TRUE, eps_l1 = 1e-10,
                    obs_per_year = 365.25,
                    penalty_weights = NULL,
                    shape_lower = -Inf) {
  core <- .nhpp_eval(par, dm, y, threshold, obs_per_year, grad = TRUE,
                     shape_lower = shape_lower)
  pv <- .penalty_vectors(dm, lambda, alpha, pen_xi, penalty_weights)
  core$grad + .penalty_value_grad(par, pv, eps_l1)$grad
}
