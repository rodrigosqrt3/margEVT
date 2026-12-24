# =============================================================================
# fit.R
# Core optimizer and S3 class constructor for nhpp_fit objects.
#
# Contents:
#   - new_nhpp_fit()       : S3 constructor (internal)
#   - .penalized_index()   : penalized coordinates of a design (internal)
#   - .warmstart()         : proximal coordinate warm start (internal)
#   - .fit_at_lambda()     : fit at a fixed lambda (internal workhorse)
#   - .adaptive_weights()  : adaptive-LASSO weights (internal)
#   - fit_nhpp()           : main user-facing fitting function
#   - print.nhpp_fit(), coef.nhpp_fit()
# =============================================================================

.optim_nhpp <- function(...) {
  stats::optim(...)
}

# -----------------------------------------------------------------------------
# S3 constructor - internal
# -----------------------------------------------------------------------------
new_nhpp_fit <- function(par, par_oper, dm, threshold, nllh_pen, nllh_raw,
                         nllh_oper,
                         lambda, alpha, penalty, penalize_shape,
                         lambda_scaling, hessian, fitted, fitted_oper,
                         obs_per_year, active_tol,
                         converged, n_exc,
                         penalty_weights = NULL, weights_source = "none",
                         kkt = NA_real_, path = NULL, y = NULL,
                         grad_tol = 5e-4, adaptive_gamma = 1,
                         shape_lower = -Inf, shape_at_bound = FALSE,
                         scaling = "none", refit = FALSE,
                         par_penalized = NULL, active_set = NULL,
                         call = NULL, solver = "bfgs",
                         response = "y", formula = NULL,
                         standardize = FALSE, x_scale = NULL) {
  structure(
    list(
      par             = par,
      par_oper        = par_oper,
      dm              = dm,
      threshold       = threshold,
      nllh_pen        = nllh_pen,
      nllh_raw        = nllh_raw,
      nllh_oper       = nllh_oper,
      lambda          = lambda,
      alpha           = alpha,
      penalty         = penalty,
      penalize_shape  = penalize_shape,
      lambda_scaling  = lambda_scaling,
      hessian         = hessian,
      fitted          = fitted,
      fitted_oper     = fitted_oper,
      obs_per_year    = obs_per_year,
      active_tol      = active_tol,
      converged       = converged,
      n_exc           = n_exc,
      penalty_weights = penalty_weights,
      weights_source  = weights_source,
      kkt             = kkt,
      path            = path,
      y               = y,
      grad_tol        = grad_tol,
      adaptive_gamma  = adaptive_gamma,
      shape_lower     = shape_lower,
      shape_at_bound  = shape_at_bound,
      scaling         = scaling,
      refit           = refit,
      par_penalized   = par_penalized,
      active_set      = active_set,
      call            = call,
      solver          = solver,
      response        = response,
      formula         = formula,
      standardize     = standardize,
      x_scale         = x_scale
    ),
    class = "nhpp_fit"
  )
}

# Penalized coordinates of the full parameter vector.
.penalized_index <- function(dm, penalize_shape) {
  p_mu  <- ncol(dm$X_mu)
  p_sig <- ncol(dm$X_sigma)
  c(dm$idx_pen_mu,
    p_mu + dm$idx_pen_sigma,
    if (isTRUE(penalize_shape)) p_mu + p_sig + dm$idx_pen_xi else integer(0L))
}

# Design restricted to the coordinates `keep` of the full parameter vector
# (intercepts and unpenalized columns are always kept by the caller).
.subset_design <- function(dm, keep) {
  p_mu  <- ncol(dm$X_mu)
  p_sig <- ncol(dm$X_sigma)
  k_mu  <- keep[keep <= p_mu]
  k_sig <- keep[keep > p_mu & keep <= p_mu + p_sig] - p_mu
  k_xi  <- keep[keep > p_mu + p_sig] - p_mu - p_sig
  list(
    X_mu          = dm$X_mu[, k_mu, drop = FALSE],
    X_sigma       = dm$X_sigma[, k_sig, drop = FALSE],
    X_xi          = dm$X_xi[, k_xi, drop = FALSE],
    idx_pen_mu    = which(k_mu %in% dm$idx_pen_mu),
    idx_pen_sigma = which(k_sig %in% dm$idx_pen_sigma),
    idx_pen_xi    = which(k_xi %in% dm$idx_pen_xi)
  )
}

# Standardization of the penalized coefficients (as in glmnet): each
# penalized column of the design is divided by its standard deviation
# (denominator n), so that the penalty, the activity tolerance and the KKT
# check refer to the effect of one standard deviation and do not depend on
# the units of the covariates. Intercepts and unpenalized (free) columns keep
# scale 1, as does a constant penalized column. Returns one scale per
# parameter; coefficients on the original scale are theta_k / s_k.
.design_scales <- function(dm, penalize_shape) {
  p_mu  <- ncol(dm$X_mu)
  p_sig <- ncol(dm$X_sigma)
  X <- cbind(dm$X_mu, dm$X_sigma, dm$X_xi)
  s <- rep(1, ncol(X))
  for (k in .penalized_index(dm, penalize_shape)) {
    x  <- X[, k]
    sk <- sqrt(mean((x - mean(x))^2))
    if (is.finite(sk) && sk > 0) s[k] <- sk
  }
  s
}

# Design with column k divided by s_k (parameters theta_k = beta_k * s_k).
.scale_design <- function(dm, s) {
  p_mu  <- ncol(dm$X_mu)
  p_sig <- ncol(dm$X_sigma)
  p_xi  <- ncol(dm$X_xi)
  sc <- function(X, sk) if (all(sk == 1)) X else sweep(X, 2L, sk, "/")
  dm$X_mu    <- sc(dm$X_mu,    s[seq_len(p_mu)])
  dm$X_sigma <- sc(dm$X_sigma, s[p_mu + seq_len(p_sig)])
  dm$X_xi    <- sc(dm$X_xi,    s[p_mu + p_sig + seq_len(p_xi)])
  dm
}

# Parameter scales for optim(): s_k = 1 / sqrt(|H_kk|), with H_kk the
# diagonal curvature of the unpenalized negative log-likelihood at `par`,
# from the analytical Hessian (forward differences of the gradient where the
# compiled Hessian is not available).
# BFGS starts from the identity in the scaled coordinates, so a step of the
# right size is tried first instead of being cut back many times in the line
# search. Returns NULL (no scaling) if the curvature cannot be computed.
.par_scale <- function(par, dm, y, threshold, obs_per_year,
                       shape_lower = -Inf) {
  h <- tryCatch(.nhpp_hessian(par, dm, y, threshold, obs_per_year, shape_lower),
                error = function(e) NULL)
  if (!is.null(h) && all(is.finite(h$hessian))) {
    d <- abs(diag(h$hessian))
    if (all(is.finite(d)) && any(d > 0)) {
      d <- pmax(d, 1e-10 * max(d))
      return(1 / sqrt(d))
    }
  }
  # Fallback: forward differences of the analytical gradient.
  ev <- function(p) .nhpp_eval(p, dm, y, threshold, obs_per_year, grad = TRUE,
                               shape_lower = shape_lower)
  e0 <- ev(par)
  if (!is.finite(e0$value) || e0$value >= 1e9 || any(!is.finite(e0$grad)))
    return(NULL)
  d <- vapply(seq_along(par), function(k) {
    h <- 1e-4 * max(1, abs(par[k]))
    p <- par
    p[k] <- p[k] + h
    e <- ev(p)
    if (!is.finite(e$value) || e$value >= 1e9) return(NA_real_)
    (e$grad[k] - e0$grad[k]) / h
  }, numeric(1L))
  d <- abs(d)
  if (any(!is.finite(d)) || all(d == 0)) return(NULL)
  d <- pmax(d, 1e-10 * max(d))
  1 / sqrt(d)
}

# -----------------------------------------------------------------------------
# .warmstart() - proximal coordinate warm start
# Soft thresholds use the coordinate-specific penalty lambda_k * alpha_k, so
# block-specific and weighted penalties are respected.
# -----------------------------------------------------------------------------
.warmstart <- function(init, dm, y, threshold, lambda, alpha,
                       penalize_shape, n_passes = 5L, step = 0.01,
                       obs_per_year = 365.25, penalty_weights = NULL,
                       shape_lower = -Inf) {

  if (all(lambda == 0)) return(init)

  pv  <- .penalty_vectors(dm, lambda, alpha, penalize_shape, penalty_weights)
  idx <- which(pv$lam > 0)
  if (length(idx) == 0L) return(init)

  obj <- .objective_factory(dm, y, threshold, pv, obs_per_year = obs_per_year,
                            shape_lower = shape_lower)
  par <- init
  f0  <- obj$fn(par)

  for (pass in seq_len(n_passes)) {
    full_grad <- obj$gr(par)
    for (j in idx) {
      par_new    <- par
      par_new[j] <- par[j] - step * full_grad[j]
      par_new[j] <- sign(par_new[j]) *
        max(0, abs(par_new[j]) - pv$lam[j] * pv$alp[j] * step)
      f_new <- obj$fn(par_new)
      if (is.finite(f_new) && f_new < f0) {
        par <- par_new
        f0  <- f_new
      }
    }
  }
  par
}

# -----------------------------------------------------------------------------
# .fit_at_lambda() - internal workhorse
# Fits the model at a fixed lambda. BFGS is tried first; if the KKT check
# fails, L-BFGS-B and a final BFGS restart are attempted. With a finite
# `shape_lower` (and a shape design with at most one covariate), the
# fallbacks are L-BFGS-B runs in the box parametrization of the shape bound
# (see .shape_bound_map()). Convergence is declared only when the KKT
# violation (scaled by the exceedance count) is below `grad_tol`.
# -----------------------------------------------------------------------------
.fit_at_lambda <- function(dm, y, threshold, lambda, alpha,
                           penalize_shape, init = NULL,
                           maxit = 10000L, calc_hessian = FALSE,
                           obs_per_year = 365.25, penalty_weights = NULL,
                           grad_tol = 5e-4, active_tol = 1e-2,
                           shape_lower = -Inf, parscale = NULL,
                           solver = "bfgs") {

  p_mu  <- ncol(dm$X_mu)
  p_sig <- ncol(dm$X_sigma)
  p_xi  <- ncol(dm$X_xi)

  if (is.null(init)) {
    y_exc <- y[y > threshold]
    init  <- rep(0, p_mu + p_sig + p_xi)
    if (length(y_exc) > 0L) {
      init[1L]        <- mean(y_exc)
      init[p_mu + 1L] <- log(max(stats::sd(y_exc), 0.1, na.rm = TRUE))
    }
  }

  pv  <- .penalty_vectors(dm, lambda, alpha, penalize_shape, penalty_weights)
  obj <- .objective_factory(dm, y, threshold, pv, obs_per_year = obs_per_year,
                            shape_lower = shape_lower)
  bmap <- .shape_bound_map(dm, shape_lower)
  n_exc   <- sum(y > threshold)
  tol_abs <- grad_tol * max(1, n_exc)

  finish <- function(res) {
    if (is.null(res) || any(!is.finite(res$par)) || !is.finite(res$value) ||
        res$value >= 1e9) return(NULL)
    res$kkt <- .kkt_violation_bounded(res$par, obj$gr(res$par), pv,
                                      active_tol, bmap)
    res
  }

  # Parameter scaling for optim() (see .par_scale()). In the box
  # parametrization the bounded coordinates are shape values, which take the
  # scale of the shape intercept.
  ps_q <- parscale
  if (!is.null(parscale) && !is.null(bmap)) ps_q[bmap$idx] <- parscale[bmap$idx[1L]]
  with_scale <- function(control, ps) {
    if (!is.null(ps)) control$parscale <- ps
    control
  }

  run <- function(start, method) {
    control <- if (method == "BFGS")
      list(maxit = maxit, reltol = 1e-10) else
        list(maxit = maxit, factr = 1e7, pgtol = 0)
    control <- with_scale(control, parscale)
    finish(tryCatch(
      .optim_nhpp(start, obj$fn, gr = obj$gr, method = method,
                  control = control),
      error = function(e) NULL))
  }

  # L-BFGS-B in the box parametrization v = A beta_xi >= shape_lower.
  run_bounded <- function(start) {
    S <- bmap$idx
    to_beta <- function(q) { q[S] <- drop(bmap$Ainv %*% q[S]); q }
    q0 <- start
    q0[S] <- pmax(drop(bmap$A %*% start[S]), bmap$lower)
    lower <- rep(-Inf, length(start))
    lower[S] <- bmap$lower
    res <- tryCatch(
      .optim_nhpp(q0, function(q) obj$fn(to_beta(q)),
                  gr = function(q) {
                    g <- obj$gr(to_beta(q))
                    g[S] <- drop(crossprod(bmap$Ainv, g[S]))
                    g
                  },
                  method = "L-BFGS-B", lower = lower,
                  control = with_scale(list(maxit = maxit, factr = 1e3,
                                            pgtol = 0), ps_q)),
      error = function(e) NULL)
    if (!is.null(res)) res$par <- stats::setNames(to_beta(res$par), names(start))
    finish(res)
  }

  # Active-set solver for the shape bound: the bounded coordinates v at their
  # bound are fixed there and all other coordinates are optimized by BFGS
  # (which handles the smoothed L1 kink far better than L-BFGS-B). The active
  # set is then updated - a bound coordinate with a negative derivative is
  # released, a free one that reached the bound is added - and the problem
  # re-solved, at most four times.
  run_active <- function(start) {
    S <- bmap$idx
    to_beta <- function(q) { q[S] <- drop(bmap$Ainv %*% q[S]); q }
    q <- start
    q[S] <- pmax(drop(bmap$A %*% start[S]), bmap$lower)
    act <- q[S] - bmap$lower < 1e-6
    best <- NULL
    restarted <- FALSE
    for (it in seq_len(4L)) {
      q[S][act] <- bmap$lower
      free <- setdiff(seq_along(q), S[act])
      full <- function(z) { qq <- q; qq[free] <- z; qq }
      fn <- function(z) obj$fn(to_beta(full(z)))
      gr <- function(z) {
        g <- obj$gr(to_beta(full(z)))
        g[S] <- drop(crossprod(bmap$Ainv, g[S]))
        g[free]
      }
      r <- tryCatch(.optim_nhpp(q[free], fn, gr, method = "BFGS",
                                control = with_scale(
                                  list(maxit = maxit, reltol = 1e-10),
                                  if (is.null(ps_q)) NULL else ps_q[free])),
                    error = function(e) NULL)
      if (is.null(r) || !is.finite(r$value) || r$value >= 1e9) break
      q[free] <- r$par
      cand <- finish(list(par = stats::setNames(to_beta(q), names(start)),
                          value = r$value, convergence = r$convergence))
      if (!is.null(cand) && (is.null(best) || cand$kkt < best$kkt)) best <- cand
      if (ok(cand)) break
      # multipliers at the subgradient that best satisfies the conditions
      pb <- to_beta(q)
      h <- .shape_kkt(pb, obj$gr(pb), pv, active_tol, bmap)$h
      release <- act & h < 0
      add <- !act & (q[S] - bmap$lower < 1e-6)
      if (!any(release) && !any(add)) {
        # same active set: one BFGS restart from here (fresh Hessian) to
        # polish a solution that stopped just short of the KKT tolerance
        if (isTRUE(restarted)) break
        restarted <- TRUE
      }
      act <- (act & !release) | add
    }
    best
  }

  ok <- function(res) !is.null(res) && res$kkt <= tol_abs
  # A start at (or numerically on) the shape bound - the usual case along a
  # regularization path or in bootstrap refits once the bound is active -
  # goes straight to the active-set solver: unconstrained BFGS would spend
  # its iterations against the barrier before failing the KKT check.
  at_bound <- function(p) !is.null(bmap) &&
    any(drop(bmap$A %*% p[bmap$idx]) - bmap$lower < 1e-6)
  res1 <- res2 <- res3 <- NULL
  # Proximal Newton first when requested; BFGS and its fallbacks only if it
  # does not apply or does not pass the KKT check.
  if (identical(solver, "newton"))
    res1 <- finish(tryCatch(
      .prox_newton(init, dm, y, threshold, pv, obs_per_year, shape_lower,
                   bmap, tol_abs, active_tol,
                   max_iter = as.integer(min(maxit, 200L))),
      error = function(e) NULL))
  if (ok(res1)) {
    # done
  } else if (at_bound(init)) {
    res1 <- run_active(init)
  } else {
    res1 <- run(init, "BFGS")
  }
  if (!ok(res1)) {
    start2 <- if (!is.null(res1)) res1$par else init
    if (is.null(bmap)) {
      # BFGS restart first (fresh Hessian approximation), then L-BFGS-B
      res2 <- if (!is.null(res1)) run(start2, "BFGS") else NULL
      if (!ok(res2))
        res3 <- run(if (!is.null(res2)) res2$par else start2, "L-BFGS-B")
    } else {
      res2 <- if (at_bound(init)) run_bounded(start2) else run_active(start2)
      if (!ok(res2))
        res3 <- run_bounded(res2$par %||% start2)
    }
  }
  attempts <- Filter(Negate(is.null), list(res1, res2, res3))

  if (length(attempts) == 0L)
    return(list(converged = FALSE, par = init,
                nllh_pen = NA_real_, nllh_raw = NA_real_,
                hessian = NULL, kkt = NA_real_))

  kkts <- vapply(attempts, `[[`, numeric(1L), "kkt")
  best <- attempts[[which.min(kkts)]]
  par_hat <- best$par

  nllh_raw <- pp_nllh(par_hat, dm, y, threshold,
                      lambda = 0, alpha = alpha,
                      pen_xi = penalize_shape,
                      obs_per_year = obs_per_year)

  list(
    converged = best$kkt <= tol_abs,
    par       = par_hat,
    nllh_pen  = best$value,
    nllh_raw  = nllh_raw,
    hessian   = if (calc_hessian)
      stats::optimHess(par_hat, obj$fn, obj$gr) else NULL,
    kkt       = best$kkt / max(1, n_exc)
  )
}

# -----------------------------------------------------------------------------
# .adaptive_weights() - adaptive-LASSO weights w_k = 1 / |theta_init_k|^gamma
# The initial estimate is the unpenalized MLE; if it fails the KKT check, a
# light ridge fit (alpha = 0) is used with increasing strength.
# -----------------------------------------------------------------------------
.adaptive_weights <- function(dm, y, threshold, init, penalize_shape,
                              obs_per_year, gamma = 1, floor_abs = 1e-4,
                              maxit = 10000L, grad_tol = 5e-4,
                              active_tol = 1e-2,
                              ridge_lambdas = c(0.1, 1, 10),
                              shape_lower = -Inf, parscale = NULL,
                              solver = "bfgs") {
  pen_idx <- .penalized_index(dm, penalize_shape)
  base <- .fit_at_lambda(dm, y, threshold, lambda = 0, alpha = 1,
                         penalize_shape = penalize_shape, init = init,
                         maxit = maxit, obs_per_year = obs_per_year,
                         grad_tol = grad_tol, active_tol = active_tol,
                         shape_lower = shape_lower, parscale = parscale,
                         solver = solver)
  source <- "mle"
  if (!isTRUE(base$converged)) {
    source <- NA_character_
    for (lr in ridge_lambdas) {
      base <- .fit_at_lambda(dm, y, threshold, lambda = lr, alpha = 0,
                             penalize_shape = penalize_shape, init = init,
                             maxit = maxit, obs_per_year = obs_per_year,
                             grad_tol = grad_tol, active_tol = active_tol,
                             shape_lower = shape_lower, parscale = parscale,
                             solver = solver)
      if (isTRUE(base$converged)) {
        source <- paste0("ridge(lambda=", lr, ")")
        break
      }
    }
  }
  if (is.na(source))
    stop("fit_nhpp: adaptive weights need a convergent initial fit; ",
         "supply numeric `penalty_weights` instead.")
  w <- numeric(length(init))
  w[pen_idx] <- 1 / pmax(abs(base$par[pen_idx]), floor_abs)^gamma
  names(w) <- names(init)
  list(weights = w, source = source)
}

# -----------------------------------------------------------------------------
# fit_nhpp() - main user-facing function
# -----------------------------------------------------------------------------

#' Fit a non-homogeneous point process model for extremes
#'
#' Fits a peaks-over-threshold point process model via penalized maximum
#' likelihood with quasi-Newton optimization and exact analytical gradients.
#' The location, log-scale, and shape parameters are linear in the supplied
#' covariates; seasonal harmonics and other \code{free_vars} are never
#' penalized.
#'
#' Convergence is assessed with the Karush-Kuhn-Tucker (KKT) conditions of
#' the smoothed elastic-net objective: unpenalized and active coordinates
#' must have a near-zero gradient, while penalized coordinates numerically at
#' zero must satisfy the subgradient condition. The violation is scaled by
#' the number of exceedances and compared with \code{grad_tol}.
#'
#' \strong{Formula interface.} \code{fit_nhpp(prec ~ cos1 + sin1 + MEI,
#' data = d, threshold = u, scale = ~ MEI, free = ~ cos1 + sin1)} is
#' equivalent to the character interface with \code{loc_vars = c("cos1",
#' "sin1", "MEI")}, \code{scale_vars = "MEI"} and \code{free_vars =
#' c("cos1", "sin1")}. Terms must be column names of \code{data} (create
#' transformed or interaction columns first); \code{.} stands for every
#' column except the response, and intercepts are always included. The
#' response name is stored in the fit, so later calls such as
#' \code{marginalize()}, the bootstrap functions, \code{refit_nhpp()} and
#' \code{backtest()} accept data with the original response column.
#'
#' When \code{lambda = "bic"}, the regularization path is evaluated on a
#' coarse grid of 40 penalties from \eqn{\lambda_{\max}} down to
#' \eqn{10^{-4}\lambda_{\max}}, where \eqn{\lambda_{\max}} is the smallest
#' penalty at which every penalized coefficient is zero (computed from the
#' score of the model without penalized covariates, as in \pkg{glmnet}),
#' followed by a refined grid around the provisional optimum (or on a
#' user-supplied \code{lambda_grid}). The returned model is the path
#' solution at the selected penalty, so the reported fit is exactly the one
#' scored by the BIC.
#'
#' @param df Either a data frame containing the response and all covariates,
#'   with a column named \code{y} (the observations), or a model formula
#'   for the location parameter, such as \code{prec ~ cos1 + sin1 + MEI},
#'   used together with \code{data}, \code{scale}, \code{shape} and
#'   \code{free} (formula interface, see Details).
#' @param threshold Numeric scalar. The extreme value threshold u.
#' @param loc_vars Character vector of covariate names for the location
#'   parameter. \code{NULL} for stationary location.
#' @param scale_vars Character vector of covariate names for the log-scale
#'   parameter. \code{NULL} for stationary scale.
#' @param shape_vars Character vector of covariate names for the shape
#'   parameter. \code{NULL} for stationary shape.
#' @param free_vars Character vector of covariate names that are never
#'   penalized (e.g. seasonality terms). \code{NULL} by default.
#' @param penalty Character. Penalty type: \code{"none"} (pure MLE),
#'   \code{"lasso"} (L1), \code{"ridge"} (L2), or \code{"elnet"}
#'   (elastic net, requires \code{alpha}).
#' @param alpha Numeric in [0, 1]. Elastic-net mixing parameter.
#'   Only used when \code{penalty = "elnet"}. 1 = LASSO, 0 = ridge.
#'   Scalar or named vector \code{c(mu = , sigma = , xi = )}.
#' @param lambda Numeric scalar or named vector \code{c(mu=, sigma=, xi=)},
#'   or \code{"bic"} to select automatically by BIC along a regularization
#'   path. Ignored when \code{penalty = "none"}.
#' @param penalize_shape Logical. Penalize shape parameter covariates?
#'   Default \code{TRUE}.
#' @param obs_per_year Numeric. Observations per year. E.g. \code{365.25}
#'   for daily data, \code{365.25 / 7} for weekly. Default \code{365.25}.
#' @param active_tol Positive numeric tolerance used for BIC complexity
#'   counting, active-covariate extraction, and default coefficient reporting.
#'   With \code{standardize = TRUE} it applies to the standardized
#'   coefficients (the effect of one standard deviation of the covariate).
#'   Default \code{1e-2}.
#' @param lambda_scaling Character. Scaling used when \code{lambda = "bic"}:
#'   \code{"common"} (default) applies the same scalar lambda to all parameter
#'   blocks; \code{"gradient"} calibrates the scale and shape penalties
#'   relative to the location-block score magnitude at the initial model.
#'   Ignored for numeric \code{lambda}.
#' @param penalty_weights Coordinate weights multiplying \code{lambda}:
#'   \code{"none"} (default, unit weights), \code{"adaptive"} for the adaptive
#'   LASSO with weights \eqn{1/|\tilde\theta_k|^\gamma} computed from an
#'   initial unpenalized fit (ridge fallback), or a non-negative numeric
#'   vector with one entry per parameter (names, if present, must match the
#'   parameter names). Weights of unpenalized coordinates are ignored.
#' @param adaptive_gamma Positive exponent \eqn{\gamma} of the adaptive
#'   weights. Default \code{1}.
#' @param lambda_grid Optional decreasing numeric vector of base penalties
#'   used for BIC selection instead of the default two-phase grid.
#' @param init Optional numeric starting vector, one entry per parameter.
#' @param grad_tol Positive tolerance for the KKT violation divided by the
#'   number of exceedances. Default \code{5e-4}.
#' @param shape_lower Lower bound imposed on the shape parameter
#'   \eqn{\xi_t} at every observation, or \code{-Inf} for no bound. The
#'   default \code{-0.5} restricts estimation to the region in which the
#'   maximum likelihood estimator has its usual asymptotic properties
#'   (Smith, 1985); below \eqn{-1} the point-process likelihood is unbounded.
#'   With a shape design made of an intercept and at most one covariate the
#'   bound is handled exactly (box-constrained optimization, KKT conditions
#'   with multipliers); with more shape covariates it acts as a barrier.
#'   Whether the bound is active at the solution is stored in
#'   \code{shape_at_bound}.
#' @param maxit Integer. Maximum optimizer iterations. Default \code{10000L}.
#' @param calc_hessian Logical. Compute the Hessian of the penalized
#'   objective at the solution? Default \code{FALSE}.
#' @param scaling Parameter scaling for the optimizer: \code{"auto"}
#'   (default) passes \code{optim()} the scales \eqn{1/\sqrt{|H_{kk}|}}, with
#'   \eqn{H_{kk}} the diagonal curvature of the unpenalized negative
#'   log-likelihood at the starting values, computed once per call and used
#'   along the whole regularization path; \code{"none"} reproduces the
#'   unscaled optimization of earlier versions. Scaling changes the path of the
#'   optimizer, not the problem: every reported fit satisfies the same KKT
#'   conditions, and estimates differ only within the optimizer tolerance.
#' @param refit Logical. If \code{TRUE} and a penalty is used, the model is
#'   refitted without penalty on the selected set (penalized coefficients
#'   with \eqn{|\hat\theta_k| \ge} \code{active_tol}; the others are fixed at
#'   zero), as in the relaxed LASSO. The penalty only selects the model and
#'   the reported coefficients are free of the LASSO shrinkage, which biases
#'   return levels towards zero effects. \eqn{\lambda} is selected exactly
#'   as with \code{refit = FALSE}. The penalized solution is kept in
#'   \code{par_penalized}. Default \code{FALSE}.
#' @param solver Optimizer. \code{"newton"} (default): proximal Newton with
#'   the analytical Hessian, the exact elastic-net penalty and coordinate
#'   descent for the penalized quadratic step, as in \pkg{glmnet}; penalized
#'   coefficients reach exact zeros, and a regularization path needs far
#'   fewer likelihood evaluations. It falls back to \code{"bfgs"} where it
#'   does not apply (a bounded shape with shape covariates) or fails the KKT
#'   check. \code{"bfgs"}: quasi-Newton on the smoothed elastic-net
#'   objective, with L-BFGS-B and active-set fallbacks (the default before
#'   0.8.0). Both solve the same problem and every reported fit passes the
#'   same KKT check, so estimates agree within the optimizer tolerance.
#' @param verbose Logical. Print progress during BIC grid search and
#'   convergence warnings. Default \code{TRUE}.
#' @param data Data frame for the formula interface. The response may have
#'   any column name; a column named \code{y} is only allowed when it is the
#'   response.
#' @param scale,shape One-sided formulas for the log-scale and shape
#'   parameters in the formula interface, e.g. \code{~ MEI + TSA};
#'   \code{NULL} (default) or \code{~ 1} for a stationary parameter.
#' @param free One-sided formula (or character vector) of covariates that are
#'   never penalized, e.g. \code{~ cos1 + sin1}; they must appear in the
#'   location, scale or shape formula.
#' @param standardize Logical. If \code{TRUE} (default), as in
#'   \pkg{glmnet}, every penalized covariate column is divided by its
#'   standard deviation before fitting, so that the penalty, the activity
#'   tolerance \code{active_tol} and the KKT check do not depend on the
#'   units of the covariates; coefficients are always returned on the
#'   original scale. \code{lambda}, \code{lambda_grid} and numeric
#'   \code{penalty_weights} then refer to the standardized coefficients.
#'   Intercepts and unpenalized columns are not rescaled, and the setting
#'   has no effect with \code{penalty = "none"}. \code{FALSE} penalizes the
#'   coefficients in the units of the data, as in versions before 0.8.0.
#'
#' @return An object of class \code{nhpp_fit}. Besides the smooth optimizer
#'   solution (\code{par}) and the operational activity-thresholded solution
#'   (\code{par_oper}), it stores the penalty weights, the scaled KKT
#'   violation (\code{kkt}), and, for \code{lambda = "bic"}, the evaluated
#'   regularization path (\code{path}). With \code{refit = TRUE}, \code{par}
#'   and \code{par_oper} hold the refitted coefficients, \code{kkt} and
#'   \code{converged} refer to the refit (and require the penalized fit to
#'   have converged too), \code{nllh_pen} is the penalized objective of the
#'   selection fit, and \code{active_set} flags the selected coordinates.
#'
#' @seealso \code{\link{marginalize}}, \code{\link{bootstrap_coef}},
#'   \code{\link{plot.nhpp_fit}}
#'
#' @examples
#' set.seed(42)
#' n <- 2000
#' df <- data.frame(x1 = rnorm(n), x2 = rnorm(n))
#' df$y <- 10 + 2 * df$x1 + rexp(n, 1 / 3)
#'
#' # Unpenalized stationary-shape model
#' fit0 <- fit_nhpp(df, threshold = 18, loc_vars = c("x1", "x2"),
#'                  penalty = "none", verbose = FALSE)
#' coef(fit0)
#'
#' # The same model with the formula interface
#' fit0f <- fit_nhpp(y ~ x1 + x2, data = df, threshold = 18,
#'                   penalty = "none", verbose = FALSE)
#' all.equal(coef(fit0), coef(fit0f))
#'
#' \donttest{
#' # Adaptive LASSO with BIC-selected penalty
#' fit <- fit_nhpp(df, threshold = 18, loc_vars = c("x1", "x2"),
#'                 penalty = "lasso", lambda = "bic",
#'                 penalty_weights = "adaptive", verbose = FALSE)
#' summary(fit)
#' }
#'
#' @export
fit_nhpp <- function(df, threshold,
                     loc_vars        = NULL,
                     scale_vars      = NULL,
                     shape_vars      = NULL,
                     free_vars       = NULL,
                     penalty         = c("none", "lasso", "ridge", "elnet"),
                     alpha           = 0.5,
                     lambda          = "bic",
                     penalize_shape  = TRUE,
                     obs_per_year    = 365.25,
                     active_tol      = 1e-2,
                     lambda_scaling  = c("common", "gradient"),
                     penalty_weights = "none",
                     adaptive_gamma  = 1,
                     lambda_grid     = NULL,
                     init            = NULL,
                     grad_tol        = 5e-4,
                     shape_lower     = -0.5,
                     maxit           = 10000L,
                     calc_hessian    = FALSE,
                     scaling         = c("auto", "none"),
                     refit           = FALSE,
                     solver          = c("newton", "bfgs"),
                     verbose         = TRUE,
                     data            = NULL,
                     scale           = NULL,
                     shape           = NULL,
                     free            = NULL,
                     standardize     = TRUE) {

  call <- match.call()

  # ---- formula interface -------------------------------------------------------
  formula_info <- NULL
  if (missing(df)) {
    if (is.null(data))
      stop("fit_nhpp: supply a formula and `data`, or a data frame.")
    df <- data
  }
  if (!inherits(df, "formula") && is.character(free) && is.null(free_vars)) {
    # Before 0.7.0, `free = ` partially matched `free_vars`; keep that working.
    free_vars <- free
    free <- NULL
  }
  if (is.character(free)) free <- stats::reformulate(free)
  if (inherits(df, "formula")) {
    if (!is.null(loc_vars) || !is.null(scale_vars) || !is.null(shape_vars) ||
        !is.null(free_vars))
      stop(paste0("fit_nhpp: use either the formula interface (formula, ",
                  "`scale`, `shape`, `free`) or `loc_vars`, `scale_vars`, ",
                  "`shape_vars` and `free_vars`, not both."))
    formula_info <- .parse_nhpp_formula(df, data, scale, shape, free)
    df         <- formula_info$df
    loc_vars   <- formula_info$loc_vars
    scale_vars <- formula_info$scale_vars
    shape_vars <- formula_info$shape_vars
    free_vars  <- formula_info$free_vars
  } else if (!is.null(scale) || !is.null(shape) || !is.null(free)) {
    stop(paste0("fit_nhpp: `scale`, `shape` and `free` belong to the formula ",
                "interface, e.g. fit_nhpp(y ~ x1, data = d, threshold = u, ",
                "scale = ~ x1); with a data frame use `scale_vars`, ",
                "`shape_vars` and `free_vars`."))
  }

  solver <- match.arg(solver)
  if (!is.data.frame(df))
    stop("fit_nhpp: `df` must be a data frame.")
  if (!"y" %in% names(df))
    stop("fit_nhpp: `df` must contain a column named `y` (the response).")
  if (!is.numeric(threshold) || length(threshold) != 1L ||
      !is.finite(threshold))
    stop("fit_nhpp: `threshold` must be a single numeric value that is finite.")
  if (!is.numeric(active_tol) || length(active_tol) != 1L ||
      !is.finite(active_tol) || active_tol <= 0)
    stop("fit_nhpp: `active_tol` must be a single positive numeric value.")
  if (!is.numeric(obs_per_year) || length(obs_per_year) != 1L ||
      !is.finite(obs_per_year) || obs_per_year <= 0)
    stop("fit_nhpp: `obs_per_year` must be a single positive numeric value.")
  if (!is.numeric(maxit) || length(maxit) != 1L ||
      !is.finite(maxit) || maxit < 1)
    stop("fit_nhpp: `maxit` must be a positive integer.")
  if (!is.numeric(grad_tol) || length(grad_tol) != 1L ||
      !is.finite(grad_tol) || grad_tol <= 0)
    stop("fit_nhpp: `grad_tol` must be a single positive numeric value.")
  if (!is.numeric(shape_lower) || length(shape_lower) != 1L ||
      is.na(shape_lower) || shape_lower >= 0)
    stop("fit_nhpp: `shape_lower` must be a single negative value or -Inf.")
  if (!is.numeric(adaptive_gamma) || length(adaptive_gamma) != 1L ||
      !is.finite(adaptive_gamma) || adaptive_gamma <= 0)
    stop("fit_nhpp: `adaptive_gamma` must be a single positive numeric value.")
  if (!is.logical(penalize_shape) || length(penalize_shape) != 1L ||
      is.na(penalize_shape))
    stop("fit_nhpp: `penalize_shape` must be TRUE or FALSE.")
  if (!is.logical(calc_hessian) || length(calc_hessian) != 1L ||
      is.na(calc_hessian))
    stop("fit_nhpp: `calc_hessian` must be TRUE or FALSE.")
  if (!is.logical(verbose) || length(verbose) != 1L || is.na(verbose))
    stop("fit_nhpp: `verbose` must be TRUE or FALSE.")
  if (!is.logical(refit) || length(refit) != 1L || is.na(refit))
    stop("fit_nhpp: `refit` must be TRUE or FALSE.")
  if (!is.logical(standardize) || length(standardize) != 1L ||
      is.na(standardize))
    stop("fit_nhpp: `standardize` must be TRUE or FALSE.")
  if (!is.null(lambda_grid) &&
      (!is.numeric(lambda_grid) || length(lambda_grid) < 2L ||
       any(!is.finite(lambda_grid)) || any(lambda_grid <= 0)))
    stop("fit_nhpp: `lambda_grid` must contain at least two positive finite values.")

  penalty <- match.arg(penalty)
  lambda_scaling <- match.arg(lambda_scaling)

  y     <- df$y
  if (!is.numeric(y) || any(!is.finite(y)))
    stop("fit_nhpp: `df$y` must contain only finite numeric values.")
  n_exc <- sum(y > threshold, na.rm = TRUE)
  if (n_exc == 0L)
    stop("fit_nhpp: no observations exceed `threshold`.")
  if (n_exc < 5L && verbose)
    warning("fit_nhpp: fewer than 5 exceedances - estimates may be unreliable.")

  alpha <- switch(penalty,
                  none  = 0.5,
                  lasso = 1,
                  ridge = 0,
                  elnet = alpha
  )

  validate_block_control <- function(x, name, lower = -Inf, upper = Inf) {
    if (!is.numeric(x) || any(!is.finite(x)) ||
        length(x) < 1L || !length(x) %in% c(1L, 3L) ||
        any(x < lower) || any(x > upper))
      stop(sprintf(
        "fit_nhpp: `%s` must be a finite scalar or named vector c(mu=, sigma=, xi=).",
        name
      ))
    if (length(x) == 3L) {
      if (is.null(names(x)) || !setequal(names(x), c("mu", "sigma", "xi")))
        stop(sprintf(
          "fit_nhpp: a three-element `%s` vector must be named mu, sigma, and xi.",
          name
        ))
      x <- x[c("mu", "sigma", "xi")]
    }
    x
  }
  alpha <- validate_block_control(alpha, "alpha", lower = 0, upper = 1)

  if (penalty == "none") {
    lambda_resolved <- 0
  } else if (is.numeric(lambda)) {
    lambda_resolved <- validate_block_control(lambda, "lambda", lower = 0)
  } else if (identical(lambda, "bic")) {
    lambda_resolved <- NULL   # will be filled by grid search below
  } else {
    stop("fit_nhpp: `lambda` must be a non-negative numeric value or \"bic\".")
  }

  scaling <- match.arg(scaling)
  dm    <- build_design_matrices(df, loc_vars, scale_vars, shape_vars, free_vars)
  design_values <- unlist(dm[c("X_mu", "X_sigma", "X_xi")], use.names = FALSE)
  if (any(!is.finite(design_values)))
    stop("fit_nhpp: model covariates must contain only finite numeric values.")
  # With finite design matrices, matprod = "default" only adds a NaN scan of
  # the whole matrix before each BLAS product (about 40% of a product on daily
  # records); "blas" gives the same result without it. Restored on exit.
  op_matprod <- options(matprod = "blas")
  on.exit(options(op_matprod), add = TRUE)
  p_mu  <- ncol(dm$X_mu)
  p_sig <- ncol(dm$X_sigma)
  p_xi  <- ncol(dm$X_xi)
  par_names <- c(
    paste0("mu.",    colnames(dm$X_mu)),
    paste0("sigma.", colnames(dm$X_sigma)),
    paste0("xi.",    colnames(dm$X_xi))
  )

  if (is.null(init)) {
    y_exc <- y[y > threshold]
    init  <- rep(0, p_mu + p_sig + p_xi)
    init[1L]        <- mean(y_exc)
    init[p_mu + 1L] <- log(max(stats::sd(y_exc), 0.1, na.rm = TRUE))
  } else {
    if (!is.numeric(init) || length(init) != length(par_names) ||
        any(!is.finite(init)))
      stop(sprintf("fit_nhpp: `init` must be a finite numeric vector of length %d.",
                   length(par_names)))
    if (!is.null(names(init))) {
      if (!setequal(names(init), par_names))
        stop("fit_nhpp: names of `init` must match the model parameter names.")
      init <- init[par_names]
    }
  }
  init <- as.numeric(init)
  names(init) <- par_names

  # Standardization: the optimization below runs on the design with the
  # penalized columns divided by their standard deviations (parameters
  # theta = beta * x_scale); coefficients are mapped back at the end.
  dm_orig <- dm
  x_scale <- if (standardize && penalty != "none")
    .design_scales(dm, penalize_shape) else rep(1, length(par_names))
  names(x_scale) <- par_names
  if (any(x_scale != 1)) {
    dm   <- .scale_design(dm, x_scale)
    init <- init * x_scale
  }
  parscale <- if (scaling == "auto")
    .par_scale(init, dm, y, threshold, obs_per_year, shape_lower) else NULL

  # ---- penalty weights -------------------------------------------------------
  weights_source <- "none"
  pen_weights    <- NULL
  if (is.character(penalty_weights)) {
    if (length(penalty_weights) != 1L ||
        !penalty_weights %in% c("none", "adaptive"))
      stop("fit_nhpp: `penalty_weights` must be \"none\", \"adaptive\", or a numeric vector.")
    if (penalty_weights == "adaptive" && penalty != "none") {
      aw <- .adaptive_weights(dm, y, threshold, init, penalize_shape,
                              obs_per_year, gamma = adaptive_gamma,
                              maxit = maxit, grad_tol = grad_tol,
                              active_tol = active_tol,
                              shape_lower = shape_lower,
                              parscale = parscale, solver = solver)
      pen_weights    <- aw$weights
      weights_source <- paste0("adaptive: ", aw$source)
      if (verbose)
        message("fit_nhpp: adaptive weights from ", aw$source, " fit.")
    }
  } else {
    if (!is.numeric(penalty_weights) ||
        length(penalty_weights) != length(par_names) ||
        any(!is.finite(penalty_weights)) || any(penalty_weights < 0))
      stop(sprintf(
        "fit_nhpp: numeric `penalty_weights` must be %d finite non-negative values.",
        length(par_names)))
    if (!is.null(names(penalty_weights))) {
      if (!setequal(names(penalty_weights), par_names))
        stop("fit_nhpp: names of `penalty_weights` must match the parameter names.")
      penalty_weights <- penalty_weights[par_names]
    }
    pen_weights <- stats::setNames(as.numeric(penalty_weights), par_names)
    weights_source <- "user"
  }

  # ---- lambda selection --------------------------------------------------------
  path <- NULL
  start <- init
  if (is.null(lambda_resolved)) {
    if (verbose)
      message("fit_nhpp: running BIC lambda selection (penalty = '",
              penalty, "')...")
    sel <- .select_lambda_bic(
      dm              = dm,
      y               = y,
      threshold       = threshold,
      alpha           = alpha,
      penalize_shape  = penalize_shape,
      init            = init,
      obs_per_year    = obs_per_year,
      active_tol      = active_tol,
      lambda_scaling  = lambda_scaling,
      maxit           = maxit,
      verbose         = verbose,
      penalty_weights = pen_weights,
      lambda_grid     = lambda_grid,
      grad_tol        = grad_tol,
      shape_lower     = shape_lower,
      parscale        = parscale,
      solver          = solver
    )
    lambda_resolved <- sel$lambda
    start <- sel$par
    path  <- sel$path
    if (verbose)
      message(sprintf("fit_nhpp: selected lambda = %s",
                      paste(sprintf("%s=%.5g", names(lambda_resolved),
                                    lambda_resolved), collapse = ", ")))
  } else if (any(lambda_resolved > 0)) {
    start <- .warmstart(init, dm, y, threshold, lambda_resolved, alpha,
                        penalize_shape, obs_per_year = obs_per_year,
                        penalty_weights = pen_weights,
                        shape_lower = shape_lower)
  }

  res <- .fit_at_lambda(dm, y, threshold,
                        lambda          = lambda_resolved,
                        alpha           = alpha,
                        penalize_shape  = penalize_shape,
                        init            = start,
                        maxit           = maxit,
                        calc_hessian    = calc_hessian,
                        obs_per_year    = obs_per_year,
                        penalty_weights = pen_weights,
                        grad_tol        = grad_tol,
                        active_tol      = active_tol,
                        shape_lower     = shape_lower,
                        parscale        = parscale,
                        solver          = solver)

  par_hat <- res$par
  names(par_hat) <- par_names

  pen_idx_all <- .penalized_index(dm, penalize_shape)
  small <- pen_idx_all[abs(par_hat[pen_idx_all]) < active_tol]

  # Relaxed LASSO: unpenalized refit on the selected coordinates.
  par_penalized <- NULL
  active_set    <- NULL
  do_refit <- isTRUE(refit) && penalty != "none" && length(pen_idx_all) > 0L
  if (do_refit) {
    keep <- setdiff(seq_along(par_hat), small)
    rr <- .fit_at_lambda(.subset_design(dm, keep), y, threshold,
                         lambda          = 0,
                         alpha           = alpha,
                         penalize_shape  = penalize_shape,
                         init            = par_hat[keep],
                         maxit           = maxit,
                         calc_hessian    = calc_hessian,
                         obs_per_year    = obs_per_year,
                         grad_tol        = grad_tol,
                         active_tol      = active_tol,
                         shape_lower     = shape_lower,
                         parscale        = parscale[keep],
                         solver          = solver)
    par_penalized <- par_hat
    par_hat <- stats::setNames(numeric(length(par_hat)), par_names)
    par_hat[keep] <- rr$par
    active_set <- stats::setNames(seq_along(par_hat) %in% keep, par_names)
    res$converged <- isTRUE(res$converged) && isTRUE(rr$converged)
    res$kkt       <- rr$kkt
    res$hessian   <- rr$hessian
    res$nllh_raw  <- rr$nllh_raw
    small <- integer(0L)
  }

  if (!res$converged && verbose)
    warning("fit_nhpp: optimizer did not converge (KKT check failed).")

  par_oper <- par_hat
  if (length(small) > 0L) par_oper[small] <- 0

  # Back to the original scale of the covariates.
  unscale <- function(p) if (is.null(p)) NULL else p / x_scale
  par_hat       <- unscale(par_hat)
  par_oper      <- unscale(par_oper)
  par_penalized <- unscale(par_penalized)
  if (!is.null(path)) path$coef <- sweep(path$coef, 2L, x_scale, "/")
  if (!is.null(res$hessian)) {
    s_h <- if (nrow(res$hessian) == length(x_scale)) x_scale else
      x_scale[active_set]
    res$hessian <- res$hessian * outer(s_h, s_h)
  }
  dm <- dm_orig

  nllh_oper <- pp_nllh(par_oper, dm, y, threshold,
                       lambda = 0, alpha = alpha,
                       pen_xi = penalize_shape,
                       obs_per_year = obs_per_year)

  fitted_from <- function(p) list(
    mu    = as.numeric(dm$X_mu    %*% p[seq_len(p_mu)]),
    sigma = exp(as.numeric(dm$X_sigma %*% p[p_mu + seq_len(p_sig)])),
    xi    = as.numeric(dm$X_xi    %*% p[p_mu + p_sig + seq_len(p_xi)])
  )

  new_nhpp_fit(
    par             = par_hat,
    par_oper        = par_oper,
    dm              = dm,
    threshold       = threshold,
    nllh_pen        = res$nllh_pen,
    nllh_raw        = res$nllh_raw,
    nllh_oper       = nllh_oper,
    lambda          = lambda_resolved,
    alpha           = alpha,
    penalty         = penalty,
    penalize_shape  = penalize_shape,
    lambda_scaling  = lambda_scaling,
    hessian         = res$hessian,
    fitted          = fitted_from(par_hat),
    fitted_oper     = fitted_from(par_oper),
    obs_per_year    = obs_per_year,
    active_tol      = active_tol,
    converged       = res$converged,
    n_exc           = n_exc,
    penalty_weights = pen_weights,
    weights_source  = weights_source,
    kkt             = res$kkt,
    path            = path,
    y               = y,
    grad_tol        = grad_tol,
    adaptive_gamma  = adaptive_gamma,
    shape_lower     = shape_lower,
    shape_at_bound  = is.finite(shape_lower) &&
      min(fitted_from(par_hat)$xi) - shape_lower < 1e-7,
    scaling         = scaling,
    refit           = do_refit,
    par_penalized   = par_penalized,
    active_set      = active_set,
    call            = call,
    solver          = solver,
    response        = if (is.null(formula_info)) "y" else formula_info$response,
    formula         = if (is.null(formula_info)) NULL else formula_info$formula,
    standardize     = any(x_scale != 1),
    x_scale         = x_scale
  )
}

# -----------------------------------------------------------------------------
# S3 methods
# -----------------------------------------------------------------------------

.format_lambda <- function(lambda) {
  if (length(lambda) == 1L) return(sprintf("%.5g", lambda))
  nm <- if (is.null(names(lambda))) c("mu", "sigma", "xi") else names(lambda)
  paste(sprintf("%s=%.5g", nm, lambda), collapse = ", ")
}

#' Print a fitted nhpp_fit model
#'
#' @param x An \code{nhpp_fit} object.
#' @param ... Ignored.
#'
#' @return Invisibly returns \code{x}.
#'
#' @examples
#' set.seed(1)
#' df <- data.frame(y = c(rexp(300), runif(30, 5, 10)), x = rnorm(330))
#' print(fit_nhpp(df, threshold = 4, loc_vars = "x", penalty = "none",
#'                verbose = FALSE))
#'
#' @export
print.nhpp_fit <- function(x, ...) {
  cat("-- nhpp_fit --------------------------------------\n")
  cat(sprintf("  Threshold    : %.4g\n",  x$threshold))
  cat(sprintf("  Penalty      : %s\n",    x$penalty))
  cat(sprintf("  Lambda       : %s\n",    .format_lambda(x$lambda)))
  if (!is.null(x$weights_source) && !identical(x$weights_source, "none"))
    cat(sprintf("  Weights      : %s\n",  x$weights_source))
  cat(sprintf("  Alpha        : %s\n",    .format_lambda(x$alpha)))
  cat(sprintf("  Converged    : %s\n",    x$converged))
  if (isTRUE(x$refit))
    cat("  Refit        : unpenalized on the selected set\n")
  if (identical(x$solver, "newton"))
    cat("  Solver       : proximal Newton\n")
  if (isTRUE(x$shape_at_bound))
    cat(sprintf("  Shape bound  : active (xi >= %.3g)\n", x$shape_lower))
  cat(sprintf("  nllh (raw)   : %.4f\n",  x$nllh_raw))
  cat(sprintf("  nllh (pen)   : %.4f\n",  x$nllh_pen))
  cat(sprintf("  obs/year     : %.2f\n",  x$obs_per_year))
  tol    <- x$active_tol %||% 1e-2
  active <- x$par[.active_parameter_mask(x, tol)]
  cat(sprintf("  Active params: %d of %d\n", length(active), length(x$par)))
  cat("  Coefficients (non-zero):\n")
  print(round(active, 5L))
  invisible(x)
}

#' Extract coefficients of a fitted nhpp_fit model
#'
#' @param object An \code{nhpp_fit} object.
#' @param operational Logical. If \code{TRUE}, return the operational
#'   estimator, in which penalized coefficients below the activity tolerance
#'   are set to zero. Default \code{FALSE} (smooth optimizer solution).
#' @param ... Ignored.
#'
#' @return Named numeric vector of coefficients.
#'
#' @examples
#' set.seed(1)
#' df <- data.frame(y = c(rexp(300), runif(30, 5, 10)), x = rnorm(330))
#' fit <- fit_nhpp(df, threshold = 4, loc_vars = "x", penalty = "none",
#'                 verbose = FALSE)
#' coef(fit)
#'
#' @export
coef.nhpp_fit <- function(object, operational = FALSE, ...) {
  if (isTRUE(operational) && !is.null(object$par_oper)) object$par_oper else
    object$par
}
