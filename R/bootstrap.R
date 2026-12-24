# =============================================================================
# bootstrap.R
# Parametric bootstrap confidence intervals for return levels and coefficients.
#
# Two user-facing functions:
#   - bootstrap_rl()   : CI for return levels
#   - bootstrap_coef() : CI for model coefficients
#
# Both refit at the SAME lambda, penalty weights, and activity tolerance as
# the original fit, starting from the original estimate. The resulting
# intervals are conditional on the selected specification; they do not
# propagate model-selection uncertainty.
#
# Every replicate b draws its random numbers from its own L'Ecuyer-CMRG
# stream, so the results are identical for any number of cores.
#
# Internal workhorse:
#   - .simulate_exceedances() : simulate new exceedances from fitted GPD
#   - .refit_boot()           : refit model on one bootstrap sample
#   - .boot_replicates()      : run the replicates (serially or in parallel)
# =============================================================================

# -----------------------------------------------------------------------------
# .simulate_exceedances()
# Given fitted parameters and exceedance indices, simulate new exceedances
# from the implied GPD via quantile inversion.
# Internal — not exported.
# -----------------------------------------------------------------------------
# GPD scale at the threshold, sigma + xi * (u - mu), at the exceedance times.
.gpd_scale_at_threshold <- function(mu_t, sigma_t, xi_t, threshold, exc_idx) {
  sig_gpd <- sigma_t[exc_idx] + xi_t[exc_idx] * (threshold - mu_t[exc_idx])
  if (any(!is.finite(sig_gpd)) || any(sig_gpd <= 0))
    stop("bootstrap: invalid GPD scale at threshold - check model parameters.")
  sig_gpd
}

.simulate_exceedances <- function(mu_t, sigma_t, xi_t, threshold, exc_idx) {

  xi_e    <- xi_t[exc_idx]
  sig_gpd <- .gpd_scale_at_threshold(mu_t, sigma_t, xi_t, threshold, exc_idx)

  u_unif <- pmin(pmax(stats::runif(length(exc_idx)),
                      .Machine$double.eps),
                 1 - .Machine$double.eps)
  # GPD quantile sigma * expm1(xi E) / xi with E = -log(1 - U) standard
  # exponential, written as sigma * E * expm1(a) / a (a = xi E), which is
  # continuous through xi = 0 (where it is sigma * E).
  E <- -log1p(-u_unif)
  a <- xi_e * E
  ratio <- rep(1, length(a))
  nz <- a != 0
  ratio[nz] <- expm1(a[nz]) / a[nz]
  out <- sig_gpd * E * ratio
  if (any(!is.finite(out)) || any(out < 0))
    stop("bootstrap: generated an invalid GPD excess.")
  out
}

# -----------------------------------------------------------------------------
# .refit_boot()
# Refit the model on new data with the original design and penalty settings.
#   init            : starting values (default: the original estimate)
#   lambda          : penalty level (default: the original one; "bic" re-selects)
#   penalty_weights : NULL keeps the original weights; "adaptive" recomputes
#                     them on `df_boot`.
# Returns an nhpp_fit or NULL on failure.
# Internal — not exported.
# -----------------------------------------------------------------------------
.refit_boot <- function(df_boot, fit, init = fit$par, lambda = fit$lambda,
                        penalty_weights = NULL) {

  dm       <- fit$dm
  loc_vars  <- colnames(dm$X_mu)[colnames(dm$X_mu) != "(Intercept)"]
  sig_vars  <- colnames(dm$X_sigma)[colnames(dm$X_sigma) != "(Intercept)"]
  xi_vars   <- colnames(dm$X_xi)[colnames(dm$X_xi)   != "(Intercept)"]

  loc_vars  <- .null_if_empty(loc_vars)
  sig_vars  <- .null_if_empty(sig_vars)
  xi_vars   <- .null_if_empty(xi_vars)

  # Reconstruct the union of unpenalized columns across all parameter blocks.
  # This preserves mandatory seasonal terms and any user-specified free
  # variables in exactly the same model design used by the original fit.
  free_in_block <- function(X, idx_pen) {
    cols <- colnames(X)
    setdiff(cols, c("(Intercept)", cols[idx_pen]))
  }
  free_vars <- unique(c(
    free_in_block(dm$X_mu, dm$idx_pen_mu),
    free_in_block(dm$X_sigma, dm$idx_pen_sigma),
    free_in_block(dm$X_xi, dm$idx_pen_xi)
  ))
  free_vars    <- .null_if_empty(free_vars)

  if (is.null(penalty_weights))
    penalty_weights <- fit$penalty_weights %||% "none"

  tryCatch(
    fit_nhpp(df_boot, fit$threshold,
             loc_vars        = loc_vars,
             scale_vars      = sig_vars,
             shape_vars      = xi_vars,
             free_vars       = free_vars,
             penalty         = fit$penalty,
             alpha           = fit$alpha,
             lambda          = lambda,
             penalize_shape  = fit$penalize_shape,
             obs_per_year    = fit$obs_per_year,
             active_tol      = fit$active_tol %||% 1e-2,
             lambda_scaling  = fit$lambda_scaling %||% "common",
             penalty_weights = penalty_weights,
             adaptive_gamma  = fit$adaptive_gamma %||% 1,
             init            = init,
             grad_tol        = fit$grad_tol %||% 5e-4,
             shape_lower     = fit$shape_lower %||% -Inf,
             maxit           = 5000L,
             calc_hessian    = FALSE,
             scaling         = fit$scaling %||% "none",
             refit           = isTRUE(fit$refit),
             solver          = fit$solver %||% "bfgs",
             standardize     = isTRUE(fit$standardize),
             verbose         = FALSE),
    error = function(e) NULL
  )
}

#' Refit an NHPP model on new data with the same specification
#'
#' Refits \code{fit} on \code{data} with the same design (location, scale and
#' shape covariates, free columns), penalty, activity tolerance, KKT
#' tolerance, shape bound and \code{refit} setting. By default the penalty level and the penalty
#' weights are those of \code{fit}; \code{lambda = "bic"} re-selects the
#' penalty and \code{penalty_weights = "adaptive"} recomputes adaptive
#' weights on \code{data} (as needed, e.g., in walk-forward validation).
#'
#' @param fit An \code{nhpp_fit} object.
#' @param data Data frame with column \code{y} and every covariate of
#'   \code{fit}.
#' @param lambda Penalty level: the fitted one (default) or \code{"bic"}.
#' @param penalty_weights \code{NULL} keeps the weights of \code{fit};
#'   \code{"adaptive"} recomputes them; a numeric vector supplies new ones.
#' @param init Starting values. Default: the estimate of \code{fit}.
#'
#' @return An \code{nhpp_fit} object, or \code{NULL} if the refit failed.
#'   Check \code{$converged} (the KKT check) before using it.
#'
#' @examples
#' set.seed(1)
#' df <- data.frame(x = rnorm(1500))
#' df$y <- 10 + df$x + rexp(1500, 1 / 3)
#' fit <- fit_nhpp(df, threshold = 18, loc_vars = "x", penalty = "none",
#'                 verbose = FALSE)
#' df2 <- df; df2$y <- 10 + df2$x + rexp(1500, 1 / 3)
#' coef(refit_nhpp(fit, df2))
#'
#' @export
refit_nhpp <- function(fit, data, lambda = fit$lambda, penalty_weights = NULL,
                       init = fit$par) {
  if (!inherits(fit, "nhpp_fit"))
    stop("refit_nhpp: `fit` must be an nhpp_fit object.")
  data <- .with_response(fit, data)
  if (!is.data.frame(data) || !"y" %in% names(data))
    stop("refit_nhpp: `data` must be a data frame with a column `y`.")
  .refit_boot(data, fit, init = init, lambda = lambda,
              penalty_weights = penalty_weights)
}

# -----------------------------------------------------------------------------
# .boot_replicates()
# Runs R parametric bootstrap replicates. `stat(fit_b, df_boot)` returns a
# numeric vector of length `n_stat` or NULL; the result is an R x n_stat
# matrix with NA rows for failed replicates.
# Internal — not exported.
# -----------------------------------------------------------------------------
.boot_replicates <- function(fit, data, R, seed, cores, stat, n_stat,
                             fun_name, occurrence = "fixed") {
  data    <- .with_response(fit, data)
  thr     <- fit$threshold
  exc_idx <- which(data$y > thr)
  # the fitted parameters are used row by row: `data` must be the fitted data
  if (!is.null(fit$y)) {
    if (nrow(data) != length(fit$y))
      stop(sprintf("%s: `data` has %d rows but the model was fitted to %d; supply the data used in the fit.",
                   fun_name, nrow(data), length(fit$y)))
    if (!identical(exc_idx, which(fit$y > thr)))
      warning(sprintf("%s: the exceedances in `data` are not those of the fit; `data` should be the fitted data, in the same order.",
                      fun_name))
  }
  if (length(exc_idx) < 5L)
    stop(sprintf("%s: fewer than 5 exceedances - bootstrap unreliable.",
                 fun_name))

  params  <- predict_params(fit)
  # Fail early, in the calling process, when the GPD scale is invalid.
  .gpd_scale_at_threshold(params$mu, params$sigma, params$xi, thr, exc_idx)

  # occurrence = "simulated": each period has an exceedance with probability
  # 1 - exp(-tau_t / n_y), the point-process probability of at least one point
  # above u, so the number and timing of exceedances are resampled too.
  p_occ <- if (occurrence == "simulated") {
    tau <- .tail_measure_at_level(thr, params$mu, params$sigma, params$xi)
    if (any(!is.finite(tau)))
      stop(sprintf("%s: the threshold lies outside the fitted support.", fun_name))
    -expm1(-tau / fit$obs_per_year)
  } else NULL

  streams <- .rng_streams(R, seed)
  one_replicate <- function(stream) .with_rng_stream(stream, {
    idx <- if (is.null(p_occ)) exc_idx else
      which(stats::runif(length(p_occ)) < p_occ)
    if (length(idx) < 5L) return(NULL)
    excess_sim         <- .simulate_exceedances(params$mu, params$sigma,
                                                params$xi, thr, idx)
    df_boot            <- data
    df_boot$y          <- thr - stats::runif(nrow(data), 0.1, 5)
    df_boot$y[idx]     <- thr + excess_sim
    fit_b <- .refit_boot(df_boot, fit)
    if (is.null(fit_b) || !isTRUE(fit_b$converged)) return(NULL)
    stat(fit_b, df_boot)
  })

  out <- .par_lapply(streams, one_replicate, cores = cores)
  mat <- matrix(NA_real_, nrow = R, ncol = n_stat)
  for (b in seq_len(R))
    if (!is.null(out[[b]])) mat[b, ] <- out[[b]]
  mat
}

.validate_boot_inputs <- function(fit, data, R, level, seed, fun) {
  if (!inherits(fit, "nhpp_fit"))
    stop(sprintf("%s: `fit` must be an nhpp_fit object.", fun))
  if (!is.data.frame(data))
    stop(sprintf("%s: `data` must be a data frame.", fun))
  data <- .with_response(fit, data)
  if (!"y" %in% names(data) || !is.numeric(data$y) ||
      any(!is.finite(data$y)))
    stop(sprintf("%s: `data$y` must contain only finite numeric values.", fun))
  if (!is.numeric(R) || length(R) != 1L || !is.finite(R) || R < 1)
    stop(sprintf("%s: `R` must be a positive integer.", fun))
  if (!is.numeric(level) || length(level) != 1L ||
      !is.finite(level) || level <= 0 || level >= 1)
    stop(sprintf("%s: `level` must lie strictly between 0 and 1.", fun))
  .validate_seed(seed, fun)
  invisible(TRUE)
}


# -----------------------------------------------------------------------------
# Bootstrap-t for return levels marginal over the observed covariate years.
# -----------------------------------------------------------------------------

# Covariates of every complete observed year, stacked in chronological order.
.year_stack <- function(fit, data, n_obs, period, interactions, fixed,
                        year_col) {
  cb <- .covariate_builder(fit, n_obs, period, interactions, fixed)
  if (length(cb$required) == 0L)
    return(list(stack = cb$build(list()), n_years = 1L, varies = FALSE))
  if (!year_col %in% names(data))
    stop(sprintf("bootstrap_rl: column '%s' not found in data.", year_col))
  missing_required <- setdiff(cb$required, names(data))
  if (length(missing_required) > 0L)
    stop("bootstrap_rl: columns missing in `data`: ",
         paste(missing_required, collapse = ", "))
  cols <- unique(c(year_col, cb$required))
  df <- data[stats::complete.cases(data[, cols, drop = FALSE]), cols,
             drop = FALSE]
  blocks <- lapply(sort(unique(df[[year_col]])), function(y) {
    b <- df[df[[year_col]] == y, cb$required, drop = FALSE]
    if (nrow(b) < n_obs) NULL else utils::head(b, n_obs)
  })
  blocks <- blocks[!vapply(blocks, is.null, logical(1L))]
  if (length(blocks) == 0L)
    stop("bootstrap_rl: no complete year of covariates in `data`.")
  list(stack = cb$build_stack(blocks), n_years = length(blocks), varies = TRUE)
}

# Parameters per row for the operational coefficients of `fit`.
.stack_params <- function(theta, X) {
  p_mu <- ncol(X$mu); p_sig <- ncol(X$sigma); p_xi <- ncol(X$xi)
  list(mu    = as.numeric(X$mu %*% theta[seq_len(p_mu)]),
       sigma = exp(as.numeric(X$sigma %*% theta[p_mu + seq_len(p_sig)])),
       xi    = as.numeric(X$xi %*% theta[p_mu + p_sig + seq_len(p_xi)]))
}

# Gradient of G(z), the annual probability averaged over the years of the
# stack, in the coefficients (location, log-scale, shape). NULL below a lower
# endpoint.
.grad_annual_prob <- function(z, p, X, n_obs) {
  w <- (z - p$mu) / p$sigma
  a <- p$xi * w
  s <- 1 + a
  inside <- s > 0
  if (any(!inside & p$xi > 0)) return(NULL)
  tau <- numeric(length(w))
  tau[inside] <- exp(-w[inside] * .log1p_ratio(a[inside]))
  G <- exp(-colSums(matrix(tau, n_obs)) / n_obs)
  k <- -rep(G, each = n_obs) * tau / (n_obs * length(G))
  s[!inside] <- 1
  a[!inside] <- 0
  c(crossprod(X$mu, k / (p$sigma * s)), crossprod(X$sigma, k * w / s),
    crossprod(X$xi, k * w * w * psi_cpp(a, 1L)))
}

# Return levels, delta-method standard errors and, when `cov`, the standard
# error due to the variability of the covariates between years.
.level_and_se <- function(f, y, X, TRs, n_obs, z_hi, tol, cov = FALSE) {
  k <- length(TRs)
  theta <- as.numeric(f$par_oper %||% f$par)
  p <- .stack_params(theta, X)
  z <- .rl_from_params(p, TRs, f$threshold, z_hi, tol, n_obs,
                       with_se = FALSE)$rl
  se_par <- se_cov <- rep(NA_real_, k)
  free <- which(theta != 0)
  H <- .nhpp_hessian(theta, f$dm, y, f$threshold, f$obs_per_year,
                     f$shape_lower %||% -Inf)
  V <- if (is.null(H)) NULL else
    tryCatch(solve(H$hessian[free, free, drop = FALSE]),
             error = function(e) NULL)
  for (i in seq_len(k)) {
    if (!is.finite(z[i])) next
    paths <- marg_paths_cpp(z[i], p$mu, p$sigma, p$xi, n_obs, n_obs, TRUE)
    dGdz <- mean(paths$dG)
    if (!is.finite(dGdz) || dGdz <= 0) next
    if (!is.null(V)) {
      gG <- .grad_annual_prob(z[i], p, X, n_obs)
      if (!is.null(gG)) {
        g <- -gG[free] / dGdz
        v <- drop(crossprod(g, V %*% g))
        if (is.finite(v) && v > 0) se_par[i] <- sqrt(v)
      }
    }
    if (cov) {
      n <- length(paths$G)
      s <- stats::sd(paths$G)
      r1 <- if (is.finite(s) && s > 0)
        stats::acf(paths$G, lag.max = 1L, plot = FALSE)$acf[2L] else 0
      r1 <- min(max(r1, 0), 0.9)
      se_cov[i] <- s * sqrt((1 + r1) / (1 - r1)) / sqrt(n) / dGdz
    }
  }
  list(z = z, se_par = se_par, se_cov = se_cov)
}

.bootstrap_t <- function(fit, data, TRs, R, level, seed, cores, verbose,
                         occurrence, covariate_se, marginalize_args) {
  if (!is.list(marginalize_args))
    stop("bootstrap_rl: `marginalize_args` must be a list.")
  allowed <- c("fixed", "interactions", "year_col", "n_obs", "period",
               "z_hi", "tol_root")
  unused <- setdiff(names(marginalize_args), allowed)
  if (length(unused) > 0L)
    stop("bootstrap_rl: `marginalize_args` not used with `type = \"t\"`: ",
         paste(unused, collapse = ", "))
  data  <- .with_response(fit, data)
  n_obs <- as.integer(marginalize_args$n_obs %||%
                        round(fit$obs_per_year %||% 365.25))
  tol   <- marginalize_args$tol_root %||% 1e-6
  z_hi  <- marginalize_args$z_hi %||% .default_z_hi(data$y, fit$threshold)
  ys <- .year_stack(fit, data, n_obs, marginalize_args$period,
                    marginalize_args$interactions %||% list(),
                    .validate_fixed(marginalize_args$fixed %||% list(),
                                    "bootstrap_rl"),
                    marginalize_args$year_col %||% "year")
  with_cov <- covariate_se == "years" && ys$varies
  if (with_cov && ys$n_years < 5L)
    stop("bootstrap_rl: `covariate_se = \"years\"` needs at least 5 complete years.")
  X <- list(mu    = .make_X_pred(fit$dm$X_mu, ys$stack),
            sigma = .make_X_pred(fit$dm$X_sigma, ys$stack),
            xi    = .make_X_pred(fit$dm$X_xi, ys$stack))

  est <- .level_and_se(fit, data$y, X, TRs, n_obs, z_hi, tol, cov = with_cov)
  if (!with_cov) est$se_cov <- rep(0, length(TRs))
  z <- est$z
  k <- length(TRs)

  if (verbose)
    message(sprintf("bootstrap_rl: R=%d | bootstrap-t | level=%.0f%% | cores=%d",
                    R, level * 100, cores))
  stat <- function(f, d) {
    e <- .level_and_se(f, d$y, X, TRs, n_obs, z_hi, tol)
    c(e$z, e$se_par)
  }
  force(X); force(TRs); force(n_obs); force(z_hi); force(tol)
  mat <- .boot_replicates(fit, data, R, seed, cores, stat, 2L * k,
                          "bootstrap_rl", occurrence)
  zb  <- mat[, seq_len(k), drop = FALSE]
  seb <- mat[, k + seq_len(k), drop = FALSE]

  a <- (1 - level) / 2
  tt <- matrix(NA_real_, R, k, dimnames = list(NULL, paste0("T", TRs)))
  ci <- matrix(NA_real_, k, 2L)
  n_ok <- integer(k)
  for (i in seq_len(k)) {
    log_scale <- is.finite(z[i]) && z[i] > 0 &&
      all(zb[, i] > 0, na.rm = TRUE)
    tt[, i] <- if (log_scale) (log(zb[, i]) - log(z[i])) / (seb[, i] / zb[, i]) else
      (zb[, i] - z[i]) / seb[, i]
    v <- tt[is.finite(tt[, i]), i]
    n_ok[i] <- length(v)
    st <- sqrt(est$se_par[i]^2 + est$se_cov[i]^2)
    if (length(v) < 15L || !is.finite(st)) next
    q <- unname(stats::quantile(v, c(1 - a, a)))
    ci[i, ] <- if (log_scale) z[i] * exp(-q * st / z[i]) else z[i] - q * st
  }
  if (any(is.na(ci)))
    warning("bootstrap_rl: no bootstrap-t interval for some return periods ",
            "(fewer than 15 usable replicates, or no standard error).")
  if (verbose)
    message(sprintf("  %d / %d replicates succeeded", max(n_ok), R))

  out <- data.frame(TR = TRs, RL_est = round(z, 4L),
                    CI_low = round(ci[, 1L], 4L), CI_high = round(ci[, 2L], 4L),
                    n_ok = n_ok, se_par = round(est$se_par, 4L),
                    se_cov = round(est$se_cov, 4L))
  colnames(zb) <- paste0("T", TRs)
  attr(out, "replicates") <- zb
  attr(out, "t") <- tt
  out
}


# -----------------------------------------------------------------------------
# bootstrap_rl()
# -----------------------------------------------------------------------------

#' Parametric bootstrap confidence intervals for return levels
#'
#' Simulates \code{R} bootstrap samples from the fitted model, refits at the
#' original model design, penalty, lambda, penalty weights, and activity
#' tolerance (starting from the original estimate), recomputes return levels
#' via \code{\link{marginalize}}, and returns empirical percentile intervals.
#' With the default \code{type = "percentile"}, exceedance count and times are
#' held fixed, so the result is a nominal conditional summary rather than
#' unconditional or post-selection inference.
#'
#' @section Bootstrap-t interval:
#' \code{type = "t"} studentizes each replicate by its own delta-method
#' standard error \eqn{s^*} (on the log scale), takes the quantiles of
#' \eqn{t^* = (\log z^* - \log \hat z) / (s^* / z^*)}, and applies them with a
#' total standard error \eqn{(s_{par}^2 + s_{cov}^2)^{1/2}}. The term
#' \eqn{s_{cov}} (\code{covariate_se = "years"}) is the variability of the
#' level between records of covariates: the standard deviation across the
#' observed years of the annual non-exceedance probability at \eqn{\hat z},
#' corrected for first-order autocorrelation between years, divided by the
#' square root of the number of years and by \eqn{dG/dz}. Use it when the
#' target is the level marginal over the covariate law; set
#' \code{covariate_se = "none"} when the target is the level for the observed
#' covariate years. For this type the level is the exact average over the
#' complete observed years (no resampling of years, so it can differ slightly
#' from \code{\link{marginalize}}), only \code{approach = "C"} is available,
#' and \code{marginalize_args} may contain \code{fixed}, \code{interactions},
#' \code{year_col}, \code{n_obs}, \code{period}, \code{z_hi} and
#' \code{tol_root}. If some level is not positive, the statistic and the
#' interval are computed on the linear scale. The standard errors ignore the
#' penalty and the model selection. In simulations with 20 to 80 years of
#' daily data (adaptive LASSO, 95\% intervals) coverage was between 0.94 and
#' 0.96; this is evidence for those designs, not a general guarantee.
#'
#' Each replicate uses its own L'Ecuyer-CMRG random-number stream derived
#' from \code{seed}, so the output does not depend on \code{cores}. The
#' caller's random-number state is left untouched when \code{seed} is
#' supplied.
#'
#' @param fit An \code{nhpp_fit} object.
#' @param data The data frame used to fit \code{fit}. Must contain column
#'   \code{y} and all covariates.
#' @param TRs Numeric vector of return periods. Default \code{c(2,5,10,20,50,100)}.
#' @param R Integer. Number of bootstrap replicates. Default \code{200L}.
#' @param approach Character. Which marginalization approach to use for each
#'   replicate: \code{"A"}, \code{"B"}, or \code{"C"}. Default \code{"C"}.
#' @param marginalize_args Named list of additional arguments passed to
#'   \code{\link{marginalize}} (e.g. \code{n_boot}, \code{seed},
#'   \code{scenarios}, \code{fixed}, \code{interactions}).
#' @param level Numeric. Confidence level. Default \code{0.95}.
#' @param seed Seed of the replicate streams, or \code{NULL} to derive it
#'   from the current random-number state. Default \code{42L}.
#' @param occurrence \code{"fixed"} (default) keeps the observed number and
#'   timing of exceedances and resamples only their sizes (a bootstrap
#'   conditional on the occurrence pattern); \code{"simulated"} draws, in
#'   every period, an exceedance with probability
#'   \eqn{1 - \exp(-\tau_t / n_y)} under the fitted model before drawing its
#'   size, so the uncertainty about the exceedance rate is also propagated.
#'   The default, \code{NULL}, is \code{"fixed"} for percentile intervals and
#'   \code{"simulated"} for bootstrap-t intervals.
#' @param type \code{"percentile"} (default) or \code{"t"} (bootstrap-t, see
#'   the section below).
#' @param covariate_se For \code{type = "t"}: \code{"years"} (default) adds the
#'   between-years variability of the covariates to the standard error;
#'   \code{"none"} does not.
#' @param cores Positive integer number of worker processes. Default \code{1L}.
#' @param verbose Logical. Print progress. Default \code{TRUE}.
#'
#' @return A data frame with columns \code{TR}, \code{RL_est} (the return
#'   level from the original fitted model under the requested approach),
#'   \code{CI_low}, \code{CI_high}, \code{n_ok} (number of successful
#'   replicates). The \code{R x length(TRs)} matrix of replicate return
#'   levels is attached as attribute \code{"replicates"}. With
#'   \code{type = "t"} there are also the columns \code{se_par} and
#'   \code{se_cov} and the attribute \code{"t"} with the studentized
#'   replicates.
#'
#' @seealso \code{\link{bootstrap_coef}}, \code{\link{marginalize}}
#'
#' @examples
#' set.seed(1)
#' df <- data.frame(x = rnorm(1500))
#' df$y <- 10 + df$x + rexp(1500, 1 / 3)
#' fit <- fit_nhpp(df, threshold = 18, loc_vars = "x", penalty = "none",
#'                 verbose = FALSE)
#' \donttest{
#' bootstrap_rl(fit, df, TRs = c(10, 50), R = 50, approach = "A",
#'              verbose = FALSE)
#' }
#'
#' @export
bootstrap_rl <- function(fit, data,
                         TRs              = c(2, 5, 10, 20, 50, 100),
                         R                = 200L,
                         approach         = "C",
                         marginalize_args = list(),
                         level            = 0.95,
                         seed             = 42L,
                         occurrence       = NULL,
                         type             = c("percentile", "t"),
                         covariate_se     = c("years", "none"),
                         cores            = 1L,
                         verbose          = TRUE) {

  .validate_boot_inputs(fit, data, R, level, seed, "bootstrap_rl")
  type <- match.arg(type)
  covariate_se <- match.arg(covariate_se)
  occurrence <- if (is.null(occurrence)) {
    if (type == "t") "simulated" else "fixed"
  } else match.arg(occurrence, c("fixed", "simulated"))
  if (!is.character(approach) || length(approach) != 1L ||
      !approach %in% c("A", "B", "C"))
    stop("bootstrap_rl: `approach` must be one of 'A', 'B', 'C'.")
  if (!is.numeric(TRs) || length(TRs) < 1L ||
      any(!is.finite(TRs)) || any(TRs <= 1))
    stop("bootstrap_rl: `TRs` must contain finite return periods greater than 1.")
  cores <- .validate_cores(cores, "bootstrap_rl")
  R <- as.integer(R)

  if (type == "t") {
    if (approach != "C")
      stop("bootstrap_rl: `type = \"t\"` is available for `approach = \"C\"` only.")
    return(.bootstrap_t(fit, data, TRs, R, level, seed, cores, verbose,
                        occurrence, covariate_se, marginalize_args))
  }

  effective_marginalize_args <- marginalize_args
  if (approach == "A" && !"scenarios" %in% names(marginalize_args)) {
    ac <- active_covariates(fit)
    interaction_inputs <- unique(unlist(marginalize_args[["interactions"]],
                                        use.names = FALSE))
    scenario_vars <- unique(c(ac, interaction_inputs))
    scenario_vars <- scenario_vars[scenario_vars %in% names(data)]
    default_sc <- stats::setNames(
      lapply(scenario_vars, function(v) mean(data[[v]], na.rm = TRUE)),
      scenario_vars
    )
    effective_marginalize_args$scenarios <- list(mean = default_sc)
  }

  rl_of <- function(f, d) {
    args <- utils::modifyList(
      effective_marginalize_args,
      list(fit = f, data = d, TRs = TRs, approaches = approach)
    )
    res <- tryCatch(do.call(marginalize, args), error = function(e) NULL)
    if (is.null(res)) return(NULL)
    vapply(TRs, function(tr) {
      value <- res$RL[res$TR == tr]
      if (length(value) == 0L) NA_real_ else value[1L]
    }, numeric(1L))
  }

  point_est <- rl_of(fit, data)
  if (is.null(point_est)) point_est <- rep(NA_real_, length(TRs))

  if (verbose)
    message(sprintf("bootstrap_rl: R=%d | approach=%s | level=%.0f%% | cores=%d",
                    R, approach, level * 100, cores))

  boot_mat <- .boot_replicates(fit, data, R, seed, cores, rl_of,
                               length(TRs), "bootstrap_rl", occurrence)
  colnames(boot_mat) <- paste0("T", TRs)

  if (verbose)
    message(sprintf("  %d / %d replicates succeeded",
                    sum(stats::complete.cases(boot_mat)), R))

  alpha_tail <- (1 - level) / 2
  out <- do.call(rbind, lapply(seq_along(TRs), function(ti) {
    v <- stats::na.omit(boot_mat[, ti])
    data.frame(
      TR       = TRs[ti],
      RL_est   = round(point_est[ti], 4L),
      CI_low   = if (length(v) > 0L)
        round(unname(stats::quantile(v, alpha_tail)), 4L) else NA_real_,
      CI_high  = if (length(v) > 0L)
        round(unname(stats::quantile(v, 1 - alpha_tail)), 4L) else NA_real_,
      n_ok     = length(v)
    )
  }))
  attr(out, "replicates") <- boot_mat
  out
}


# -----------------------------------------------------------------------------
# bootstrap_coef()
# -----------------------------------------------------------------------------

#' Parametric bootstrap confidence intervals for model coefficients
#'
#' Simulates \code{R} bootstrap samples, refits at the original penalty,
#' lambda, and penalty weights, and returns empirical percentile intervals
#' for each operational coefficient. See \code{\link{bootstrap_rl}} for the
#' resampling scheme and the random-number streams.
#'
#' @inheritParams bootstrap_rl
#'
#' @return A data frame with columns \code{parameter}, \code{estimate},
#'   \code{CI_low}, \code{CI_high}, \code{n_ok}, with one row for every
#'   coefficient in the fitted model. Intervals require at least five
#'   successful replicates. The replicate matrix is attached as attribute
#'   \code{"replicates"}.
#'
#' @seealso \code{\link{bootstrap_rl}}
#'
#' @examples
#' set.seed(1)
#' df <- data.frame(x = rnorm(1500))
#' df$y <- 10 + df$x + rexp(1500, 1 / 3)
#' fit <- fit_nhpp(df, threshold = 18, loc_vars = "x", penalty = "none",
#'                 verbose = FALSE)
#' \donttest{
#' bootstrap_coef(fit, df, R = 50, verbose = FALSE)
#' }
#'
#' @export
bootstrap_coef <- function(fit, data,
                           R       = 200L,
                           level   = 0.95,
                           seed    = 42L,
                           occurrence = c("fixed", "simulated"),
                           cores   = 1L,
                           verbose = TRUE) {

  .validate_boot_inputs(fit, data, R, level, seed, "bootstrap_coef")
  occurrence <- match.arg(occurrence)
  cores <- .validate_cores(cores, "bootstrap_coef")
  R <- as.integer(R)
  par_names <- names(fit$par)

  if (verbose)
    message(sprintf("bootstrap_coef: R=%d | level=%.0f%% | cores=%d",
                    R, level * 100, cores))

  coef_of <- function(f, d) {
    par_b <- f$par_oper %||% f$par
    par_b[par_names]
  }
  boot_coef <- .boot_replicates(fit, data, R, seed, cores, coef_of,
                                length(par_names), "bootstrap_coef",
                                occurrence)
  colnames(boot_coef) <- par_names

  if (verbose)
    message(sprintf("  %d / %d replicates succeeded",
                    sum(stats::complete.cases(boot_coef)), R))

  alpha_tail <- (1 - level) / 2
  est <- fit$par_oper %||% fit$par
  out <- do.call(rbind, lapply(par_names, function(nm) {
    v <- stats::na.omit(boot_coef[, nm])
    data.frame(
      parameter = nm,
      estimate  = round(unname(est[nm]), 5L),
      CI_low    = if (length(v) >= 5L)
        round(unname(stats::quantile(v, alpha_tail)), 5L) else NA_real_,
      CI_high   = if (length(v) >= 5L)
        round(unname(stats::quantile(v, 1 - alpha_tail)), 5L) else NA_real_,
      n_ok      = length(v),
      row.names = NULL
    )
  }))
  attr(out, "replicates") <- boot_coef
  out
}


# -----------------------------------------------------------------------------
# bootstrap_nhpp()
# -----------------------------------------------------------------------------

#' Parametric bootstrap for return levels and coefficients in one pass
#'
#' Runs the conditional parametric bootstrap of \code{\link{bootstrap_rl}}
#' and \code{\link{bootstrap_coef}} with a single set of \code{R} refits,
#' returning percentile intervals for the return levels (one
#' marginalization approach) and for every operational coefficient. Use it
#' instead of calling both functions, which would refit twice.
#'
#' @inheritParams bootstrap_rl
#' @param TRs Return periods, or \code{NULL} for coefficient intervals only.
#'
#' @return An object of class \code{nhpp_boot} (a list, printed by
#'   \code{\link{print.nhpp_boot}}) with \code{rl} (data frame as in \code{bootstrap_rl}, or
#'   \code{NULL}), \code{coef} (data frame as in \code{bootstrap_coef}, with
#'   the share of replicates at zero in \code{p_zero}), and the replicate
#'   matrices \code{rl_replicates} and \code{coef_replicates}.
#'
#' @seealso \code{\link{bootstrap_rl}}, \code{\link{bootstrap_coef}}
#'
#' @examples
#' set.seed(1)
#' df <- data.frame(x = rnorm(1500), year = rep(1:30, each = 50))
#' df$y <- 10 + df$x + rexp(1500, 1 / 3)
#' fit <- fit_nhpp(df, threshold = 18, loc_vars = "x", penalty = "none",
#'                 obs_per_year = 50, verbose = FALSE)
#' \donttest{
#' b <- bootstrap_nhpp(fit, df, TRs = c(10, 50), R = 30, verbose = FALSE)
#' b$rl
#' b$coef
#' }
#'
#' @export
bootstrap_nhpp <- function(fit, data,
                           TRs              = c(2, 5, 10, 20, 50, 100),
                           R                = 200L,
                           approach         = "C",
                           marginalize_args = list(),
                           level            = 0.95,
                           seed             = 42L,
                           occurrence       = c("fixed", "simulated"),
                           cores            = 1L,
                           verbose          = TRUE) {

  .validate_boot_inputs(fit, data, R, level, seed, "bootstrap_nhpp")
  occurrence <- match.arg(occurrence)
  # Evaluate every argument here: the replicate closure runs on worker
  # processes, where unevaluated promises referring to the caller's
  # environment cannot be resolved.
  force(marginalize_args); force(TRs); force(approach)
  if (!is.list(marginalize_args))
    stop("bootstrap_nhpp: `marginalize_args` must be a list.")
  if (!is.null(TRs)) {
    if (!is.character(approach) || length(approach) != 1L ||
        !approach %in% c("A", "B", "C"))
      stop("bootstrap_nhpp: `approach` must be one of 'A', 'B', 'C'.")
    if (!is.numeric(TRs) || length(TRs) < 1L ||
        any(!is.finite(TRs)) || any(TRs <= 1))
      stop("bootstrap_nhpp: `TRs` must contain finite return periods greater than 1.")
  }
  cores <- .validate_cores(cores, "bootstrap_nhpp")
  R <- as.integer(R)
  par_names <- names(fit$par)
  k <- length(TRs)

  rl_of <- function(f, d) {
    if (k == 0L) return(numeric(0L))
    args <- utils::modifyList(marginalize_args,
                              list(fit = f, data = d, TRs = TRs,
                                   approaches = approach))
    res <- tryCatch(do.call(marginalize, args), error = function(e) NULL)
    if (is.null(res)) return(rep(NA_real_, k))
    res$RL[match(TRs, res$TR)]
  }
  stat <- function(f, d) {
    p <- f$par_oper %||% f$par
    c(rl_of(f, d), p[par_names])
  }

  if (verbose)
    message(sprintf("bootstrap_nhpp: R=%d | approach=%s | level=%.0f%% | cores=%d",
                    R, approach, level * 100, cores))
  mat <- .boot_replicates(fit, data, R, seed, cores, stat,
                          k + length(par_names), "bootstrap_nhpp", occurrence)
  rl_mat   <- mat[, seq_len(k), drop = FALSE]
  coef_mat <- mat[, k + seq_along(par_names), drop = FALSE]
  colnames(coef_mat) <- par_names
  if (k > 0L) colnames(rl_mat) <- paste0("T", TRs)
  if (verbose)
    message(sprintf("  %d / %d replicates succeeded",
                    sum(stats::complete.cases(coef_mat)), R))

  a <- (1 - level) / 2
  q <- function(v, p, digits) round(unname(stats::quantile(v, p)), digits)
  rl <- if (k > 0L) {
    est <- rl_of(fit, data)
    do.call(rbind, lapply(seq_len(k), function(i) {
      v <- stats::na.omit(rl_mat[, i])
      data.frame(TR = TRs[i], RL_est = round(est[i], 4L),
                 CI_low  = if (length(v) > 0L) q(v, a, 4L) else NA_real_,
                 CI_high = if (length(v) > 0L) q(v, 1 - a, 4L) else NA_real_,
                 n_ok = length(v))
    }))
  } else NULL
  est <- fit$par_oper %||% fit$par
  coef <- do.call(rbind, lapply(par_names, function(nm) {
    v <- stats::na.omit(coef_mat[, nm])
    data.frame(parameter = nm, estimate = round(unname(est[nm]), 5L),
               CI_low  = if (length(v) >= 5L) q(v, a, 5L) else NA_real_,
               CI_high = if (length(v) >= 5L) q(v, 1 - a, 5L) else NA_real_,
               p_zero  = if (length(v)) mean(v == 0) else NA_real_,
               n_ok = length(v), row.names = NULL)
  }))
  structure(
    list(rl = rl, coef = coef,
         rl_replicates = if (k > 0L) rl_mat else NULL,
         coef_replicates = coef_mat),
    info  = list(R = R, level = level, approach = approach,
                 occurrence = occurrence),
    class = "nhpp_boot"
  )
}
