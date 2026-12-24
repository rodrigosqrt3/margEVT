# -----------------------------------------------------------------------------
# Standardization of the penalized covariates (fit_nhpp(standardize = TRUE)),
# the lambda_max grid of the BIC path and the analytical vcov().

make_units_df <- function(n = 2000L, seed = 11L) {
  set.seed(seed)
  df <- data.frame(x1 = stats::rnorm(n), x2 = stats::rnorm(n),
                   x3 = stats::rnorm(n))
  df$y <- 10 + 1.5 * df$x1 + 0.4 * df$x2 + stats::rexp(n, 1 / 3)
  df
}

test_that("standardized fits do not depend on the units of the covariates", {
  df <- make_units_df()
  dk <- df
  dk$x1 <- df$x1 * 1000          # e.g. metres -> millimetres
  dk$x2 <- df$x2 / 100
  args <- list(threshold = 17, loc_vars = c("x1", "x2", "x3"),
               scale_vars = c("x1", "x3"), penalty = "lasso", lambda = "bic",
               obs_per_year = 50, verbose = FALSE)
  fa <- do.call(fit_nhpp, c(list(df), args))
  fb <- do.call(fit_nhpp, c(list(dk), args))
  expect_true(fa$converged)
  expect_true(fb$converged)
  expect_equal(fa$lambda, fb$lambda)
  expect_identical(fa$par_oper != 0, fb$par_oper != 0)
  unit <- c(1, 1000, 1 / 100, 1, 1, 1000, 1, 1)
  expect_equal(unname(fb$par_oper * unit), unname(fa$par_oper),
               tolerance = 1e-4)
  expect_equal(fa$nllh_raw, fb$nllh_raw, tolerance = 1e-7)
  expect_identical(active_covariates(fa), active_covariates(fb))
  expect_equal(bic_nhpp(fa), bic_nhpp(fb), tolerance = 1e-7)
  # the stored scales are the standard deviations (denominator n)
  sd_n <- function(x) sqrt(mean((x - mean(x))^2))
  expect_equal(unname(fb$x_scale["mu.x1"]), sd_n(dk$x1))
  expect_equal(unname(fb$x_scale[c("mu.(Intercept)", "xi.(Intercept)")]),
               c(1, 1))
  expect_true(fb$standardize)
})

test_that("without standardization the selection depends on the units", {
  df <- make_units_df()
  dk <- df
  dk$x2 <- df$x2 / 100           # tiny units: a large coefficient
  args <- list(threshold = 17, loc_vars = c("x1", "x2", "x3"),
               penalty = "lasso", lambda = 0.5, obs_per_year = 50,
               verbose = FALSE)
  f_raw <- do.call(fit_nhpp, c(list(dk), args, standardize = FALSE))
  f_std <- do.call(fit_nhpp, c(list(dk), args))
  f_ref <- do.call(fit_nhpp, c(list(df), args))
  expect_false(isTRUE(f_raw$standardize))
  # standardized: the same model as with the original units
  expect_identical(f_std$par_oper != 0, f_ref$par_oper != 0)
  # unstandardized: the shrinkage of x2 changes with its units
  expect_false(isTRUE(all.equal(unname(f_raw$par["mu.x2"] / 100),
                                unname(f_ref$par["mu.x2"]),
                                tolerance = 1e-3)))
})

test_that("standardize has no effect on unpenalized fits", {
  df <- make_units_df()
  df$x1 <- df$x1 * 1000
  a <- fit_nhpp(df, threshold = 17, loc_vars = c("x1", "x2"),
                penalty = "none", obs_per_year = 50, verbose = FALSE)
  b <- fit_nhpp(df, threshold = 17, loc_vars = c("x1", "x2"),
                penalty = "none", obs_per_year = 50, verbose = FALSE,
                standardize = FALSE)
  expect_identical(coef(a), coef(b))
  expect_false(isTRUE(a$standardize))
  expect_true(all(a$x_scale == 1))
})

test_that("the BIC path starts at lambda_max with every penalized term at 0", {
  df <- make_units_df()
  fit <- fit_nhpp(df, threshold = 17, loc_vars = c("x1", "x2", "x3"),
                  scale_vars = "x1", penalty = "lasso", lambda = "bic",
                  obs_per_year = 50, verbose = FALSE)
  tab <- fit$path$table
  co  <- fit$path$coef
  pen <- c("mu.x1", "mu.x2", "mu.x3", "sigma.x1")
  first <- which(tab$phase == "coarse")[1L]
  expect_true(all(co[first, pen] == 0))
  # the grid is on the lattice of 20 points per decade and spans 1e-4
  l1 <- tab$lambda[first]
  expect_equal(log10(l1) * 20, round(log10(l1) * 20), tolerance = 1e-8)
  # 40 points per 4 decades (the path may jump to the last point once
  # every penalized term is active)
  coarse <- tab$lambda[tab$phase == "coarse"]
  steps <- diff(log(coarse)) / (log(1e-4) / 39)
  expect_equal(steps, round(steps), tolerance = 1e-8)
  expect_equal(min(coarse), 1e-4 * l1, tolerance = 1e-10)
  # lambda_max is not much larger than needed: at the next coarser point of
  # the lattice below the first, some penalized coefficient is active
  # (x1 has a strong effect, so the path leaves zero within a few points)
  expect_true(any(co[tab$phase == "coarse", pen][1:8, ] != 0))
})

test_that("bootstrap and refits inherit standardization", {
  df <- make_units_df(n = 1200L)
  fit <- fit_nhpp(df, threshold = 17, loc_vars = c("x1", "x2"),
                  penalty = "lasso", lambda = 0.3, obs_per_year = 50,
                  verbose = FALSE)
  expect_true(isTRUE(refit_nhpp(fit, df)$standardize))
  expect_equal(coef(refit_nhpp(fit, df)), coef(fit), tolerance = 1e-4)
  f0 <- fit_nhpp(df, threshold = 17, loc_vars = c("x1", "x2"),
                 penalty = "lasso", lambda = 0.3, obs_per_year = 50,
                 verbose = FALSE, standardize = FALSE)
  expect_false(isTRUE(refit_nhpp(f0, df)$standardize))
})

test_that("calc_hessian is returned on the original scale", {
  df <- make_units_df(n = 1500L)
  df$x1 <- df$x1 * 10
  fit <- fit_nhpp(df, threshold = 17, loc_vars = c("x1", "x2"),
                  penalty = "ridge", lambda = 0.2, obs_per_year = 50,
                  calc_hessian = TRUE, verbose = FALSE)
  # the ridge penalty acts on standardized coefficients: in the original
  # units its curvature is lambda * s_k^2
  num <- stats::optimHess(fit$par, function(p)
    pp_nllh(p, fit$dm, df$y, 17, lambda = 0, obs_per_year = 50) +
      0.5 * sum(0.2 * (p * fit$x_scale)[2:3]^2))
  expect_equal(unname(fit$hessian), unname(num), tolerance = 1e-4)
})

test_that("vcov uses the analytical Hessian and agrees with optimHess", {
  df <- make_units_df(n = 1500L)
  fit <- fit_nhpp(df, threshold = 17, loc_vars = c("x1", "x2"),
                  scale_vars = "x1", penalty = "none", obs_per_year = 50,
                  verbose = FALSE)
  V <- vcov(fit)
  H <- stats::optimHess(fit$par,
                        function(p) pp_nllh(p, fit$dm, df$y, 17, lambda = 0,
                                            obs_per_year = 50),
                        function(p) pp_grad(p, fit$dm, df$y, 17, lambda = 0,
                                            obs_per_year = 50))
  expect_equal(unname(V), unname(solve((H + t(H)) / 2)), tolerance = 1e-5)
})
