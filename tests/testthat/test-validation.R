# -----------------------------------------------------------------------------
# External validation: unpenalized fits reproduce extRemes::fevd(type = "PP"),
# an independent implementation of the same point-process likelihood.

test_that("unpenalized fits agree with extRemes::fevd(type = 'PP')", {
  skip_if_not_installed("extRemes")
  set.seed(10)
  n <- 50 * 40
  df <- data.frame(x = stats::rnorm(n))
  df$y <- 10 + 1.5 * df$x + 3 * stats::rexp(n)
  u <- unname(stats::quantile(df$y, 0.95))

  # stationary model
  m0 <- fit_nhpp(df, threshold = u, penalty = "none", obs_per_year = 50,
                 verbose = FALSE)
  e0 <- extRemes::fevd(df$y, threshold = u, type = "PP",
                       time.units = "50/year")
  expect_equal(m0$nllh_raw, unname(e0$results$value), tolerance = 1e-6)
  expect_equal(unname(c(m0$par[1], exp(m0$par[2]), m0$par[3])),
               unname(e0$results$par), tolerance = 1e-4)

  # covariate in the location and in the log-scale
  m1 <- fit_nhpp(df, threshold = u, loc_vars = "x", scale_vars = "x",
                 penalty = "none", obs_per_year = 50, verbose = FALSE)
  e1 <- extRemes::fevd(y, data = df, threshold = u, type = "PP",
                       location.fun = ~ x, scale.fun = ~ x, use.phi = TRUE,
                       time.units = "50/year")
  # same optimum: equal likelihoods, ours never worse, coefficients within
  # the optimizer tolerance of extRemes
  expect_equal(m1$nllh_raw, unname(e1$results$value), tolerance = 1e-6)
  expect_lte(m1$nllh_raw, unname(e1$results$value) + 1e-6)
  expect_equal(unname(m1$par), unname(e1$results$par), tolerance = 5e-3)
  # and our likelihood evaluated at their estimate agrees with theirs
  expect_equal(pp_nllh(unname(e1$results$par), m1$dm, df$y, u, lambda = 0,
                       obs_per_year = 50),
               unname(e1$results$value), tolerance = 1e-8)
})
