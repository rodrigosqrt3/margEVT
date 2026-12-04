# -----------------------------------------------------------------------------
# Test Helper
# -----------------------------------------------------------------------------
make_utils_fit <- function(seed = 1L) {
  set.seed(seed)
  n  <- 300L
  df <- data.frame(
    y = c(stats::rexp(n, 0.3), stats::runif(30L, 5, 20)),
    x = stats::rnorm(n + 30L)
  )
  fit_nhpp(df, threshold = 4, loc_vars = "x",
           penalty = "none", verbose = FALSE)
}

# -----------------------------------------------------------------------------
# summary.nhpp_fit Tests
# -----------------------------------------------------------------------------
test_that("preserved seed removes a temporary global seed", {
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed)
    old_seed <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  on.exit({
    if (had_seed) assign(".Random.seed", old_seed, envir = .GlobalEnv)
  }, add = TRUE)

  if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
    rm(".Random.seed", envir = .GlobalEnv)
  value <- margEVT:::.with_preserved_seed(123L, stats::runif(1L))

  expect_true(is.finite(value))
  expect_false(exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
})

test_that("summary.nhpp_fit runs without error", {
  fit <- make_utils_fit()
  expect_output(print(summary(fit)), regexp = "nhpp_fit summary")
})

test_that("summary.nhpp_fit validates its activity tolerance", {
  fit <- make_utils_fit()
  expect_error(summary(fit, tol = 0), "tol")
})

test_that("summary.nhpp_fit shows threshold", {
  fit <- make_utils_fit()
  expect_output(print(summary(fit)), regexp = "Threshold")
})

test_that("summary.nhpp_fit inherits the fitted activity tolerance", {
  fit <- make_utils_fit()
  fit$active_tol <- 1e-2
  fit$par["mu.x"] <- 5e-3
  expect_output(print(summary(fit)), regexp = "Shrunk to zero : mu.x")
})

test_that("summary.nhpp_fit handles Hessian diagnostic branches (Mocked)", {
  # 1. Helper mock base list
  base_mock <- list(
    threshold = 4, penalty = "lasso", lambda = 0.1, alpha = 1,
    penalize_shape = TRUE, obs_per_year = 365.25, converged = TRUE,
    nllh_raw = 100, nllh_pen = 105, par = c(a = 1.0, b = 0.0) # b = 0 triggers the 'Shrunk to zero' print
  )
  class(base_mock) <- "nhpp_fit"

  # A. Test: Shrunk parameters printing & Hessian positive-definite
  fit_ok <- base_mock
  fit_ok$hessian <- matrix(c(2, 0, 0, 2), nrow = 2) # positive definite
  expect_output(print(summary(fit_ok)), regexp = "Hessian positive definite")
  expect_output(print(summary(fit_ok)), regexp = "Shrunk to zero : b")

  # B. Test: Hessian not positive-definite
  fit_npd <- base_mock
  fit_npd$hessian <- matrix(c(-1, 0, 0, 2), nrow = 2) # has negative eigenvalue
  expect_output(print(summary(fit_npd)), regexp = "Hessian not positive definite")

  # C. Test: Hessian ill-conditioned
  fit_ill <- base_mock
  fit_ill$hessian <- matrix(c(1e9, 0, 0, 1e-3), nrow = 2) # extremely high condition number
  expect_output(print(summary(fit_ill)), regexp = "Hessian ill-conditioned")
})

# -----------------------------------------------------------------------------
# is_nhpp_fit Tests
# -----------------------------------------------------------------------------
test_that("is_nhpp_fit returns TRUE for nhpp_fit", {
  fit <- make_utils_fit()
  expect_true(is_nhpp_fit(fit))
})

test_that("is_nhpp_fit returns FALSE for plain list", {
  expect_false(is_nhpp_fit(list(a = 1)))
})

# -----------------------------------------------------------------------------
# bic_nhpp Tests
# -----------------------------------------------------------------------------
test_that("bic_nhpp returns a finite scalar", {
  fit <- make_utils_fit()
  b   <- bic_nhpp(fit)
  expect_length(b, 1L)
  expect_true(is.finite(b))
})

test_that("bic_nhpp rejects non-nhpp_fit objects", {
  expect_error(bic_nhpp(list(a = 1)), regexp = "must be an nhpp_fit object")
})

test_that("bic_nhpp validates its activity tolerance", {
  fit <- make_utils_fit()
  expect_error(bic_nhpp(fit, tol = 0), "tol")
})

test_that("bic_nhpp supports legacy fits without activity tolerance", {
  fit <- make_utils_fit()
  fit$active_tol <- NULL

  expected <- 2 * fit$nllh_raw +
    sum(margEVT:::.active_parameter_mask(fit, 1e-2)) * log(fit$n_exc)

  expect_equal(bic_nhpp(fit), expected)
})

test_that("bic_nhpp handles non-finite raw likelihood", {
  mock_inf <- list(nllh_raw = NA_real_)
  class(mock_inf) <- "nhpp_fit"
  expect_identical(bic_nhpp(mock_inf), NA_real_)
})

# -----------------------------------------------------------------------------
# n_exceedances Tests
# -----------------------------------------------------------------------------
test_that("n_exceedances returns correct count", {
  set.seed(1L)
  n  <- 300L
  y  <- c(stats::rexp(n, 0.3), stats::runif(30L, 5, 20))
  df <- data.frame(y = y, x = stats::rnorm(n + 30L))
  fit <- fit_nhpp(df, threshold = 4, penalty = "none", verbose = FALSE)
  expect_equal(n_exceedances(fit, y), sum(y > 4))
})

test_that("n_exceedances rejects non-nhpp_fit objects", {
  expect_error(n_exceedances(list(a = 1), 1:10), regexp = "must be an nhpp_fit object")
})

# -----------------------------------------------------------------------------
# rl_table Tests
# -----------------------------------------------------------------------------
test_that("rl_table produces wide format", {
  set.seed(1L)
  n  <- 300L
  df <- data.frame(
    y    = c(stats::rexp(n, 0.3), stats::runif(30L, 5, 20)),
    x    = stats::rnorm(n + 30L),
    year = rep(1991:2020, each = 11L)[seq_len(n + 30L)]
  )
  fit  <- fit_nhpp(df, threshold = 4, penalty = "none", verbose = FALSE)
  marg <- marginalize(fit, df, TRs = c(10, 50), approaches = "A")
  wide <- rl_table(marg)
  expect_true(all(c("approach", "scenario", "T10", "T50") %in% names(wide)))
  expect_equal(nrow(wide), 1L)
})

test_that("rl_table with multiple scenarios has correct rows", {
  set.seed(1L)
  n  <- 300L
  df <- data.frame(
    y    = c(stats::rexp(n, 0.3), stats::runif(30L, 5, 20)),
    x    = stats::rnorm(n + 30L),
    year = rep(1991:2020, each = 11L)[seq_len(n + 30L)]
  )
  fit  <- fit_nhpp(df, threshold = 4, loc_vars = "x",
                   penalty = "none", verbose = FALSE)
  sc   <- list(low = list(x = -1), mid = list(x = 0), high = list(x = 1))
  marg <- marginalize(fit, df, TRs = c(10, 50),
                      approaches = "A", scenarios = sc)
  wide <- rl_table(marg)
  expect_equal(nrow(wide), 3L)
  expect_equal(sort(wide$scenario), c("high", "low", "mid"))
})

test_that("rl_table rejects wrong input", {
  expect_error(rl_table(list()), regexp = "data frame")
  expect_error(rl_table(data.frame(a = 1)), regexp = "columns")
})

# -----------------------------------------------------------------------------
# plot.nhpp_fit Tests
# -----------------------------------------------------------------------------
test_that("plot.nhpp_fit runs intensity plot without error", {
  fit <- make_utils_fit()
  expect_silent(plot(fit, type = "intensity"))
})

test_that("plot.nhpp_fit runs fitted plot for stationary shape model without error", {
  fit <- make_utils_fit()
  expect_silent(plot(fit, type = "fitted"))
})

test_that("plot.nhpp_fit runs fitted plot for non-stationary shape model without error", {
  set.seed(1L)
  n  <- 300L
  df <- data.frame(
    y     = c(stats::rexp(n, 0.3), stats::runif(30L, 5, 20)),
    x     = stats::rnorm(n + 30L),
    trend = seq_len(n + 30L) / (n + 30L)
  )
  fit_xi <- fit_nhpp(df, threshold = 4, loc_vars = "x", shape_vars = "trend",
                     penalty = "none", verbose = FALSE)
  expect_silent(plot(fit_xi, type = "fitted"))
})

test_that("plot.nhpp_fit rejects invalid plot type", {
  fit <- make_utils_fit()
  expect_error(plot(fit, type = "invalid_type"))
})

test_that("plot.nhpp_fit handles completely stationary model for fitted plot", {
  set.seed(1L)
  n  <- 100L
  df <- data.frame(y = c(stats::rexp(n, 0.3), stats::runif(20L, 5, 10)))
  fit_stat <- fit_nhpp(df, threshold = 4, penalty = "none", verbose = FALSE)
  expect_silent(plot(fit_stat, type = "fitted"))
})

test_that("plot.nhpp_fit plots non-stationary scale parameter in fitted plot", {
  set.seed(1L)
  n  <- 100L
  df <- data.frame(
    y = c(stats::rexp(n, 0.3), stats::runif(20L, 5, 10)),
    x = stats::rnorm(n + 20L)
  )
  fit_sig <- fit_nhpp(df, threshold = 4, scale_vars = "x", penalty = "none", verbose = FALSE)
  expect_silent(plot(fit_sig, type = "fitted"))
})

# -----------------------------------------------------------------------------
# Random-number streams
# -----------------------------------------------------------------------------

test_that("RNG streams are reproducible, independent and seed-preserving", {
  set.seed(3L); before <- stats::runif(2L)
  set.seed(3L); first <- stats::runif(1L)
  s1 <- margEVT:::.rng_streams(3L, 10L)
  second <- stats::runif(1L)
  expect_equal(c(first, second), before)
  expect_identical(s1, margEVT:::.rng_streams(3L, 10L))
  expect_false(identical(s1[[1L]], s1[[2L]]))

  u1 <- margEVT:::.with_rng_stream(s1[[2L]], stats::runif(3L))
  u2 <- margEVT:::.with_rng_stream(s1[[2L]], stats::runif(3L))
  expect_identical(u1, u2)
  expect_identical(RNGkind()[1L], "Mersenne-Twister")

  # seed = NULL draws the base seed from (and advances) the caller stream
  set.seed(4L); a <- margEVT:::.rng_streams(1L)
  set.seed(4L); b <- margEVT:::.rng_streams(1L)
  expect_identical(a, b)

  # without a pre-existing seed none is left behind
  old <- get(".Random.seed", envir = .GlobalEnv)
  rm(".Random.seed", envir = .GlobalEnv)
  margEVT:::.rng_streams(1L, 1L)
  expect_false(exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
  assign(".Random.seed", old, envir = .GlobalEnv)
})

test_that("penalized parameter indices include the shape block only when penalized", {
  df <- data.frame(y = 1:10, x = stats::rnorm(10), t = (1:10) / 10)
  dm <- build_design_matrices(df, loc_vars = "x", shape_vars = "t")
  idx_no  <- margEVT:::.penalized_parameter_indices(list(dm = dm))
  idx_yes <- margEVT:::.penalized_parameter_indices(
    list(dm = dm, penalize_shape = TRUE))
  shape_idx <- ncol(dm$X_mu) + ncol(dm$X_sigma) + dm$idx_pen_xi
  expect_false(any(shape_idx %in% idx_no))
  expect_setequal(idx_yes, c(idx_no, shape_idx))
  expect_null(margEVT:::.penalized_parameter_indices(list()))
})

test_that("%||% and .null_if_empty supply defaults", {
  `%||%` <- margEVT:::`%||%`
  expect_identical(NULL %||% 2, 2)
  expect_identical(1 %||% 2, 1)
  expect_null(margEVT:::.null_if_empty(character(0L)))
  expect_identical(margEVT:::.null_if_empty("a"), "a")
})
