library(testthat)
library(margEVT)

test_that("compiled pathwise probabilities match the R definitions", {
  set.seed(11L)
  n_obs <- 20L; B <- 30L
  mu <- stats::rnorm(n_obs * B, 10); sg <- exp(stats::rnorm(n_obs * B, 0, 0.2))
  xi <- sample(c(-0.3, -1e-8, 0.2), n_obs * B, replace = TRUE)
  for (z in c(9, 12, 14, 30)) {
    tau <- margEVT:::.tail_measure_at_level(z, mu, sg, xi)
    G_old <- exp(-colSums(matrix(tau, nrow = n_obs)) / n_obs)
    expect_equal(margEVT:::.pathwise_prob(z, mu, sg, xi, n_obs), G_old,
                 tolerance = 1e-12)
    dl <- matrix(margEVT:::.tail_measure_derivative(z, mu, sg, xi),
                 nrow = n_obs)
    dG <- ifelse(G_old > 0, -G_old * colSums(dl) / n_obs, 0)
    se_old <- if (mean(dG) > 0) stats::sd(G_old) / (sqrt(B) * mean(dG)) else
      NA_real_
    expect_equal(margEVT:::.mc_root_se(z, mu, sg, xi, n_obs), se_old,
                 tolerance = 1e-10)
  }
  G2 <- margEVT:::.pathwise_prob(12, mu, sg, xi, n_obs, n_rows = 2L * n_obs)
  expect_length(G2, B / 2)
})

test_that("stacked covariate blocks equal the row-bound single blocks", {
  set.seed(13L)
  n_obs <- 30L
  df <- cbind(data.frame(a = stats::rnorm(600), b = stats::rnorm(600),
                         w = stats::rnorm(600), year = rep(1:20, each = n_obs)),
              seasonal_harmonics(rep(1:n_obs, 20), period = n_obs))
  df$ab <- df$a * df$b
  df$y <- 10 + df$a + df$ab + 2 * df$cos1 + stats::rexp(600)
  fit <- fit_nhpp(df, threshold = 12, loc_vars = c("cos1", "sin1", "a", "ab", "w"),
                  free_vars = c("cos1", "sin1"), penalty = "none",
                  obs_per_year = n_obs, verbose = FALSE)
  fit$par[["mu.w"]] <- 0                                   # w inactive
  cb <- margEVT:::.covariate_builder(fit, n_obs, NULL,
                                     interactions = list(ab = c("a", "b")),
                                     fixed = list(b = 0.5))
  blocks <- lapply(1:5, function(yr) df[df$year == yr, c("a", "w")])
  blocks[[3]] <- list(a = 1)                               # scalar, no w
  expect_equal(cb$build_stack(blocks), do.call(rbind, lapply(blocks, cb$build)))
  blocks[[4]] <- list(a = c(1, 2))
  expect_error(cb$build_stack(blocks), "scalar or a vector")
  # an interaction input missing from a later block fails as in build()
  cb2 <- margEVT:::.covariate_builder(fit, n_obs, NULL,
                                      interactions = list(ab = c("a", "b")),
                                      fixed = list())
  expect_error(cb2$build_stack(list(list(a = 1, b = 2), list(a = 1))),
               "absent")
})

test_that("Newton root search handles undefined values, exact roots, no convergence", {
  lin <- function(z) c((z - 10) / 20, 1 / 20)        # G linear on [10, 30]
  expect_equal(margEVT:::.find_return_level(2, NULL, 10, 30, fd = lin,
                                            start = 20), 20)        # exact
  holes <- function(z) if (z %in% c(10, 30)) lin(z) else c(NA_real_, NA_real_)
  expect_true(is.na(margEVT:::.find_return_level(2, NULL, 10, 30, fd = holes)))
  # a zero tolerance never declares convergence; the last iterate is returned
  jump <- function(z) c(as.numeric(z >= 30), 0)       # bisection towards 30
  r <- margEVT:::.find_return_level(3, NULL, 10, 30, tol = 0, fd = jump)
  expect_equal(r, 30, tolerance = 1e-8)
  # invalid parameters give missing levels
  bad <- margEVT:::.rl_from_params(list(mu = NA_real_, sigma = 1, xi = 0.1),
                                   c(10, 50), 0, 10, 1e-4, 1L)
  expect_true(all(is.na(bad$rl)) && all(is.na(bad$se)))
})

test_that("Newton root search agrees with uniroot", {
  set.seed(12L)
  n_obs <- 50L
  prm <- list(mu = stats::rnorm(n_obs * 200, 10, 0.5),
              sigma = rep(1, n_obs * 200), xi = rep(0.1, n_obs * 200))
  f <- function(z) margEVT:::.annual_exceedance_prob(z, prm$mu, prm$sigma,
                                                     prm$xi, n_obs)
  curve <- margEVT:::.level_curve(prm, n_obs)
  TRs <- c(100, 2, 10, 50)
  new <- margEVT:::.solve_return_levels(TRs, curve, 10, 30, tol = 1e-6)
  old <- vapply(TRs, function(T) margEVT:::.find_return_level(T, f, 10, 30,
                                                              tol = 1e-9),
                numeric(1L))
  expect_equal(new, old, tolerance = 1e-6)
  expect_equal(vapply(new, f, numeric(1L)), 1 - 1 / TRs, tolerance = 1e-8)
  # a target below the threshold probability is not extrapolated
  expect_true(is.na(margEVT:::.solve_return_levels(1.0001, curve, 10, 30)))
})

make_stationary_fit <- function(seed = 1L) {
  set.seed(seed)
  n  <- 500L
  df <- data.frame(
    y    = c(stats::rexp(n, 0.3), stats::runif(40, 5, 20)),
    year = rep(1981:2020, each = 13L)[seq_len(n + 40L)]
  )
  list(
    fit = fit_nhpp(df, threshold = 4, lambda = 0, verbose = FALSE),
    df  = df
  )
}

make_cov_fit <- function(seed = 2L) {
  set.seed(seed)
  n  <- 500L
  df <- data.frame(
    y    = c(stats::rexp(n, 0.3), stats::runif(40, 5, 20)),
    x    = stats::rnorm(n + 40L),
    year = rep(1981:2020, each = 13L)[seq_len(n + 40L)]
  )
  list(
    fit = fit_nhpp(df, threshold = 4, loc_vars = "x",
                   lambda = 0, verbose = FALSE),
    df  = df
  )
}

test_that("approach A returns correct structure", {
  s   <- make_stationary_fit()
  res <- marginalize(s$fit, s$df, TRs = c(10, 50), approaches = "A")
  expect_s3_class(res, "data.frame")
  expect_true(all(c("approach", "scenario", "TR", "RL") %in% names(res)))
  expect_equal(nrow(res), 2L)
  expect_true(all(res$approach == "A"))
})

test_that("approach A with multiple scenarios returns all rows", {
  s   <- make_stationary_fit()
  sc  <- list(low = list(), mid = list(), high = list())
  res <- marginalize(s$fit, s$df, TRs = c(10, 50),
                     approaches = "A", scenarios = sc)
  expect_equal(nrow(res), 6L)   # 3 scenarios x 2 TRs
  expect_equal(sort(unique(res$scenario)), c("high", "low", "mid"))
})

test_that("return levels increase with return period", {
  s   <- make_stationary_fit()
  res <- marginalize(s$fit, s$df,
                     TRs = c(2, 10, 50, 100), approaches = "A")
  expect_true(all(diff(res$RL) > 0))
})

test_that("tail measure respects lower and upper GEV endpoints", {
  lower_endpoint <- margEVT:::.tail_measure_at_level(
    z = -6, mu_t = 0, sigma_t = 1, xi_t = 0.2
  )
  upper_endpoint <- margEVT:::.tail_measure_at_level(
    z = 6, mu_t = 0, sigma_t = 1, xi_t = -0.2
  )

  expect_identical(lower_endpoint, Inf)
  expect_identical(upper_endpoint, 0)
})

test_that("annual probabilities use the correct endpoint convention", {
  below_lower <- margEVT:::.annual_exceedance_prob(
    z = -6, mu_t = 0, sigma_t = 1, xi_t = 0.2, n_obs = 1L
  )
  above_upper <- margEVT:::.annual_exceedance_prob(
    z = 6, mu_t = 0, sigma_t = 1, xi_t = -0.2, n_obs = 1L
  )

  expect_identical(below_lower, 0)
  expect_identical(above_upper, 1)
})

test_that("annual probabilities reject malformed trajectory stacks", {
  expect_error(
    margEVT:::.annual_exceedance_prob(
      z = 1, mu_t = 1:3, sigma_t = rep(1, 3), xi_t = rep(0, 3),
      n_obs = 2L
    ),
    regexp = "divisible"
  )
})

test_that("annual probabilities reject invalid fitted parameters", {
  expect_error(
    margEVT:::.annual_exceedance_prob(
      z = 1, mu_t = c(0, NA), sigma_t = c(1, 1),
      xi_t = c(0, 0), n_obs = 2L
    ),
    regexp = "finite"
  )
  expect_error(
    margEVT:::.annual_exceedance_prob(
      z = 1, mu_t = c(0, 0), sigma_t = c(1, 0),
      xi_t = c(0, 0), n_obs = 2L
    ),
    regexp = "strictly positive"
  )
})

test_that("annual probabilities reject invalid parameters", {
  # parameters are validated before the compiled kernel runs, so the tail
  # measure it computes is always defined
  expect_error(
    margEVT:::.annual_exceedance_prob(
      z = 1, mu_t = NA_real_, sigma_t = 1, xi_t = 0, n_obs = 1L
    ),
    regexp = "finite"
  )
  expect_error(
    margEVT:::.annual_exceedance_prob(
      z = 1, mu_t = 0, sigma_t = 0, xi_t = 0.1, n_obs = 1L
    ),
    regexp = "strictly positive"
  )
})

test_that("return-level search does not extrapolate below the threshold", {
  root <- margEVT:::.find_return_level(
    TR = 2,
    f_annual = function(z) 0.9,
    z_lo = 10,
    z_hi = 20
  )
  expect_true(is.na(root))
})

test_that("return-level search expands only the upper bracket", {
  root <- margEVT:::.find_return_level(
    TR = 10,
    f_annual = stats::plogis,
    z_lo = 0,
    z_hi = 1
  )
  expect_equal(root, stats::qlogis(0.9), tolerance = 1e-4)
})

test_that("approach C returns correct structure", {
  s   <- make_stationary_fit()
  res <- marginalize(s$fit, s$df, TRs = c(10, 50),
                     approaches = "C", n_boot = 50L, seed = 1L)
  expect_equal(nrow(res), 2L)
  expect_true(all(res$approach == "C"))
  expect_true(all(is.finite(res$RL)))
})

test_that("approaches A and C give similar results for stationary model", {
  s    <- make_stationary_fit()
  resA <- marginalize(s$fit, s$df, TRs = 10, approaches = "A")
  resC <- marginalize(s$fit, s$df, TRs = 10, approaches = "C",
                      n_boot = 200L, seed = 1L)
  expect_lt(abs(resA$RL - resC$RL) / resA$RL, 0.20)
})

test_that("approach B with mc_sample returns correct structure", {
  s  <- make_cov_fit()
  set.seed(1L)
  mc <- lapply(seq_len(50L), function(i)
    data.frame(x = stats::rnorm(365L)))
  res <- marginalize(s$fit, s$df, TRs = c(10, 50),
                     approaches = "B", mc_sample = mc)
  expect_equal(nrow(res), 2L)
  expect_true(all(res$approach == "B"))
  expect_true(all(is.finite(res$RL)))
})

test_that("approach B requires mc_sample", {
  s <- make_stationary_fit()
  expect_error(
    marginalize(s$fit, s$df, approaches = "B"),
    regexp = "mc_sample"
  )
})

test_that("missing year column throws informative error", {
  s   <- make_stationary_fit()
  df2 <- s$df
  df2$year <- NULL
  expect_error(
    marginalize(s$fit, df2, approaches = "C"),
    regexp = "year"
  )
})

test_that("approach C rejects missing active covariate columns", {
  s <- make_cov_fit()
  s$fit$par["mu.x"] <- 1
  s$fit$par_oper <- s$fit$par
  bad <- s$df
  bad$x <- NULL

  expect_error(
    marginalize(s$fit, bad, approaches = "C", n_boot = 5L),
    regexp = "approach C requires columns in `data`: x"
  )
})

test_that("interactions are passed through correctly", {
  set.seed(3L)
  n  <- 500L
  df <- data.frame(
    y    = c(stats::rexp(n, 0.3), stats::runif(40, 5, 20)),
    a    = stats::rnorm(n + 40L),
    b    = stats::rnorm(n + 40L),
    year = rep(1981:2020, each = 13L)[seq_len(n + 40L)]
  )
  df$ab <- df$a * df$b
  fit <- fit_nhpp(df, threshold = 4, loc_vars = c("a", "b", "ab"),
                  lambda = 0, verbose = FALSE)
  ints <- list(ab = c("a", "b"))
  sc   <- list(mid = list(a = 0, b = 0))
  res  <- marginalize(fit, df, TRs = 10, approaches = "A",
                      scenarios = sc, interactions = ints)
  expect_true(is.finite(res$RL))
})

test_that("approach C reconstructs active interactions from their inputs", {
  set.seed(31L)
  n_years <- 20L
  n_obs <- 13L
  n <- n_years * n_obs
  df <- data.frame(
    y = c(stats::rexp(n - 30L, 0.3), stats::runif(30L, 5, 20)),
    a = stats::rnorm(n),
    b = stats::rnorm(n),
    year = rep(seq_len(n_years), each = n_obs)
  )
  df$ab <- df$a * df$b
  fit <- fit_nhpp(df, threshold = 4, loc_vars = "ab",
                  penalty = "none", obs_per_year = n_obs,
                  verbose = FALSE)
  fit$par["mu.ab"] <- 0.2
  fit$par_oper <- fit$par
  res <- marginalize(
    fit, df, TRs = 10, approaches = "C", n_obs = n_obs,
    n_boot = 20L, interactions = list(ab = c("a", "b")), seed = 1L
  )
  expect_true(is.finite(res$RL))
})

test_that("approach B rejects missing interaction inputs", {
  set.seed(32L)
  n <- 260L
  df <- data.frame(
    y = c(stats::rexp(n - 30L, 0.3), stats::runif(30L, 5, 20)),
    a = stats::rnorm(n), b = stats::rnorm(n),
    year = rep(seq_len(20L), each = 13L)
  )
  df$ab <- df$a * df$b
  fit <- fit_nhpp(df, threshold = 4, loc_vars = "ab",
                  penalty = "none", obs_per_year = 13,
                  verbose = FALSE)
  fit$par["mu.ab"] <- 0.2
  fit$par_oper <- fit$par
  expect_error(
    marginalize(
      fit, df, TRs = 10, approaches = "B", n_obs = 13L,
      mc_sample = list(data.frame(a = rnorm(13L))),
      interactions = list(ab = c("a", "b"))
    ),
    regexp = "missing required covariates"
  )
})

test_that("marginalize rejects invalid inputs", {
  s <- make_stationary_fit()
  expect_error(marginalize(list(), s$df), regexp = "must be an nhpp_fit object")
  expect_error(marginalize(s$fit, list()), regexp = "must be a data frame")
  expect_error(marginalize(s$fit, s$df, TRs = 1), regexp = "greater than 1")
  expect_error(marginalize(s$fit, s$df, approaches = "D"), regexp = "only 'A', 'B', or 'C'")
  expect_error(
    marginalize(s$fit, s$df, approaches = "B", mc_sample = data.frame(x = 1)),
    regexp = "non-empty list"
  )
  expect_error(marginalize(s$fit, s$df, n_obs = 0), regexp = "n_obs")
  expect_error(marginalize(s$fit, s$df, n_boot = 0), regexp = "n_boot")
  expect_error(
    marginalize(s$fit, s$df, z_hi = s$fit$threshold),
    regexp = "greater than the threshold"
  )

  bad_y <- s$df
  bad_y$y <- NA_real_
  expect_error(marginalize(s$fit, bad_y), regexp = "data\\$y")
})

test_that("return-level search handles boundary and failed brackets", {
  at_threshold <- margEVT:::.find_return_level(
    TR = 2, f_annual = function(z) 0.5,
    z_lo = 10, z_hi = 20
  )
  expect_equal(at_threshold, 10)

  no_upper_crossing <- margEVT:::.find_return_level(
    TR = 10, f_annual = function(z) 0.1,
    z_lo = 10, z_hi = 20
  )
  expect_true(is.na(no_upper_crossing))

  failed_evaluation <- margEVT:::.find_return_level(
    TR = 10, f_annual = function(z) stop("failure"),
    z_lo = 10, z_hi = 20
  )
  expect_true(is.na(failed_evaluation))

  nonfinite_after_expansion <- margEVT:::.find_return_level(
    TR = 10,
    f_annual = function(z) if (z <= 20) 0.1 else NaN,
    z_lo = 10, z_hi = 20
  )
  expect_true(is.na(nonfinite_after_expansion))
})

test_that("approach C preserves the caller's random-number stream", {
  s <- make_stationary_fit()
  set.seed(99L)
  expected <- runif(2L)

  set.seed(99L)
  first <- runif(1L)
  marginalize(s$fit, s$df, TRs = 10, approaches = "C",
              n_boot = 10L, seed = 123L)
  second <- runif(1L)

  expect_equal(c(first, second), expected)
})

test_that("marginalize approach C handles under-observed years", {
  # MUST use the covariate model. The stationary model skips the resampling block!
  s <- make_cov_fit()

  # The dataset has exactly 13 rows per year.
  # By passing n_obs = 50L, nrow(df_yr) < 50 evaluates to TRUE for all years.
  # This returns NULL for all bootstraps and throws the expected error flawlessly.
  expect_error(
    marginalize(s$fit, s$df, TRs = 10, approaches = "C", n_boot = 5L, n_obs = 50L),
    regexp = "approach C produced no valid bootstrap years"
  )
})

# -----------------------------------------------------------------------------
# 0.4.0: Monte Carlo standard errors, fixed covariates, class and plot
# -----------------------------------------------------------------------------

make_mc_fit <- function(seed = 5L) {
  set.seed(seed)
  n_years <- 40L; n_obs <- 50L
  df <- data.frame(x = stats::rnorm(n_years * n_obs),
                   year = rep(seq_len(n_years), each = n_obs))
  df$y <- 10 + 2 * df$x + stats::rexp(nrow(df), 1 / 3)
  list(df = df, n_obs = n_obs,
       fit = fit_nhpp(df, threshold = 18, loc_vars = "x", penalty = "none",
                      obs_per_year = n_obs, verbose = FALSE))
}

test_that("marginalize returns an nhpp_rl object with Monte Carlo errors", {
  s <- make_mc_fit()
  mc <- lapply(1:300, function(i) data.frame(x = stats::rnorm(s$n_obs)))
  res <- marginalize(s$fit, s$df, TRs = c(5, 50), approaches = c("A", "B", "C"),
                     mc_sample = mc, n_boot = 300L)
  expect_s3_class(res, "nhpp_rl")
  expect_true("se_mc" %in% names(res))
  expect_true(all(is.na(res$se_mc[res$approach == "A"])))
  expect_true(all(res$se_mc[res$approach != "A"] > 0))
  expect_silent(plot(res))
  expect_s3_class(rl_table(res), "data.frame")
})

test_that("se_mc agrees with the spread of independent ensembles", {
  s <- make_mc_fit()
  reps <- t(vapply(1:40, function(r) {
    set.seed(1000 + r)
    mc <- lapply(1:150, function(i) data.frame(x = stats::rnorm(s$n_obs)))
    out <- marginalize(s$fit, s$df, TRs = 20, approaches = "B", mc_sample = mc)
    c(out$RL, out$se_mc)
  }, numeric(2L)))
  expect_equal(stats::sd(reps[, 1L]), mean(reps[, 2L]), tolerance = 0.35)
})

test_that(".mc_root_se handles non-finite roots, single paths and flat slopes", {
  expect_true(is.na(margEVT:::.mc_root_se(NA_real_, 0, 1, 0, 1L)))
  expect_true(is.na(margEVT:::.mc_root_se(1, 0, 1, 0, 1L)))
  # Far above a finite upper endpoint the pathwise slope is zero.
  expect_true(is.na(margEVT:::.mc_root_se(50, c(0, 0), c(1, 1),
                                          c(-0.5, -0.5), 1L)))
})

test_that("tail measure derivative matches finite differences", {
  mu <- c(0, 1, 2); sig <- c(1, 2, 1.5); xi <- c(0.2, 0, -0.1)
  h <- 1e-6
  fd <- (margEVT:::.tail_measure_at_level(3 + h, mu, sig, xi) -
           margEVT:::.tail_measure_at_level(3 - h, mu, sig, xi)) / (2 * h)
  expect_equal(margEVT:::.tail_measure_derivative(3, mu, sig, xi), fd,
               tolerance = 1e-5)
  expect_equal(margEVT:::.tail_measure_derivative(30, 0, 1, -0.5), 0)
})

test_that("fixed covariates override scenarios, trajectories and data", {
  s <- make_mc_fit()
  mc <- lapply(1:50, function(i) data.frame(x = stats::rnorm(s$n_obs)))
  fixed_x <- marginalize(s$fit, s$df, TRs = 10, approaches = c("A", "B", "C"),
                         scenarios = list(hi = list(x = 3)), mc_sample = mc,
                         fixed = list(x = 0.5), n_boot = 50L)
  expect_equal(length(unique(round(fixed_x$RL, 6L))), 1L)
  ref <- marginalize(s$fit, s$df, TRs = 10, approaches = "A",
                     scenarios = list(a = list(x = 0.5)))
  expect_equal(fixed_x$RL[1L], ref$RL)
  expect_error(marginalize(s$fit, s$df, fixed = list(x = 1:2)), "fixed")
  expect_error(marginalize(s$fit, s$df, fixed = list(1)), "fixed")
})

test_that("inactive design columns are filled silently", {
  s <- make_mc_fit()
  s$df$z <- stats::rnorm(nrow(s$df))
  fit <- fit_nhpp(s$df, threshold = 18, loc_vars = c("x", "z"),
                  penalty = "lasso", lambda = 1e4, obs_per_year = s$n_obs,
                  verbose = FALSE)
  expect_null(active_covariates(fit))
  expect_silent(marginalize(fit, s$df, TRs = 10, n_boot = 20L))
})

test_that("approach B accepts named ensembles of trajectories", {
  s <- make_mc_fit()
  set.seed(7L)
  lo <- lapply(1:40, function(i) data.frame(x = stats::rnorm(s$n_obs)))
  hi <- lapply(1:40, function(i) data.frame(x = stats::rnorm(s$n_obs, 1)))
  res <- marginalize(s$fit, s$df, TRs = c(10, 50), approaches = "B",
                     mc_sample = list(historical = lo, warmer = hi))
  expect_identical(res$scenario, rep(c("historical", "warmer"), each = 2L))
  one <- marginalize(s$fit, s$df, TRs = c(10, 50), approaches = "B",
                     mc_sample = hi)
  expect_identical(one$scenario, rep("parametric_mc", 2L))
  expect_equal(res$RL[3:4], one$RL)
  expect_true(all(res$RL[3:4] > res$RL[1:2]))
  expect_error(marginalize(s$fit, s$df, approaches = "B",
                           mc_sample = list(lo, hi)), "named list")
  expect_error(marginalize(s$fit, s$df, approaches = "B",
                           mc_sample = list(a = lo, b = list(data.frame(w = 1)))),
               "mc_sample\\$b\\[\\[1\\]\\] is missing")
})

# -----------------------------------------------------------------------------
# annual_prob()
# -----------------------------------------------------------------------------

test_that("annual_prob is the probability inverted by marginalize", {
  s <- make_bt_df()
  rl <- marginalize(s$fit, s$df, TRs = c(5, 20), approaches = "C",
                    year_col = "year", n_boot = 50, tol_root = 1e-8)
  blocks <- local({
    set.seed(2024)
    yrs <- unique(s$df$year)
    lapply(seq_len(50), function(i) {
      b <- s$df[s$df$year == sample(yrs, 1L), "x", drop = FALSE]
      build_cov_annual(s$fit, list(x = b$x), n_obs = s$n_obs)
    })
  })
  p <- annual_prob(s$fit, rl$RL, blocks, n_obs = s$n_obs)
  expect_true(all(diff(annual_prob(s$fit, c(9, 12, 15), blocks)) > 0))
  expect_true(all(p > 0 & p < 1))
  expect_error(annual_prob(s$fit, 10, blocks[[1]][-1, ]), "whole years")
  expect_error(annual_prob(list(), 10, blocks), "nhpp_fit")
  expect_error(annual_prob(s$fit, NA_real_, blocks), "finite numeric")
})

test_that("approach C works when the record has a single numeric year", {
  set.seed(1)
  df <- data.frame(x = stats::rnorm(365), year = 2020)
  df$y <- 10 + df$x + stats::rexp(365, 1 / 3)
  fit <- fit_nhpp(df, threshold = 14, loc_vars = "x", penalty = "none",
                  obs_per_year = 365, verbose = FALSE)
  # sample(2020, 1) would draw from 1:2020 and find no data
  rl <- marginalize(fit, df, TRs = c(2, 10), approaches = "C", n_boot = 20L)
  expect_true(all(is.finite(rl$RL)))
})

test_that("a negative response gives the shifted return levels", {
  set.seed(1)
  d <- data.frame(year = rep(2001:2010, each = 365), x1 = rnorm(3650))
  d$y <- rgamma(3650, 2, 0.2) + 3 * d$x1
  u <- unname(quantile(d$y, 0.96))
  level <- function(data, threshold) {
    fit <- fit_nhpp(data, threshold, loc_vars = "x1", verbose = FALSE)
    marginalize(fit, data, TRs = 10, approaches = "C", n_boot = 20)$RL
  }
  shifted <- d
  shifted$y <- d$y - 500
  expect_equal(level(shifted, u - 500), level(d, u) - 500, tolerance = 1e-3)
})

test_that("inactive interactions and covariate errors are not silent", {
  set.seed(1)
  d <- data.frame(year = rep(2001:2010, each = 365), x1 = rnorm(3650),
                  a = rnorm(3650), b = rnorm(3650))
  d$ab <- d$a * d$b
  d$y <- rgamma(3650, 2, 0.2) + 3 * d$x1
  fit <- fit_nhpp(d, unname(quantile(d$y, 0.96)), loc_vars = c("x1", "ab"),
                  penalty = "lasso", penalty_weights = "adaptive",
                  verbose = FALSE)
  expect_false("ab" %in% active_covariates(fit))
  rl <- marginalize(fit, d, TRs = 10, approaches = "C", n_boot = 20,
                    interactions = list(ab = c("a", "b")))
  expect_true(is.finite(rl$RL))
  # a scenario with a wrong covariate value is an error, not a missing level
  expect_error(marginalize(fit, d, TRs = 10, approaches = "A",
                           scenarios = list(bad = list(x1 = "a"))),
               "finite numeric")
})
