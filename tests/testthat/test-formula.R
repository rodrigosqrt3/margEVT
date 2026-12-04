# Formula interface of fit_nhpp() (R/formula.R).

test_that("formula and character interfaces give the same fit", {
  df <- .boot_data(seed = 11L)
  f_chr <- fit_nhpp(df, threshold = 9, loc_vars = c("x", "trend"),
                    scale_vars = "x", obs_per_year = 50, penalty = "none",
                    verbose = FALSE)
  f_frm <- fit_nhpp(y ~ x + trend, data = df, threshold = 9,
                    scale = ~ x, obs_per_year = 50, penalty = "none",
                    verbose = FALSE)
  expect_equal(coef(f_frm), coef(f_chr))
  expect_equal(f_frm$nllh_raw, f_chr$nllh_raw)
  expect_identical(f_frm$response, "y")
  expect_identical(f_chr$response, "y")
  expect_null(f_chr$formula)
  expect_s3_class(f_frm$formula$location, "formula")
})

test_that("the response may have any column name", {
  df <- .boot_data(seed = 12L)
  d2 <- df; names(d2)[names(d2) == "y"] <- "prec"
  f_y <- fit_nhpp(df, threshold = 9, loc_vars = "x", obs_per_year = 50,
                  penalty = "none", verbose = FALSE)
  f_p <- fit_nhpp(prec ~ x, data = d2, threshold = 9, obs_per_year = 50,
                  penalty = "none", verbose = FALSE)
  expect_equal(coef(f_p), coef(f_y))
  expect_identical(f_p$response, "prec")
  # functions that take new data accept the original response name
  r <- refit_nhpp(f_p, d2)
  expect_equal(coef(r), coef(f_y), tolerance = 1e-6)
  expect_identical(.with_response(f_p, d2)$y, d2$prec)
  expect_identical(.with_response(f_y, df), df)
})

test_that("free, shape and the dot are translated", {
  df <- make_pen_df(seed = 21L)
  df$s1 <- sin(seq_len(nrow(df)) / 50)
  f <- fit_nhpp(y ~ ., data = df, threshold = 16, free = ~ s1,
                shape = ~ 1, penalty = "lasso", lambda = 5, verbose = FALSE)
  expect_setequal(colnames(f$dm$X_mu)[-1], c("x1", "x2", "x3", "s1"))
  expect_false(which(colnames(f$dm$X_mu) == "s1") %in% f$dm$idx_pen_mu)
  # character `free` is accepted as well
  f2 <- fit_nhpp(y ~ x1 + s1, data = df, threshold = 16, free = "s1",
                 penalty = "lasso", lambda = 5, verbose = FALSE)
  expect_false(which(colnames(f2$dm$X_mu) == "s1") %in% f2$dm$idx_pen_mu)
  # ~ 1 means a stationary parameter
  f3 <- fit_nhpp(y ~ 1, data = df, threshold = 16, scale = ~ 1,
                 penalty = "none", verbose = FALSE)
  expect_identical(colnames(f3$dm$X_mu), "(Intercept)")
})

test_that("data = without a formula and the old free = still work", {
  df <- .boot_data(seed = 13L)
  df$s1 <- sin(seq_len(nrow(df)) / 10)
  a <- fit_nhpp(data = df, threshold = 9, loc_vars = c("x", "s1"),
                free_vars = "s1", obs_per_year = 50, penalty = "lasso",
                lambda = 2, verbose = FALSE)
  b <- fit_nhpp(df, threshold = 9, loc_vars = c("x", "s1"), free = "s1",
                obs_per_year = 50, penalty = "lasso", lambda = 2,
                verbose = FALSE)
  expect_equal(coef(a), coef(b))
  expect_false(which(colnames(b$dm$X_mu) == "s1") %in% b$dm$idx_pen_mu)
})

test_that("invalid formulas give clear errors", {
  df <- .boot_data(seed = 14L)
  d2 <- df; names(d2)[names(d2) == "y"] <- "prec"
  expect_error(fit_nhpp(threshold = 9), "supply a formula")
  expect_error(fit_nhpp(y ~ x, threshold = 9), "`data` must be a data frame")
  expect_error(fit_nhpp(~ x, data = df, threshold = 9), "must have a response")
  expect_error(fit_nhpp(log(y) ~ x, data = df, threshold = 1),
               "response must be a column name")
  expect_error(fit_nhpp(rain ~ x, data = df, threshold = 9), "not found")
  d3 <- d2; d3$y <- 1
  expect_error(fit_nhpp(prec ~ x, data = d3, threshold = 9), "reserved")
  expect_error(fit_nhpp(y ~ x + I(x^2), data = df, threshold = 9),
               "must be column names")
  expect_error(fit_nhpp(y ~ x:z, data = df, threshold = 9),
               "must be column names")
  expect_error(fit_nhpp(y ~ x - 1, data = df, threshold = 9),
               "intercept cannot be removed")
  expect_error(fit_nhpp(y ~ x + offset(z), data = df, threshold = 9),
               "offsets")
  expect_error(fit_nhpp(y ~ x, data = df, threshold = 9, scale = "x"),
               "one-sided formula")
  expect_error(fit_nhpp(y ~ x, data = df, threshold = 9, scale = y ~ x),
               "one-sided")
  expect_error(fit_nhpp(prec ~ x, data = d2, threshold = 9, scale = ~ prec),
               "cannot be a covariate")
  expect_error(fit_nhpp(y ~ x, data = df, threshold = 9, free = ~ z),
               "must appear")
  expect_error(fit_nhpp(y ~ x, data = df, threshold = 9, loc_vars = "x"),
               "not both")
  expect_error(fit_nhpp(df, threshold = 9, scale = ~ x),
               "formula interface")
  expect_error(fit_nhpp(y ~ x + nada, data = df, threshold = 9),
               "cannot read|not found|must be column names")
})
