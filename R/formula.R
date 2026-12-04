# =============================================================================
# formula.R
# Formula interface of fit_nhpp() (gamlss style).
#
#   fit_nhpp(prec ~ cos1 + sen1 + MEI, data = dados, threshold = u,
#            scale = ~ MEI, shape = ~ 1, free = ~ cos1 + sen1)
#
# The formulas are translated into the character interface (loc_vars,
# scale_vars, shape_vars, free_vars) and a data frame whose response column
# is `y`, so the rest of the package is unchanged.
#
# Contents:
#   - .formula_vars()      : column names of one formula's right-hand side
#   - .parse_nhpp_formula(): full translation (internal)
#   - .with_response()     : adds `y` to new data for formula fits (internal)
# =============================================================================

# Column names on the right-hand side of `f`. Terms must be plain column
# names of `data` (transformations and interactions are created as columns
# beforehand); `.` expands to every column except the response; the
# intercept is always included and cannot be removed.
.formula_vars <- function(f, data, response, what) {
  if (is.null(f)) return(NULL)
  if (!inherits(f, "formula"))
    stop(sprintf("fit_nhpp: `%s` must be a one-sided formula such as ~ x1 + x2.",
                 what))
  rhs <- f[[length(f)]]
  if (length(f) == 3L && what != "formula")
    stop(sprintf("fit_nhpp: `%s` must be a one-sided formula (no response).",
                 what))
  rhs_f <- stats::as.formula(call("~", rhs), env = environment(f))
  cols  <- setdiff(names(data), response)
  tt <- tryCatch(
    stats::terms(rhs_f, data = data[, cols, drop = FALSE]),
    error = function(e)
      stop(sprintf("fit_nhpp: cannot read the `%s` formula: %s",
                   what, conditionMessage(e)), call. = FALSE))
  if (attr(tt, "intercept") == 0L)
    stop(sprintf(paste0("fit_nhpp: the intercept cannot be removed in `%s`; ",
                        "every parameter keeps its intercept."), what))
  if (length(attr(tt, "offset")) > 0L)
    stop(sprintf("fit_nhpp: offsets are not supported in `%s`.", what))
  labs <- attr(tt, "term.labels")
  if (length(labs) == 0L) return(NULL)
  bad <- labs[!labs %in% names(data)]
  if (length(bad) > 0L)
    stop(sprintf(paste0(
      "fit_nhpp: terms of `%s` must be column names of `data`; not found: %s. ",
      "Create transformed or interaction columns first, for example ",
      "data$x1_x2 <- data$x1 * data$x2."), what, paste(bad, collapse = ", ")))
  if (response %in% labs)
    stop(sprintf("fit_nhpp: the response `%s` cannot be a covariate in `%s`.",
                 response, what))
  labs
}

# Translates the formula interface into the arguments of the character one.
.parse_nhpp_formula <- function(formula, data, scale, shape, free) {
  if (is.null(data) || !is.data.frame(data))
    stop("fit_nhpp: with a formula, `data` must be a data frame.")
  if (length(formula) != 3L)
    stop("fit_nhpp: the formula must have a response, e.g. y ~ x1 + x2.")
  lhs <- formula[[2L]]
  if (!is.name(lhs))
    stop(paste0("fit_nhpp: the response must be a column name of `data`; ",
                "create transformed responses as columns first."))
  response <- as.character(lhs)
  if (!response %in% names(data))
    stop(sprintf("fit_nhpp: response `%s` not found in `data`.", response))
  if (response != "y" && "y" %in% names(data))
    stop(paste0("fit_nhpp: `data` has a column `y` that is not the response; ",
                "rename it, because `y` is reserved for the response."))

  loc_vars   <- .formula_vars(formula, data, response, "formula")
  scale_vars <- .formula_vars(scale,   data, response, "scale")
  shape_vars <- .formula_vars(shape,   data, response, "shape")
  free_vars  <- .formula_vars(free,    data, response, "free")

  used <- unique(c(loc_vars, scale_vars, shape_vars))
  stray <- setdiff(free_vars, used)
  if (length(stray) > 0L)
    stop(sprintf(paste0("fit_nhpp: `free` terms must appear in the location, ",
                        "scale or shape formula: %s"),
                 paste(stray, collapse = ", ")))

  df <- data
  df$y <- data[[response]]
  list(df = df, loc_vars = loc_vars, scale_vars = scale_vars,
       shape_vars = shape_vars, free_vars = free_vars, response = response,
       formula = list(location = formula, scale = scale, shape = shape,
                      free = free))
}

# For a model fitted with the formula interface and a response other than
# `y`, functions that take new `data` (marginalize, bootstrap, backtest,
# refit_nhpp) accept the data with the original response name.
.with_response <- function(fit, data) {
  r <- fit$response
  if (is.data.frame(data) && !"y" %in% names(data) &&
      !is.null(r) && r %in% names(data))
    data$y <- data[[r]]
  data
}
