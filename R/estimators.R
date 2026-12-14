# The two estimators of each year's quantile function.
#
# "QR"  the weighted sample quantile, the solution of a weighted quantile
#       regression on a constant.
# "TM"  the quantile function of an unconditional transformation model,
#       F(y) = Phi(eta(y)), with eta a monotone Bernstein polynomial of the
#       given order in log income, fitted by weighted maximum likelihood with
#       the mlt package.
#
# Both return the two samples in the form the rest of the package uses. For
# "TM" these are the fitted quantiles at equally spaced ranks with equal
# weights, so every curve is then computed exactly as for "QR", and the
# contributions add up to the change in the index of the fitted distributions.


# Default settings of the transformation model, completed with any the user
# gives.
#' @noRd
tm_settings <- function(tm_control) {
  settings <- list(
    n_incomes = 50000,
    n_ranks   = 20000,
    algorithm = "NLOPT_LD_SLSQP",
    ftol_rel  = 1e-11,
    maxeval   = 1500L
  )
  unknown <- setdiff(names(tm_control), names(settings))
  if (length(unknown) > 0) {
    stop("Unknown entries in tm_control: ", paste(unknown, collapse = ", "),
         call. = FALSE)
  }
  for (name in names(tm_control)) {
    settings[[name]] <- tm_control[[name]]
  }
  settings
}


# Weighted maximum likelihood fit of the transformation model for one year.
#' @noRd
fit_transformation <- function(y, w, order, settings) {
  variable <- variables::numeric_var("income", support = range(y),
                                     bounds = c(0, Inf))
  basis <- basefun::Bernstein_basis(variable, order = order, ui = "increasing",
                                    log_first = TRUE)
  model <- mlt::ctm(response = basis, todistr = "Normal")
  optimiser <- mlt::mltoptim(nloptr = list(algorithm = settings$algorithm,
                                           ftol_rel = settings$ftol_rel,
                                           maxeval = settings$maxeval))["nloptr"]
  mlt::mlt(model, data = data.frame(income = y), weights = w,
           scaleparm = FALSE, optim = optimiser)
}


# Quantile function of a fitted model at equally spaced ranks. The
# distribution function is evaluated on a fine grid of incomes, equally spaced
# in logs over the support, and inverted by linear interpolation.
#' @noRd
fitted_quantiles <- function(fit, y, settings) {
  grid <- exp(seq(log(min(y)), log(max(y)), length.out = settings$n_incomes))
  F <- as.numeric(stats::predict(fit, newdata = data.frame(income = grid),
                                 type = "distribution"))
  ranks <- (seq_len(settings$n_ranks) - 0.5) / settings$n_ranks
  stats::approx(F, grid, xout = ranks, rule = 2, ties = "ordered")$y
}


#' Estimate the two quantile functions once
#'
#' Estimates the base-year and end-year quantile functions with weighted
#' sample quantiles or with transformation models, so that [iic_gini()] and
#' [iic_ge()] can compute curves for several indices and references from the
#' same estimates. Passing the result to those functions in place of the data
#' avoids refitting, which matters for `method = "TM"`.
#'
#' @inheritParams iic_gini
#' @param method `"QR"` for weighted sample quantiles or `"TM"` for
#'   transformation models. See the section on estimators in [iic_gini()].
#'
#' @return An object of class `iic_estimate`, a list with the `method`, the
#'   two estimated samples, and, for `"TM"`, a `tm` element with the order,
#'   the two fitted models, their fitted quantiles, their convergence codes
#'   (0 when the optimiser converged), and the settings.
#'
#' @examples
#' set.seed(1)
#' y0 <- rlnorm(2000, 0, 0.85)
#' y1 <- rlnorm(2000, 0.1, 0.78)
#'
#' estimate <- iic_estimate(y0, y1)
#' gini  <- iic_gini(estimate, bins = 100)
#' theil <- iic_ge(estimate, alpha = 1, bins = 100)
#'
#' \donttest{
#' if (requireNamespace("mlt", quietly = TRUE)) {
#'   smooth <- iic_estimate(y0, y1, method = "TM", order = 50)
#'   smooth
#'   iic_gini(smooth, bins = 100)$indices
#' }
#' }
#'
#' @export
iic_estimate <- function(y0, y1, w0 = NULL, w1 = NULL, method = "QR",
                         order = 200, tm_control = list()) {
  method <- check_method(method)
  sample0 <- prepare_sample(y0, w0, "y0")
  sample1 <- prepare_sample(y1, w1, "y1")

  tm <- NULL
  if (method == "TM") {
    for (package in c("mlt", "basefun", "variables")) {
      if (!requireNamespace(package, quietly = TRUE)) {
        stop("method = \"TM\" needs the ", package, " package.", call. = FALSE)
      }
    }
    if (length(order) != 1 || order < 1 || order != round(order)) {
      stop("order must be a positive integer.", call. = FALSE)
    }
    if (min(sample0$y) <= 0 || min(sample1$y) <= 0) {
      stop("method = \"TM\" models log income, so all incomes must be ",
           "strictly positive.", call. = FALSE)
    }
    settings <- tm_settings(tm_control)

    fit0 <- fit_transformation(sample0$y, sample0$w, order, settings)
    fit1 <- fit_transformation(sample1$y, sample1$w, order, settings)
    quantiles0 <- fitted_quantiles(fit0, sample0$y, settings)
    quantiles1 <- fitted_quantiles(fit1, sample1$y, settings)

    tm <- list(
      order = order,
      models = list(base = fit0, end = fit1),
      quantiles = list(base = quantiles0, end = quantiles1),
      convergence = c(base = fit0$convergence, end = fit1$convergence),
      settings = settings
    )

    # The fitted quantiles enter the curves as samples with equal weights.
    sample0 <- prepare_sample(quantiles0, NULL, "y0")
    sample1 <- prepare_sample(quantiles1, NULL, "y1")
  }

  estimate <- list(method = method, sample0 = sample0, sample1 = sample1,
                   tm = tm)
  class(estimate) <- "iic_estimate"
  estimate
}


#' Print an estimate of the two quantile functions
#'
#' @param x An object of class `iic_estimate`, from [iic_estimate()].
#' @param ... Ignored.
#'
#' @return `x`, invisibly.
#'
#' @export
print.iic_estimate <- function(x, ...) {
  if (x$method == "QR") {
    cat("Estimate of the two quantile functions: weighted sample quantiles\n")
    cat("Observations: ", length(x$sample0$y), " (base) and ",
        length(x$sample1$y), " (end)\n", sep = "")
  } else {
    cat("Estimate of the two quantile functions: transformation models of order ",
        x$tm$order, "\n", sep = "")
    cat("Fitted quantiles at", length(x$tm$quantiles$base), "ranks per year\n")
    cat("Convergence codes: ", x$tm$convergence[["base"]], " (base) and ",
        x$tm$convergence[["end"]], " (end), 0 when the optimiser converged\n",
        sep = "")
  }
  invisible(x)
}


# The estimate a curve function works with, either passed in or computed
# from the data.
#' @noRd
get_estimate <- function(y0, y1, w0, w1, method, order, tm_control) {
  if (inherits(y0, "iic_estimate")) {
    return(y0)
  }
  if (is.null(y1)) {
    stop("Give both y0 and y1, or an estimate from iic_estimate() as y0.",
         call. = FALSE)
  }
  iic_estimate(y0, y1, w0, w1, method = method, order = order,
               tm_control = tm_control)
}


# Checks the method argument.
#' @noRd
check_method <- function(method) {
  if (length(method) != 1 || !method %in% c("QR", "TM")) {
    stop("method must be \"QR\" or \"TM\".", call. = FALSE)
  }
  method
}
