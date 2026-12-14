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


# Estimates both years' quantile functions with the chosen method and returns
# the two samples, together with the fitted models for "TM".
#' @noRd
estimate_samples <- function(y0, y1, w0, w1, method, order, tm_control) {
  sample0 <- prepare_sample(y0, w0, "y0")
  sample1 <- prepare_sample(y1, w1, "y1")

  if (method == "QR") {
    return(list(sample0 = sample0, sample1 = sample1, tm = NULL))
  }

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

  # The fitted quantiles enter as samples with equal weights.
  smooth0 <- prepare_sample(fitted_quantiles(fit0, sample0$y, settings), NULL, "y0")
  smooth1 <- prepare_sample(fitted_quantiles(fit1, sample1$y, settings), NULL, "y1")

  tm <- list(
    order = order,
    models = list(base = fit0, end = fit1),
    convergence = c(base = fit0$convergence, end = fit1$convergence),
    settings = settings
  )
  list(sample0 = smooth0, sample1 = smooth1, tm = tm)
}


# Checks the method argument.
#' @noRd
check_method <- function(method) {
  if (length(method) != 1 || !method %in% c("QR", "TM")) {
    stop("method must be \"QR\" or \"TM\".", call. = FALSE)
  }
  method
}
