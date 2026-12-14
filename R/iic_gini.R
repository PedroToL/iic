#' Inequality incidence curves for the generalised Gini family
#'
#' Assigns the change in a generalised Gini index between a base and an end
#' distribution to the ranks of the income distribution.
#'
#' The generalised Gini index is
#' \deqn{G(\nu) = \int_0^1 a_\nu(p)\, q(p)\, dp, \qquad
#'       a_\nu(p) = 1 - \nu (1 - p)^{\nu - 1}, \qquad \nu > 1,}
#' where \eqn{q(p)} is income at rank \eqn{p} relative to the mean. The Gini
#' coefficient is \eqn{\nu = 2}, and larger values of \eqn{\nu} give more
#' weight to the bottom of the distribution. The incidence curve at reference
#' rank \eqn{r} is
#' \deqn{c_r(p) = [a_\nu(p) - a_\nu(r)]\, \Delta q(p),}
#' so each rank's contribution is its change in income share times a weight
#' that is zero at the reference rank.
#'
#' @section Estimators:
#' `method` chooses how each year's quantile function is estimated.
#' * `"QR"` (the default) uses the weighted sample quantile, the solution of a
#'   weighted quantile regression on a constant. It is a step function of
#'   rank, so on the intervals formed by the cumulative weight shares of both
#'   samples both quantile functions are constant. Every contribution is an
#'   exact finite sum over these intervals, and the contributions add up
#'   exactly to the change in the weighted sample index. No smoothing
#'   parameter is needed, but the curve is not continuous.
#' * `"TM"` fits each year an unconditional transformation model,
#'   \eqn{F(y) = \Phi(\eta(y))}, with \eqn{\eta} a monotone Bernstein
#'   polynomial of degree `order` in log income, by weighted maximum
#'   likelihood with the mlt package. The fitted quantile functions are
#'   smooth, and the curve is computed from them at `tm_control$n_ranks`
#'   equally spaced ranks, so its contributions add up to the change in the
#'   index of the fitted distributions. It needs strictly positive incomes and
#'   the packages mlt, basefun and variables.
#'
#' @section Reference ranks:
#' `reference` accepts ranks between 0 and 1 and four rules, which can be
#' mixed and given together:
#' * `"median"`: \eqn{r = 1/2}.
#' * `"uniform"`: the counterpart of a share gain is spread equally across all
#'   ranks, giving \eqn{k = 0} and \eqn{r = 1 - \nu^{-1/(\nu - 1)}}, which is
#'   the median for the Gini.
#' * `"proportional"`: the counterpart is taken from each rank in proportion
#'   to its base-year share, giving \eqn{k = -G_0(\nu)}. For the Gini,
#'   \eqn{r = (1 + G_0)/2}.
#' * `"top"`: the counterpart is taken from the richest rank, \eqn{r = 1}.
#'
#' @param y0,y1 Numeric vectors of incomes in the base and end year. In place
#'   of the data, `y0` can be an estimate from [iic_estimate()], in which case
#'   `y1`, `w0`, `w1`, `method`, `order` and `tm_control` are ignored and the
#'   estimate is reused without refitting.
#' @param w0,w1 Numeric vectors of sampling weights, or `NULL` for equal
#'   weights. Observations with missing values or zero weight are dropped.
#' @param nu Inequality aversion parameter, greater than 1. The Gini
#'   coefficient is `nu = 2`.
#' @param reference Reference ranks, as rule names (`"median"`, `"uniform"`,
#'   `"proportional"`, `"top"`) or numbers between 0 and 1. Several can be
#'   given at once.
#' @param groups A named list of rank intervals `c(lower, upper)` whose
#'   contributions are reported. Deciles by default.
#' @param bins Number of equal intervals of rank on which the curve is
#'   reported, as the average contribution per unit of rank in each. The
#'   default of 1000 suits samples of tens of thousands of observations; use
#'   fewer with smaller samples.
#' @param ranks Ranks at which the cumulative curve and the delta Lorenz curve
#'   are reported.
#' @param method `"QR"` for weighted sample quantiles or `"TM"` for a
#'   transformation model. See the section on estimators.
#' @param order Order of the Bernstein polynomial when `method = "TM"`, which
#'   acts as a smoothing parameter. Ignored for `"QR"`.
#' @param tm_control A list of settings for `method = "TM"`: `n_incomes`,
#'   the number of incomes, equally spaced in logs, at which the fitted
#'   distribution function is evaluated and inverted (default 50000);
#'   `n_ranks`, the number of equally spaced ranks at which the fitted
#'   quantile function is computed (default 20000); and the optimiser settings
#'   `algorithm` (default `"NLOPT_LD_SLSQP"`), `ftol_rel` (default `1e-11`)
#'   and `maxeval` (default 1500).
#' @param return_steps If `TRUE`, also returns the curve on every interval of
#'   the partition, which has about as many rows per reference as the two
#'   samples together.
#'
#' @return An object of class `iic`, a list with
#' \describe{
#'   \item{indices}{The index in each year, its change, and the two means.}
#'   \item{references}{The rank and the constant \eqn{k} of each reference.}
#'   \item{curve}{For each reference and each of the `bins` intervals, the
#'     average contribution per unit of rank, the average share change per
#'     unit of rank, the weight on a small share change at the interval
#'     midpoint evaluated at base-year income, and the growth of mean income
#'     within the interval.}
#'   \item{cumulative}{For each reference and each rank in `ranks`, the
#'     cumulative contribution of all lower ranks and the delta Lorenz curve.}
#'   \item{groups}{For each reference and group, the change in the group's
#'     income share and its contribution.}
#'   \item{steps}{The curve on every interval of the partition, if
#'     `return_steps = TRUE`, and `NULL` otherwise.}
#'   \item{check}{For each reference, the sum of all contributions minus the
#'     change in the index, which should be zero up to rounding.}
#'   \item{settings}{The arguments used.}
#'   \item{tm}{For `method = "TM"`, the order, the two fitted models, their
#'     fitted quantiles, their convergence codes (0 when the optimiser
#'     converged), and the settings; `NULL` for `"QR"`.}
#' }
#'
#' @references
#' Ferreira, F. H. G., Firpo, S. and Galvao, A. F. (2019). Actual and
#' counterfactual growth incidence and delta Lorenz curves: Estimation and
#' inference. *Journal of Applied Econometrics*, 34(3), 385-402.
#'
#' Jenkins, S. P. and Van Kerm, P. (2006). Trends in income inequality,
#' pro-poor income growth, and income mobility. *Oxford Economic Papers*,
#' 58(3), 531-548.
#'
#' @seealso [iic_ge()] for the generalised entropy family.
#'
#' @examples
#' set.seed(1)
#' y0 <- rlnorm(2000, 0, 0.85)
#' y1 <- rlnorm(2000, 0.1, 0.78)
#'
#' fit <- iic_gini(y0, y1, reference = c("median", "proportional"), bins = 100)
#' fit
#' plot(fit, reference = "median")
#'
#' \donttest{
#' # The same curve from transformation models, if mlt is installed
#' if (requireNamespace("mlt", quietly = TRUE)) {
#'   smooth <- iic_gini(y0, y1, method = "TM", order = 50, bins = 100)
#'   smooth$indices
#' }
#' }
#'
#' # Contributions of the bottom 40%, the middle 50% and the top 10%
#' segments <- list("Bottom 40" = c(0, 0.4), "Middle 50" = c(0.4, 0.9),
#'                  "Top 10" = c(0.9, 1))
#' iic_gini(y0, y1, groups = segments, bins = 100)$groups
#'
#' @export
iic_gini <- function(y0, y1 = NULL, w0 = NULL, w1 = NULL, nu = 2,
                     reference = "median", groups = NULL, bins = 1000,
                     ranks = seq(0, 1, by = 0.001), method = "QR",
                     order = 200, tm_control = list(),
                     return_steps = FALSE) {

  if (!is.numeric(nu) || length(nu) != 1 || nu <= 1) {
    stop("nu must be a single number greater than 1.", call. = FALSE)
  }
  groups <- check_arguments(groups, bins, ranks)
  labels <- reference_labels(reference)

  estimated <- get_estimate(y0, y1, w0, w1, method, order, tm_control)
  method <- estimated$method
  sample0 <- estimated$sample0
  sample1 <- estimated$sample1
  extra_breaks <- c(unlist(groups), seq(0, 1, length.out = bins + 1), ranks)
  built <- build_partition(sample0, sample1, extra_breaks)
  partition <- built$partition
  if (built$mu0 <= 0 || built$mu1 <= 0) {
    stop("Mean income must be positive in both years.", call. = FALSE)
  }

  # Integral of the weight a(p) over each interval, in closed form.
  a_integral <- partition$width +
    (1 - partition$upper)^nu - (1 - partition$lower)^nu
  a_at <- function(p) 1 - nu * (1 - p)^(nu - 1)

  G0 <- sum(a_integral * partition$q0)
  G1 <- sum(a_integral * partition$q1)
  change <- G1 - G0

  # For a rule, k comes first and the rank solves a(r) + k = 0.
  rank_from_k <- function(k) 1 - ((1 + k) / nu)^(1 / (nu - 1))

  reference_rows <- list()
  results <- list()

  for (label in labels) {
    if (label == "median") {
      r <- 0.5
      k <- -a_at(r)
    } else if (label == "uniform") {
      k <- 0
      r <- rank_from_k(k)
    } else if (label == "proportional") {
      k <- -G0
      r <- rank_from_k(k)
    } else if (label == "top") {
      r <- 1
      k <- -1
    } else {
      r <- as.numeric(label)
      k <- -a_at(r)
    }

    contribution <- (a_integral + k * partition$width) * partition$delta_q
    weight <- a_integral / partition$width + k
    weight_at <- function(p) a_at(p) + k

    reference_rows[[label]] <- data.frame(reference = label, rank = r, k = k)
    results[[label]] <- summarise_reference(
      partition, label, contribution, weight, weight_at,
      groups, bins, ranks, change, return_steps
    )
  }

  index_name <- if (nu == 2) "Gini" else paste0("Generalised Gini (nu = ", nu, ")")

  assemble_result(index_name, G0, G1, built, reference_rows, results,
                  settings = list(family = "gini", nu = nu, bins = bins,
                                  method = method),
                  tm = estimated$tm)
}
