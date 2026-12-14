#' Inequality incidence curves for the generalised entropy family
#'
#' Assigns the change in a generalised entropy index between a base and an end
#' distribution to the ranks of the income distribution.
#'
#' The generalised entropy index is
#' \deqn{GE(\alpha) = \int_0^1 \phi_\alpha(q(p))\, dp, \qquad
#'       \phi_\alpha(q) = \frac{q^\alpha - 1}{\alpha(\alpha - 1)},}
#' where \eqn{q(p)} is income at rank \eqn{p} relative to the mean. The mean
#' log deviation is \eqn{\alpha = 0}, with \eqn{\phi_0(q) = -\log q}, and the
#' Theil index is \eqn{\alpha = 1}, with \eqn{\phi_1(q) = q \log q}. Larger
#' values of \eqn{\alpha} make the index more sensitive to the top of the
#' distribution. The incidence curve at reference rank \eqn{r} is
#' \deqn{c_r(p) = \phi_\alpha(q_1(p)) - \phi_\alpha(q_0(p)) -
#'       \phi_\alpha'(q_0(r))\, \Delta q(p).}
#' Unlike the generalised Gini, the contribution of a rank depends on the
#' levels of its normalised income in the two years, not only on their
#' difference.
#'
#' Estimation follows [iic_gini()], with weighted sample quantiles
#' (`method = "QR"`) or transformation models (`method = "TM"`).
#'
#' @section Reference ranks:
#' `reference` accepts ranks between 0 and 1 and four rules, which can be
#' mixed and given together:
#' * `"median"`: \eqn{r = 1/2}.
#' * `"uniform"`: the counterpart of a share gain is spread equally across all
#'   ranks. The reference rank is the base-year rank of the harmonic mean for
#'   the mean log deviation and of the geometric mean for the Theil index.
#' * `"proportional"`: the counterpart is taken from each rank in proportion
#'   to its base-year share. The reference rank is the base-year rank of the
#'   mean for the mean log deviation and of \eqn{\mu_0 e^{T_0}} for the Theil
#'   index.
#' * `"top"`: the counterpart is taken from the richest rank, \eqn{r = 1}.
#'
#' For the rules, the constant \eqn{k} is computed directly and the reported
#' rank is the base-year rank of the income at which the weight is zero.
#'
#' @inheritParams iic_gini
#' @param alpha Sensitivity parameter. `alpha = 0` is the mean log deviation
#'   and `alpha = 1` the Theil index. For `alpha <= 0` all incomes must be
#'   strictly positive, and otherwise nonnegative.
#'
#' @return An object of class `iic`, as described in [iic_gini()].
#'
#' @references
#' Shorrocks, A. F. (1980). The class of additively decomposable inequality
#' measures. *Econometrica*, 48(3), 613-625.
#'
#' @seealso [iic_gini()] for the generalised Gini family.
#'
#' @examples
#' set.seed(1)
#' y0 <- rlnorm(2000, 0, 0.85)
#' y1 <- rlnorm(2000, 0.1, 0.78)
#'
#' # Mean log deviation and Theil index
#' mld <- iic_ge(y0, y1, alpha = 0, bins = 100)
#' theil <- iic_ge(y0, y1, alpha = 1, reference = c("median", "uniform"),
#'                 bins = 100)
#' theil$references
#' plot(theil, type = "cumulative")
#'
#' @export
iic_ge <- function(y0, y1, w0 = NULL, w1 = NULL, alpha = 0,
                   reference = "median", groups = NULL, bins = 1000,
                   ranks = seq(0, 1, by = 0.001), method = "QR",
                   order = 200, tm_control = list(),
                   return_steps = FALSE) {

  if (!is.numeric(alpha) || length(alpha) != 1 || !is.finite(alpha)) {
    stop("alpha must be a single finite number.", call. = FALSE)
  }
  groups <- check_arguments(groups, bins, ranks)
  labels <- reference_labels(reference)

  method <- check_method(method)
  estimated <- estimate_samples(y0, y1, w0, w1, method, order, tm_control)
  sample0 <- estimated$sample0
  sample1 <- estimated$sample1

  if (alpha <= 0 && (min(sample0$y) <= 0 || min(sample1$y) <= 0)) {
    stop("For alpha <= 0, all incomes must be strictly positive.",
         call. = FALSE)
  }
  if (alpha > 0 && (min(sample0$y) < 0 || min(sample1$y) < 0)) {
    stop("For alpha > 0, all incomes must be nonnegative.", call. = FALSE)
  }

  extra_breaks <- c(unlist(groups), seq(0, 1, length.out = bins + 1), ranks)
  built <- build_partition(sample0, sample1, extra_breaks)
  partition <- built$partition
  if (built$mu0 <= 0 || built$mu1 <= 0) {
    stop("Mean income must be positive in both years.", call. = FALSE)
  }

  # The integrand and its derivative.
  phi <- function(q) {
    if (alpha == 0) {
      return(-log(q))
    }
    if (alpha == 1) {
      return(ifelse(q > 0, q * log(q), 0))
    }
    (q^alpha - 1) / (alpha * (alpha - 1))
  }
  phi_prime <- function(q) {
    if (alpha == 1) {
      return(log(q) + 1)
    }
    q^(alpha - 1) / (alpha - 1)
  }
  # Normalised income at which the derivative takes the value v.
  phi_prime_inverse <- function(v) {
    if (alpha == 1) {
      return(exp(v - 1))
    }
    ((alpha - 1) * v)^(1 / (alpha - 1))
  }

  # Normalised base-year income at rank r, from the interval containing r.
  q0_at <- function(r) {
    index <- findInterval(r, partition$upper, left.open = TRUE) + 1
    index <- pmin(pmax(index, 1), nrow(partition))
    partition$q0[index]
  }
  # Base-year rank of normalised income q, as the share of ranks at or below.
  rank_of <- function(q) {
    sum(partition$width[partition$q0 <= q])
  }

  phi0 <- phi(partition$q0)
  phi1 <- phi(partition$q1)
  GE0 <- sum(phi0 * partition$width)
  GE1 <- sum(phi1 * partition$width)
  change <- GE1 - GE0

  # Average weight over the move from q0 to q1 at each rank, and the weight
  # at q0 where the share did not change.
  average_weight <- ifelse(partition$delta_q != 0,
                           (phi1 - phi0) / partition$delta_q,
                           phi_prime(partition$q0))

  reference_rows <- list()
  results <- list()

  for (label in labels) {
    if (label == "median") {
      r <- 0.5
      k <- -phi_prime(q0_at(r))
    } else if (label == "uniform") {
      k <- -sum(phi_prime(partition$q0) * partition$width)
      r <- rank_of(phi_prime_inverse(-k))
    } else if (label == "proportional") {
      k <- -sum(phi_prime(partition$q0) * partition$q0 * partition$width)
      r <- rank_of(phi_prime_inverse(-k))
    } else if (label == "top") {
      r <- 1
      k <- -phi_prime(q0_at(r))
    } else {
      r <- as.numeric(label)
      k <- -phi_prime(q0_at(r))
    }

    contribution <- (phi1 - phi0 + k * partition$delta_q) * partition$width
    weight <- average_weight + k
    weight_at <- function(p) phi_prime(q0_at(p)) + k

    reference_rows[[label]] <- data.frame(reference = label, rank = r, k = k)
    results[[label]] <- summarise_reference(
      partition, label, contribution, weight, weight_at,
      groups, bins, ranks, change, return_steps
    )
  }

  index_name <- paste0("Generalised entropy (alpha = ", alpha, ")")
  if (alpha == 0) index_name <- "Mean log deviation"
  if (alpha == 1) index_name <- "Theil"

  assemble_result(index_name, GE0, GE1, built, reference_rows, results,
                  settings = list(family = "ge", alpha = alpha, bins = bins,
                                  method = method),
                  tm = estimated$tm)
}
