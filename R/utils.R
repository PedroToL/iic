# Shared steps for iic_gini() and iic_ge().

# Drops missing values and zero weights, sorts by income, and computes the
# cumulative weight share F of the ordered observations.
#' @noRd
prepare_sample <- function(y, w, name) {
  if (!is.numeric(y)) {
    stop(name, " must be a numeric vector of incomes.", call. = FALSE)
  }
  if (is.null(w)) {
    w <- rep(1, length(y))
  }
  if (length(w) != length(y)) {
    stop("Incomes and weights must have the same length for ", name, ".",
         call. = FALSE)
  }
  if (any(w < 0, na.rm = TRUE)) {
    stop("Weights must be nonnegative.", call. = FALSE)
  }

  keep <- !is.na(y) & !is.na(w) & w > 0
  y <- y[keep]
  w <- w[keep]
  if (length(y) < 2) {
    stop(name, " needs at least two observations with positive weight.",
         call. = FALSE)
  }

  order_y <- order(y)
  y <- y[order_y]
  w <- w[order_y]

  F <- cumsum(w) / sum(w)
  F[length(F)] <- 1

  list(y = y, w = w, F = F)
}


# Weighted sample quantile at ranks p, Q(p) = y_i for F_(i-1) < p <= F_i.
# This is the solution of a weighted quantile regression on a constant.
#' @noRd
quantile_at <- function(sample, p) {
  index <- findInterval(p, sample$F, left.open = TRUE) + 1
  index[index < 1] <- 1
  index[index > length(sample$y)] <- length(sample$y)
  sample$y[index]
}


# Partition of [0, 1] formed by the cumulative weight shares of both samples
# and any extra breakpoints, with normalised incomes q_t = Q_t / mu_t. On each
# interval both quantile functions are constant, so the integral of Q_t over
# the partition is the weighted mean.
#' @noRd
build_partition <- function(sample0, sample1, extra_breaks) {
  breaks <- c(0, sample0$F, sample1$F, extra_breaks)
  breaks <- sort(unique(pmin(pmax(breaks, 0), 1)))

  lower <- breaks[-length(breaks)]
  upper <- breaks[-1]
  keep <- upper > lower
  lower <- lower[keep]
  upper <- upper[keep]

  width <- upper - lower
  rank <- (lower + upper) / 2

  Q0 <- quantile_at(sample0, rank)
  Q1 <- quantile_at(sample1, rank)
  mu0 <- sum(Q0 * width)
  mu1 <- sum(Q1 * width)

  partition <- data.frame(
    lower = lower,
    upper = upper,
    width = width,
    rank = rank,
    Q0 = Q0,
    Q1 = Q1,
    q0 = Q0 / mu0,
    q1 = Q1 / mu1
  )
  partition$delta_q <- partition$q1 - partition$q0

  list(partition = partition, mu0 = mu0, mu1 = mu1)
}


# Checks the arguments shared by both functions and returns the groups,
# deciles if none are given.
#' @noRd
check_arguments <- function(groups, bins, ranks) {
  if (length(bins) != 1 || bins < 1 || bins != round(bins)) {
    stop("bins must be a positive integer.", call. = FALSE)
  }
  if (!is.numeric(ranks) || any(ranks < 0) || any(ranks > 1)) {
    stop("ranks must lie between 0 and 1.", call. = FALSE)
  }

  if (is.null(groups)) {
    groups <- list()
    for (d in 1:10) {
      groups[[paste0("D", d)]] <- c((d - 1) / 10, d / 10)
    }
  }
  if (!is.list(groups) || is.null(names(groups)) || any(names(groups) == "")) {
    stop("groups must be a named list of rank intervals.", call. = FALSE)
  }
  for (g in names(groups)) {
    bounds <- groups[[g]]
    if (length(bounds) != 2 || bounds[1] < 0 || bounds[2] > 1 ||
        bounds[1] >= bounds[2]) {
      stop("Group ", g, " must be c(lower, upper) with ",
           "0 <= lower < upper <= 1.", call. = FALSE)
    }
  }
  groups
}


# Labels references, so that rule names and numeric ranks can be mixed.
#' @noRd
reference_labels <- function(reference) {
  labels <- as.character(reference)
  rules <- c("median", "uniform", "proportional", "top")
  for (label in labels) {
    if (!label %in% rules) {
      r <- suppressWarnings(as.numeric(label))
      if (is.na(r) || r < 0 || r > 1) {
        stop("Reference ", label, " is neither a rule (median, uniform, ",
             "proportional, top) nor a rank between 0 and 1.", call. = FALSE)
      }
    }
  }
  if (any(duplicated(labels))) {
    stop("Each reference can be given only once.", call. = FALSE)
  }
  labels
}


# Builds the outputs for one reference, given the contribution of each
# interval of the partition and the weight on the share change in it.
#' @noRd
summarise_reference <- function(partition, label, contribution, weight,
                                weight_at, groups, bins, ranks, change,
                                return_steps) {

  running_contribution <- c(0, cumsum(contribution))
  running_share <- c(0, cumsum(partition$delta_q * partition$width))

  # Cumulative curves at the requested ranks. Each rank is a breakpoint, so
  # the number of intervals ending at or below it gives the exact sum.
  ending <- findInterval(ranks, partition$upper)
  cumulative <- data.frame(
    reference = label,
    rank = ranks,
    cumulative = running_contribution[ending + 1],
    delta_lorenz = running_share[ending + 1]
  )

  # Average contribution per unit of rank within equal intervals, with the
  # average share change and the growth of mean income within each interval.
  bin_bounds <- seq(0, 1, length.out = bins + 1)
  bin_index <- findInterval(partition$rank, bin_bounds)
  bin_width <- 1 / bins
  bin_rank <- (bin_bounds[-1] + bin_bounds[-(bins + 1)]) / 2

  bin_contribution <- rep(0, bins)
  bin_share <- rep(0, bins)
  bin_income0 <- rep(0, bins)
  bin_income1 <- rep(0, bins)
  for (b in 1:bins) {
    inside <- bin_index == b
    bin_contribution[b] <- sum(contribution[inside])
    bin_share[b] <- sum(partition$delta_q[inside] * partition$width[inside])
    bin_income0[b] <- sum(partition$Q0[inside] * partition$width[inside])
    bin_income1[b] <- sum(partition$Q1[inside] * partition$width[inside])
  }

  curve <- data.frame(
    reference = label,
    rank = bin_rank,
    lower = bin_bounds[-(bins + 1)],
    upper = bin_bounds[-1],
    gic = bin_income1 / bin_income0 - 1,
    delta_q = bin_share / bin_width,
    weight = weight_at(bin_rank),
    contribution = bin_contribution / bin_width
  )

  # Contributions of groups of ranks.
  group_rows <- list()
  for (g in names(groups)) {
    bounds <- groups[[g]]
    inside <- partition$rank > bounds[1] & partition$rank < bounds[2]
    group_rows[[g]] <- data.frame(
      reference = label,
      group = g,
      lower = bounds[1],
      upper = bounds[2],
      share_change = sum(partition$delta_q[inside] * partition$width[inside]),
      contribution = sum(contribution[inside])
    )
  }

  steps <- NULL
  if (return_steps) {
    steps <- data.frame(
      reference = label,
      lower = partition$lower,
      upper = partition$upper,
      q0 = partition$q0,
      q1 = partition$q1,
      delta_q = partition$delta_q,
      weight = weight,
      contribution = contribution / partition$width
    )
  }

  list(
    cumulative = cumulative,
    curve = curve,
    groups = do.call(rbind, group_rows),
    steps = steps,
    check = sum(contribution) - change
  )
}


# Stacks the outputs of all references into the object returned to the user.
#' @noRd
assemble_result <- function(index_name, I0, I1, built, reference_rows,
                            results, settings, tm = NULL) {
  cumulative <- list()
  curve <- list()
  groups <- list()
  steps <- list()
  check <- c()
  for (label in names(results)) {
    cumulative[[label]] <- results[[label]]$cumulative
    curve[[label]] <- results[[label]]$curve
    groups[[label]] <- results[[label]]$groups
    steps[[label]] <- results[[label]]$steps
    check[label] <- results[[label]]$check
  }

  stack <- function(tables) {
    out <- do.call(rbind, tables)
    if (!is.null(out)) rownames(out) <- NULL
    out
  }

  references <- stack(reference_rows)

  result <- list(
    indices = data.frame(
      index = index_name,
      base = I0,
      end = I1,
      change = I1 - I0,
      mean_base = built$mu0,
      mean_end = built$mu1
    ),
    references = references,
    cumulative = stack(cumulative),
    curve = stack(curve),
    groups = stack(groups),
    steps = stack(steps),
    check = check,
    settings = settings,
    tm = tm
  )
  class(result) <- "iic"
  result
}
