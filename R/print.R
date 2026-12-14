#' Print an inequality incidence curve
#'
#' Prints the index in each year and its change, the reference ranks and their
#' constants, and the contributions of each group of ranks under each
#' reference, with the gap between the sum of the contributions and the change
#' in the index.
#'
#' @param x An object of class `iic`, from [iic_gini()] or [iic_ge()].
#' @param digits Number of significant digits to print.
#' @param ... Ignored.
#'
#' @return `x`, invisibly.
#'
#' @export
print.iic <- function(x, digits = 4, ...) {

  # Fixed decimals, enough to show the largest value with `digits`
  # significant digits, so that a column never switches to scientific notation.
  fixed <- function(values) {
    largest <- max(abs(values))
    decimals <- digits
    if (largest > 0) {
      decimals <- max(0, digits - 1 - floor(log10(largest)))
    }
    formatC(values, format = "f", digits = decimals)
  }

  index <- x$indices

  cat("Inequality incidence curve:", index$index, "\n")
  if (identical(x$settings$method, "TM")) {
    cat("Estimator: transformation model of order", x$tm$order, "\n\n")
  } else {
    cat("Estimator: weighted sample quantiles\n\n")
  }
  cat("Base:  ", format(index$base, digits = digits), "\n")
  cat("End:   ", format(index$end, digits = digits), "\n")
  cat("Change:", format(index$change, digits = digits), "\n\n")

  cat("Reference ranks\n")
  references <- x$references
  references$rank <- signif(references$rank, digits)
  references$k <- signif(references$k, digits)
  print(references, row.names = FALSE)

  cat("\nContributions of groups of ranks\n")
  labels <- x$references$reference
  first <- x$groups$reference == labels[1]
  table <- data.frame(
    group = x$groups$group[first],
    share_change = fixed(x$groups$share_change[first])
  )
  contributions <- fixed(x$groups$contribution)
  for (label in labels) {
    rows <- x$groups$reference == label
    table[[label]] <- contributions[rows]
  }
  print(table, row.names = FALSE)

  cat("\nLargest gap between the sum of contributions and the change:",
      format(max(abs(x$check)), digits = 2), "\n")
  invisible(x)
}
