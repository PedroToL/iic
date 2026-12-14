# Colours shared by all plots: blue where a rank lowers the index, red where it
# raises it, and a palette for several references or indices.
colour_lowers <- "#3C6EBC"
colour_raises <- "#BC4A3C"
colour_line <- "#222222"
colour_reference <- "grey45"
colour_palette <- c("#222222", "#3C6EBC", "#BC4A3C", "#5A9E6F", "#8E6BB4",
                    "#C9A227")

theme_iic <- function() {
  ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank(),
                   plot.background = ggplot2::element_rect(fill = "white",
                                                           colour = NA),
                   legend.position = "bottom")
}


# Vertical limits that leave out the top ranks, where single observations can
# make the contribution per unit of rank much larger than anywhere else.
curve_limits <- function(rank, value, tail) {
  body <- value[rank <= 1 - tail]
  if (length(body) == 0) {
    body <- value
  }
  low <- min(body, 0)
  high <- max(body, 0)
  padding <- 0.05 * (high - low)
  c(low - padding, high + padding)
}


#' Plot an inequality incidence curve
#'
#' Draws one of six views of a fit from [iic_gini()] or [iic_ge()]. Each plot
#' is a ggplot object, so it can be restyled with further ggplot2 layers and
#' themes.
#'
#' The six views are
#' * `"curve"`: the average contribution per unit of rank within each
#'   interval, joined across interval midpoints. With one reference, the area
#'   is shaded blue where ranks lower the index and red where they raise it,
#'   and a dashed line marks the reference rank.
#' * `"cumulative"`: the cumulative contribution of all lower ranks, which
#'   ends at the change in the index.
#' * `"groups"`: the contribution of each group of ranks. With one reference
#'   the bars are coloured by sign, and with several they are placed side by
#'   side.
#' * `"weights"`: the weight on a small share change at each rank, evaluated
#'   at base-year income, which is zero at the reference rank.
#' * `"gic"`: the growth of mean income within each interval, with mean
#'   growth as a dashed line.
#' * `"delta_lorenz"`: the change in the income share of all lower ranks.
#'
#' @param x An object of class `iic`, from [iic_gini()] or [iic_ge()].
#' @param type The view to draw, one of `"curve"`, `"cumulative"`,
#'   `"groups"`, `"weights"`, `"gic"` or `"delta_lorenz"`.
#' @param reference References to draw, by label. All by default. The
#'   `"gic"` and `"delta_lorenz"` views do not depend on the reference.
#' @param compare Another fit of the same index on the same data, typically
#'   with the other estimator, drawn in the same panel for comparison. The
#'   two fits are labelled by their estimator, and only one reference is
#'   drawn, the first of `reference`.
#' @param tail Share of the top ranks left out when setting the vertical
#'   scale of the `"curve"` view. The curve is still drawn there and leaves
#'   the panel where it goes beyond the scale. Use `tail = 0` to show the
#'   whole curve.
#' @param ... Ignored.
#'
#' @return A ggplot object.
#'
#' @seealso [plot_comparison()] to draw several fits together.
#'
#' @examples
#' set.seed(1)
#' y0 <- rlnorm(2000, 0, 0.85)
#' y1 <- rlnorm(2000, 0.1, 0.78)
#' fit <- iic_gini(y0, y1, reference = c("median", "proportional"), bins = 100)
#'
#' plot(fit, reference = "median")
#' plot(fit, type = "cumulative")
#' plot(fit, type = "groups")
#'
#' \donttest{
#' # Both estimators in the same panel, if mlt is installed
#' if (requireNamespace("mlt", quietly = TRUE)) {
#'   smooth <- iic_gini(y0, y1, method = "TM", order = 50, bins = 100)
#'   plot(fit, reference = "median", compare = smooth)
#' }
#' }
#'
#' @export
plot.iic <- function(x, type = c("curve", "cumulative", "groups", "weights",
                                 "gic", "delta_lorenz"),
                     reference = NULL, compare = NULL, tail = 0.01, ...) {
  type <- match.arg(type)

  if (is.null(reference)) {
    reference <- x$references$reference
  }
  reference <- as.character(reference)
  missing_reference <- setdiff(reference, x$references$reference)
  if (length(missing_reference) > 0) {
    stop("Reference not in the fit: ",
         paste(missing_reference, collapse = ", "), call. = FALSE)
  }

  if (!is.null(compare)) {
    if (!inherits(compare, "iic")) {
      stop("compare must be a fit from iic_gini() or iic_ge().", call. = FALSE)
    }
    if (compare$indices$index != x$indices$index) {
      stop("compare must be a fit of the same index.", call. = FALSE)
    }
    if (!reference[1] %in% compare$references$reference) {
      stop("Reference ", reference[1], " is not in compare.", call. = FALSE)
    }
    return(plot_estimators(list(x, compare), type, reference[1], tail))
  }

  if (type == "curve") {
    return(plot_curve(x, reference, tail))
  }
  if (type == "cumulative") {
    return(plot_cumulative(x, reference))
  }
  if (type == "groups") {
    return(plot_groups(x, reference))
  }
  if (type == "weights") {
    return(plot_weights(x, reference))
  }
  if (type == "gic") {
    return(plot_gic(x))
  }
  plot_delta_lorenz(x)
}


# Contribution per unit of rank.
plot_curve <- function(x, reference, tail) {
  data <- x$curve[x$curve$reference %in% reference, ]
  data$reference <- factor(data$reference, levels = reference)
  ranks <- x$references[x$references$reference %in% reference, ]
  ranks$reference <- factor(ranks$reference, levels = reference)

  plot <- ggplot2::ggplot(data, ggplot2::aes(x = .data$rank,
                                             y = .data$contribution)) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", colour = "#222222")

  if (length(reference) == 1) {
    data$lowers <- pmin(data$contribution, 0)
    data$raises <- pmax(data$contribution, 0)
    plot <- plot +
      ggplot2::geom_area(data = data, ggplot2::aes(y = .data$lowers),
                         fill = colour_lowers, alpha = 0.25) +
      ggplot2::geom_area(data = data, ggplot2::aes(y = .data$raises),
                         fill = colour_raises, alpha = 0.25) +
      ggplot2::geom_vline(xintercept = ranks$rank, linetype = "dashed",
                          colour = colour_reference) +
      ggplot2::geom_line(colour = colour_line, linewidth = 0.8)
  } else {
    plot <- plot +
      ggplot2::geom_vline(data = ranks,
                          ggplot2::aes(xintercept = .data$rank,
                                       colour = .data$reference),
                          linetype = "dashed", show.legend = FALSE) +
      ggplot2::geom_line(ggplot2::aes(colour = .data$reference),
                         linewidth = 0.8) +
      ggplot2::scale_colour_manual(values = colour_palette, name = "Reference")
  }

  plot +
    ggplot2::coord_cartesian(ylim = curve_limits(data$rank, data$contribution,
                                                 tail)) +
    ggplot2::labs(x = "Rank", y = "Contribution per unit of rank",
                  title = x$indices$index) +
    theme_iic()
}


# Cumulative contribution of all lower ranks.
plot_cumulative <- function(x, reference) {
  data <- x$cumulative[x$cumulative$reference %in% reference, ]
  data$reference <- factor(data$reference, levels = reference)
  end <- data.frame(rank = 1, cumulative = x$indices$change)

  plot <- ggplot2::ggplot(data, ggplot2::aes(x = .data$rank,
                                             y = .data$cumulative)) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", colour = "#222222")

  if (length(reference) == 1) {
    plot <- plot + ggplot2::geom_line(colour = colour_line, linewidth = 0.8)
  } else {
    plot <- plot +
      ggplot2::geom_line(ggplot2::aes(colour = .data$reference),
                         linewidth = 0.8) +
      ggplot2::scale_colour_manual(values = colour_palette, name = "Reference")
  }

  plot +
    ggplot2::geom_point(data = end, size = 2.5, colour = colour_line) +
    ggplot2::annotate("text", x = 1, y = x$indices$change,
                      label = "Change in the index", hjust = 1.05,
                      vjust = -0.8, size = 3.5) +
    ggplot2::labs(x = "Rank", y = "Cumulative contribution",
                  title = x$indices$index) +
    theme_iic()
}


# Contribution of each group of ranks.
plot_groups <- function(x, reference) {
  data <- x$groups[x$groups$reference %in% reference, ]
  data$group <- factor(data$group, levels = unique(x$groups$group))
  data$reference <- factor(data$reference, levels = reference)

  plot <- ggplot2::ggplot(data, ggplot2::aes(x = .data$group,
                                             y = .data$contribution)) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", colour = "#222222")

  if (length(reference) == 1) {
    data$sign <- ifelse(data$contribution < 0, "Lowers the index",
                        "Raises the index")
    plot <- plot +
      ggplot2::geom_col(data = data, ggplot2::aes(fill = .data$sign),
                        width = 0.7) +
      ggplot2::scale_fill_manual(values = c("Lowers the index" = colour_lowers,
                                            "Raises the index" = colour_raises),
                                 name = NULL)
  } else {
    plot <- plot +
      ggplot2::geom_col(ggplot2::aes(fill = .data$reference),
                        position = ggplot2::position_dodge(width = 0.8),
                        width = 0.75) +
      ggplot2::scale_fill_manual(values = colour_palette, name = "Reference")
  }

  plot +
    ggplot2::labs(x = NULL, y = "Contribution", title = x$indices$index) +
    theme_iic()
}


# Weight on a small share change at each rank.
plot_weights <- function(x, reference) {
  data <- x$curve[x$curve$reference %in% reference, ]
  data$reference <- factor(data$reference, levels = reference)
  ranks <- x$references[x$references$reference %in% reference, ]
  ranks$reference <- factor(ranks$reference, levels = reference)

  plot <- ggplot2::ggplot(data, ggplot2::aes(x = .data$rank,
                                             y = .data$weight)) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", colour = "#222222")

  if (length(reference) == 1) {
    plot <- plot +
      ggplot2::geom_vline(xintercept = ranks$rank, linetype = "dashed",
                          colour = colour_reference) +
      ggplot2::geom_line(colour = colour_line, linewidth = 0.8)
  } else {
    plot <- plot +
      ggplot2::geom_vline(data = ranks,
                          ggplot2::aes(xintercept = .data$rank,
                                       colour = .data$reference),
                          linetype = "dashed", show.legend = FALSE) +
      ggplot2::geom_line(ggplot2::aes(colour = .data$reference),
                         linewidth = 0.8) +
      ggplot2::scale_colour_manual(values = colour_palette, name = "Reference")
  }

  plot +
    ggplot2::labs(x = "Rank", y = "Weight on the share change",
                  title = x$indices$index) +
    theme_iic()
}


# Growth of mean income within each interval, and mean growth.
plot_gic <- function(x) {
  first <- x$references$reference[1]
  data <- x$curve[x$curve$reference == first, ]
  mean_growth <- x$indices$mean_end / x$indices$mean_base - 1

  ggplot2::ggplot(data, ggplot2::aes(x = .data$rank, y = .data$gic)) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", colour = "#222222") +
    ggplot2::geom_hline(yintercept = mean_growth, linetype = "dashed",
                        colour = colour_reference) +
    ggplot2::annotate("text", x = 0, y = mean_growth, label = "Mean growth",
                      hjust = 0, vjust = -0.6, size = 3.5,
                      colour = colour_reference) +
    ggplot2::geom_line(colour = colour_line, linewidth = 0.8) +
    ggplot2::labs(x = "Rank", y = "Growth rate",
                  title = "Growth incidence curve") +
    theme_iic()
}


# Change in the income share of all lower ranks.
plot_delta_lorenz <- function(x) {
  first <- x$references$reference[1]
  data <- x$cumulative[x$cumulative$reference == first, ]

  ggplot2::ggplot(data, ggplot2::aes(x = .data$rank,
                                     y = .data$delta_lorenz)) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", colour = "#222222") +
    ggplot2::geom_line(colour = colour_line, linewidth = 0.8) +
    ggplot2::labs(x = "Rank", y = "Change in the share of lower ranks",
                  title = "Delta Lorenz curve") +
    theme_iic()
}


#' Plot several inequality incidence curves together
#'
#' Draws the incidence curves or the cumulative curves of several fits, for
#' example the Gini, the mean log deviation and the Theil index on the same
#' data, in one panel each. Indices are measured in different units, so each
#' panel has its own vertical scale.
#'
#' @param fits A list of objects of class `iic`. If the list is named, the
#'   names label the panels, and otherwise the index names do.
#' @param type `"curve"` for the contribution per unit of rank, or
#'   `"cumulative"` for the cumulative contribution of all lower ranks.
#' @param reference The reference to draw, which every fit must contain.
#' @param tail Share of the top ranks left out when setting the vertical
#'   scale of each panel in the `"curve"` view. Values beyond the scale are
#'   drawn at its edge. Use `tail = 0` to show the whole curves.
#'
#' @return A ggplot object.
#'
#' @examples
#' set.seed(1)
#' y0 <- rlnorm(2000, 0, 0.85)
#' y1 <- rlnorm(2000, 0.1, 0.78)
#' fits <- list(
#'   "Gini" = iic_gini(y0, y1, bins = 100),
#'   "Mean log deviation" = iic_ge(y0, y1, alpha = 0, bins = 100),
#'   "Theil" = iic_ge(y0, y1, alpha = 1, bins = 100)
#' )
#' plot_comparison(fits)
#'
#' @export
plot_comparison <- function(fits, type = c("curve", "cumulative"),
                            reference = "median", tail = 0.01) {
  type <- match.arg(type)
  if (!is.list(fits) || length(fits) == 0) {
    stop("fits must be a list of fits from iic_gini() or iic_ge().",
         call. = FALSE)
  }

  labels <- names(fits)
  rows <- list()
  for (i in seq_along(fits)) {
    fit <- fits[[i]]
    if (!inherits(fit, "iic")) {
      stop("Element ", i, " of fits is not a fit from iic_gini() or iic_ge().",
           call. = FALSE)
    }
    if (!reference %in% fit$references$reference) {
      stop("Reference ", reference, " is not in element ", i, " of fits.",
           call. = FALSE)
    }
    label <- fit$indices$index
    if (!is.null(labels) && labels[i] != "") {
      label <- labels[i]
    }

    if (type == "curve") {
      data <- fit$curve[fit$curve$reference == reference, ]
      limits <- curve_limits(data$rank, data$contribution, tail)
      value <- pmin(pmax(data$contribution, limits[1]), limits[2])
      rows[[i]] <- data.frame(index = label, rank = data$rank, value = value)
    } else {
      data <- fit$cumulative[fit$cumulative$reference == reference, ]
      rows[[i]] <- data.frame(index = label, rank = data$rank,
                              value = data$cumulative)
    }
  }

  data <- do.call(rbind, rows)
  data$index <- factor(data$index, levels = unique(data$index))
  y_label <- if (type == "curve") {
    "Contribution per unit of rank"
  } else {
    "Cumulative contribution"
  }

  ggplot2::ggplot(data, ggplot2::aes(x = .data$rank, y = .data$value)) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", colour = "#222222") +
    ggplot2::geom_line(colour = colour_line, linewidth = 0.8) +
    ggplot2::facet_wrap(ggplot2::vars(.data$index), scales = "free_y") +
    ggplot2::labs(x = "Rank", y = y_label,
                  title = paste("Reference:", reference)) +
    theme_iic()
}


# Label of the estimator behind a fit.
estimator_label <- function(fit) {
  if (identical(fit$settings$method, "TM")) {
    return(paste0("Semiparametric (TM, order ", fit$tm$order, ")"))
  }
  "Nonparametric (QR)"
}


# Two or more fits of the same index in one panel, one colour per estimator,
# for any of the six views.
plot_estimators <- function(fits, type, reference, tail) {
  colours <- c(colour_line, colour_raises, colour_lowers, "#5A9E6F")
  labels <- c()
  rows <- list()

  for (i in seq_along(fits)) {
    fit <- fits[[i]]
    label <- estimator_label(fit)
    labels <- c(labels, label)

    if (type %in% c("curve", "weights", "gic")) {
      data <- fit$curve[fit$curve$reference == reference, ]
      value <- switch(type, curve = data$contribution, weights = data$weight,
                      gic = data$gic)
      rows[[i]] <- data.frame(estimator = label, x = data$rank, value = value)
    }
    if (type %in% c("cumulative", "delta_lorenz")) {
      data <- fit$cumulative[fit$cumulative$reference == reference, ]
      value <- if (type == "cumulative") data$cumulative else data$delta_lorenz
      rows[[i]] <- data.frame(estimator = label, x = data$rank, value = value)
    }
    if (type == "groups") {
      data <- fit$groups[fit$groups$reference == reference, ]
      rows[[i]] <- data.frame(estimator = label, x = data$group,
                              value = data$contribution)
    }
  }

  data <- do.call(rbind, rows)
  data$estimator <- factor(data$estimator, levels = labels)
  palette <- colours[seq_along(labels)]
  names(palette) <- labels

  y_label <- switch(type,
                    curve = "Contribution per unit of rank",
                    cumulative = "Cumulative contribution",
                    groups = "Contribution",
                    weights = "Weight on the share change",
                    gic = "Growth rate",
                    delta_lorenz = "Change in the share of lower ranks")
  title <- if (type == "gic") "Growth incidence curve" else
    if (type == "delta_lorenz") "Delta Lorenz curve" else fits[[1]]$indices$index

  if (type == "groups") {
    data$x <- factor(data$x, levels = unique(fits[[1]]$groups$group))
    plot <- ggplot2::ggplot(data, ggplot2::aes(x = .data$x, y = .data$value,
                                               fill = .data$estimator)) +
      ggplot2::geom_hline(yintercept = 0, linetype = "dashed",
                          colour = "#222222") +
      ggplot2::geom_col(position = ggplot2::position_dodge(width = 0.8),
                        width = 0.75) +
      ggplot2::scale_fill_manual(values = palette, name = NULL) +
      ggplot2::labs(x = NULL, y = y_label, title = title) +
      theme_iic()
    return(plot)
  }

  plot <- ggplot2::ggplot(data, ggplot2::aes(x = .data$x, y = .data$value,
                                             colour = .data$estimator)) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", colour = "#222222")

  if (type %in% c("curve", "weights")) {
    rank <- fits[[1]]$references$rank[fits[[1]]$references$reference == reference]
    plot <- plot + ggplot2::geom_vline(xintercept = rank, linetype = "dashed",
                                       colour = colour_reference)
  }

  # Semiparametric fits as solid lines, then the nonparametric fit as a black
  # dotted line on top, so both stay visible where they coincide.
  nonparametric <- data$estimator == "Nonparametric (QR)"
  linetypes <- rep("solid", length(labels))
  names(linetypes) <- labels
  linetypes[names(linetypes) == "Nonparametric (QR)"] <- "dotted"

  plot <- plot +
    ggplot2::geom_line(data = data[!nonparametric, ],
                       ggplot2::aes(linetype = .data$estimator), linewidth = 0.9) +
    ggplot2::geom_line(data = data[nonparametric, ],
                       ggplot2::aes(linetype = .data$estimator), linewidth = 0.8) +
    ggplot2::scale_colour_manual(values = palette, name = NULL) +
    ggplot2::scale_linetype_manual(values = linetypes, name = NULL) +
    ggplot2::labs(x = "Rank", y = y_label, title = title) +
    theme_iic() +
    ggplot2::theme(legend.key.width = grid::unit(2, "lines"))

  if (type == "curve") {
    plot <- plot + ggplot2::coord_cartesian(
      ylim = curve_limits(data$x, data$value, tail))
  }
  plot
}
