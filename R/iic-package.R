#' iic: Inequality Incidence Curves
#'
#' An inequality incidence curve assigns the change in a relative inequality
#' index between two distributions to the ranks of the income distribution,
#' with contributions that add up exactly to the change in the index. The
#' package covers the generalized Gini family, through [iic_gini()], and the
#' generalized entropy family, through [iic_ge()].
#'
#' For an index written as an integral over ranks of a function of rank and
#' normalized income, the incidence curves are
#' \deqn{c(p) = \phi(p, q_1(p)) - \phi(p, q_0(p)) + k \, \Delta q(p),}
#' where \eqn{q_t(p)} is income at rank \eqn{p} relative to the mean in year
#' \eqn{t} and \eqn{\Delta q(p) = q_1(p) - q_0(p)} is the change in the income
#' share held at rank \eqn{p}. The constant \eqn{k} decides where the
#' counterpart of each share change is recorded, and it is indexed by a
#' reference rank \eqn{r}, at which the weight on the share change is zero.
#'
#' @references
#' Torres-López, P. (2026). Inequality Incidence Curves. Working paper,
#' London School of Economics.
#'
#' Ferreira, F. H. G., Firpo, S. and Galvao, A. F. (2019). Actual and
#' counterfactual growth incidence and delta Lorenz curves: Estimation and
#' inference. *Journal of Applied Econometrics*, 34(3), 385-402.
#'
#' @keywords internal
#' @importFrom ggplot2 .data
"_PACKAGE"
