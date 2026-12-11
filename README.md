# iic: Inequality Incidence Curves

An inequality incidence curve assigns the change in a relative inequality
index between two distributions to the ranks of the income distribution, with
contributions that add up exactly to the change in the index. `iic` estimates
these curves for the generalized Gini family, including the Gini coefficient,
and the generalized entropy family, including the mean log deviation and the
Theil index.

## Installation

```r
# install.packages("remotes")
remotes::install_github("pedrotol/iic")
```

## Usage

```r
library(iic)

fit <- iic_gini(y0, y1, w0, w1,
                reference = c("median", "uniform", "proportional", "top"))
fit                                   # indices, reference ranks, group contributions

plot(fit, type = "curve", reference = "median")
plot(fit, type = "cumulative")
plot(fit, type = "groups", reference = c("median", "proportional"))
plot(fit, type = "weights")
plot(fit, type = "gic")
plot(fit, type = "delta_lorenz")

fits <- list("Gini" = iic_gini(y0, y1, w0, w1),
             "Mean log deviation" = iic_ge(y0, y1, w0, w1, alpha = 0),
             "Theil" = iic_ge(y0, y1, w0, w1, alpha = 1))
plot_comparison(fits)
```

`y0` and `y1` are incomes in the base and end year, and `w0` and `w1` their
sampling weights. Every plot is a ggplot object and can be restyled with
further ggplot2 layers and themes.

## Estimation

Each year's quantile function is the weighted sample quantile, the solution of
a weighted quantile regression on a constant (Ferreira, Firpo and Galvao,
2019). It is a step function of rank, so the contribution of any group of ranks
is an exact finite sum, and the contributions add up exactly to the change in
the usual weighted sample index. The curve is reported as the average
contribution per unit of rank within equal intervals of rank, 1000 by default.

## Reference

Torres-López, P. (2026). Inequality Incidence Curves. Working paper, London
School of Economics.
