# iic

Inequality incidence curves, which assign the change in a relative inequality
index between two income distributions to the ranks of the distribution, with
contributions that add up exactly to the change.

## What the method does

Suppose inequality fell between two years. An inequality index records how much
it fell, and the growth incidence curve shows how income changed at each rank,
but neither says what each rank contributed to the fall. An inequality incidence
curve $c(p)$ assigns the change in an index, $\Delta I$, to the ranks $p$ of the
income distribution, so that

$$\int_0^1 c(p)\,dp = \Delta I,$$

and summing it over a group of ranks gives that group's contribution.

The package covers indices that add up a function of rank and of income relative
to the mean across ranks, $I = \int_0^1 \phi\big(p, q(p)\big)\,dp$, which include
the generalised Gini family (with the Gini coefficient) and the generalised
entropy family (with the mean log deviation and the Theil index). If the
contributions add up to the change, depend only on what happened at each rank,
and are zero at ranks whose income grew at the mean rate, the curve must be

$$c(p) = \phi\big(p, q_1(p)\big) - \phi\big(p, q_0(p)\big) + k\,\Delta q(p),$$

where $q_t(p)$ is income at rank $p$ relative to the mean in year $t$ and
$\Delta q(p) = q_1(p) - q_0(p)$ is the change in the income share held at rank
$p$. Because every gain in share at some ranks is matched by losses at others,
the constant $k$ decides where those offsetting changes are recorded. The package
indexes it by a reference rank $r$, at which the weight on the share change is
zero. For the Gini coefficient,

$$c_r(p) = 2(p - r)\,\Delta q(p).$$

Each contribution is the product of a weight set by the index, the rank's
initial income share, and its growth relative to mean growth, so the ranks that
grew fastest need not be the ranks at which an index changed most.

Each year's quantile function can be estimated in two ways. With
`method = "QR"`, the default, it is the weighted sample quantile, the solution
of a weighted quantile regression on a constant (Ferreira, Firpo and Galvao,
2019). It is a step function of rank, so the contribution of any group of
ranks is an exact finite sum, and the contributions add up exactly to the
change in the weighted sample index. With `method = "TM"`, it is the quantile
function of an unconditional transformation model fitted to each year by
weighted maximum likelihood (Hothorn, Möst and Bühlmann, 2018), which is smooth
and gives a continuous curve.

## Installation

```r
# install.packages("devtools")
devtools::install_github("PedroToL/iic")
```

## Toy example

### 1. A pro-poor change

```r
library(iic)

set.seed(2026)
n <- 20000

# Base year: lognormal incomes.
y0 <- rlnorm(n, meanlog = 8, sdlog = 0.95)

# End year: every income grows, and growth falls smoothly with rank, from 45%
# at the bottom to 14% at the top. Growth equals the mean, 24%, at about the
# 75th percentile.
rank <- plnorm(y0, meanlog = 8, sdlog = 0.95)
growth <- 1.10 + 0.35 * (1 - plogis((rank - 0.692) / 0.15))
y1 <- y0 * growth
```

Growth is pro-poor: it falls with rank and crosses mean growth once, at about
the 75th percentile. Ranks below it gain income share and ranks above it lose
share, and every inequality index falls.

### 2. Estimate the two distributions once

```r
qr <- iic_estimate(y0, y1)                  # weighted sample quantiles
tm <- iic_estimate(y0, y1, method = "TM")   # transformation models, order 200
tm
#> Estimate of the two quantile functions: transformation models of order 200
#> Fitted quantiles at 20000 ranks per year
#> Convergence codes: 1 (base) and 0 (end), 0 when the optimiser converged
```

`iic_estimate()` estimates the two quantile functions once, and `iic_gini()` and
`iic_ge()` accept the result in place of the data, so several indices and
references can be computed from the same estimates. The nonparametric
estimator (`"QR"`) uses the weighted sample quantiles, and the semiparametric
estimator (`"TM"`) fits each year a transformation model,
$F(y) = \Phi\big(\eta(y)\big)$, with $\eta$ a monotone Bernstein polynomial in
log income, using the [mlt](https://cran.r-project.org/package=mlt) package,
which must be installed along with basefun and variables. Its `order`, 200 by
default, acts as a smoothing parameter.

### 3. Fit the curves with `iic_gini()`

```r
fit    <- iic_gini(qr, reference = c("median", "proportional", "top"))
fit_tm <- iic_gini(tm, reference = c("median", "proportional", "top"))
fit
#> Inequality incidence curve: Gini
#> Estimator: weighted sample quantiles
#>
#> Base:    0.5044
#> End:     0.4659
#> Change: -0.03847
#>
#> Reference ranks
#>     reference   rank       k
#>        median 0.5000  0.0000
#>  proportional 0.7522 -0.5044
#>           top 1.0000 -1.0000
#>
#> Contributions of groups of ranks
#>  group share_change   median proportional      top
#>     D1      0.00210 -0.00186     -0.00292 -0.00396
#>     D2      0.00380 -0.00263     -0.00455 -0.00643
#>     D3      0.00515 -0.00255     -0.00515 -0.00770
#>     D4      0.00622 -0.00185     -0.00499 -0.00807
#>     D5      0.00677 -0.00067     -0.00409 -0.00744
#>     D6      0.00630  0.00061     -0.00257 -0.00569
#>     D7      0.00419  0.00120     -0.00091 -0.00298
#>     D8     -0.00006 -0.00012     -0.00009 -0.00006
#>     D9     -0.00712 -0.00514     -0.00155  0.00198
#>    D10     -0.02735 -0.02546     -0.01166  0.00189
#>
#> Largest gap between the sum of contributions and the change: 1.8e-16
```

`reference` takes ranks between 0 and 1 and four rules, which can be mixed. At
`"median"` the reference rank is 1/2. The `"uniform"` rule takes the offsetting
change equally from all ranks, the `"proportional"` rule from each rank in
proportion to its base-year share, and the `"top"` rule from the richest rank.
For the Gini the uniform rule gives the median, and the proportional rule gives
the rank $(1 + G_0)/2$, here 0.7522.

The Gini falls by 3.85 points. At the median, the first five deciles, which
gained share below the median, account for 0.96 points of the fall. The sixth
and seventh deciles gained share above the median, so they raise the Gini by
0.18 points, and the eighth decile, where growth crosses the mean, contributes
almost nothing. The ninth and tenth deciles, which lost share, account for
3.06 points, and the top decile alone for two-thirds of the fall. The last line
checks that the contributions add up to the change in the index.

### 4. Plot the curves, with both estimators

```r
plot(fit, reference = "median", compare = fit_tm, tail = 0.02)
```

<p align="center">
<img src="man/figures/README-curve.png" width="600"/>
</p>

The curve is the average contribution per unit of rank within each of 1,000
equal intervals of rank (`bins`). `compare` draws a second fit of the same
index in the same panel, here from the transformation models as a solid line,
with the sample estimate as a black dotted line on top. The curve is zero at
the reference rank, the dashed vertical line, and where growth crosses the
mean, near the 75th percentile. Between the two, ranks gained share above the
median and raise the Gini. The vertical scale leaves out the bottom and top 2%
of ranks (`tail = 0.02`).

```r
plot(fit, type = "cumulative", reference = "median", compare = fit_tm)
```

<p align="center">
<img src="man/figures/README-cumulative.png" width="600"/>
</p>

The cumulative curve gives the contribution of all ranks below each rank and
ends at the change in the index. It falls to about $-0.01$ at the median, rises
slightly up to the 75th percentile, and falls steeply over the top quarter.

```r
plot(fit, type = "gic", compare = fit_tm)
```

<p align="center">
<img src="man/figures/README-gic.png" width="600"/>
</p>

The growth incidence curve shows only how income changed at each rank. It is
highest at the bottom, so read alone it suggests that the fall in inequality
came from the poorest catching up, while the incidence curve records most of
it at the top, where the large initial share magnifies the loss.

`plot()` also draws `type = "groups"`, `"weights"` and `"delta_lorenz"`, and
every view accepts `compare`. Every plot is a ggplot object, so it can be
restyled with further ggplot2 layers and themes.

### 5. Contributions of groups of ranks

```r
segments <- list("Bottom 40" = c(0, 0.4), "Middle 50" = c(0.4, 0.9), "Top 10" = c(0.9, 1))
by_segment    <- iic_gini(qr, reference = c("median", "proportional"), groups = segments)
by_segment_tm <- iic_gini(tm, reference = c("median", "proportional"), groups = segments)

by_segment$groups
#>      reference     group lower upper share_change contribution
#> 1       median Bottom 40   0.0   0.4   0.01726956 -0.008895482
#> 2       median Middle 50   0.4   0.9   0.01007833 -0.004115838
#> 3       median    Top 10   0.9   1.0  -0.02734789 -0.025457903
#> 4 proportional Bottom 40   0.0   0.4   0.01726956 -0.017606396
#> 5 proportional Middle 50   0.4   0.9   0.01007833 -0.009199431
#> 6 proportional    Top 10   0.9   1.0  -0.02734789 -0.011663396

plot(by_segment, type = "groups", reference = "median", compare = by_segment_tm)
```

<p align="center">
<img src="man/figures/README-groups.png" width="600"/>
</p>

Groups are a named list of rank intervals, deciles by default, and they may
overlap. Their bounds are added to the breakpoints of the step functions, so
every group contribution is exact. At the median, the bottom 40% accounts for
23% of the fall, the middle 50% for 11%, and the top 10% for 66%. Under the
proportional rule the shares become 46%, 24%, and 30%, because the
contribution of a group whose share changed depends on the reference, and the
top decile's share changed most.

### 6. Other indices

```r
fits <- list(
  "Gini"                 = iic_gini(qr),
  "Generalised Gini (3)" = iic_gini(qr, nu = 3),
  "Mean log deviation"   = iic_ge(qr, alpha = 0),
  "Theil"                = iic_ge(qr, alpha = 1)
)

sapply(fits, function(f) f$indices$change)
#>                 Gini Generalised Gini (3)   Mean log deviation
#>          -0.03846922          -0.04138963          -0.07160639
#>                Theil
#>          -0.06947583

plot_comparison(fits, type = "cumulative")
```

<p align="center">
<img src="man/figures/README-comparison.png" width="600"/>
</p>

All four indices fall, but they place the fall in different parts of the
distribution. The bottom 40% accounts for 23% of the fall in the Gini, 42% of
the fall in the generalised Gini with $\nu = 3$, 43% of the fall in the mean
log deviation, and 16% of the fall in the Theil index, which places 76% of its
fall in the top 10%. `iic_gini()` takes the inequality aversion parameter
`nu`, and `iic_ge()` the sensitivity parameter `alpha`, with `alpha = 0` for
the mean log deviation and `alpha = 1` for the Theil index.

### 7. The two estimators

```r
rbind(QR = fit$indices[, c("base", "end", "change")],
      TM = fit_tm$indices[, c("base", "end", "change")])
#>         base       end      change
#> QR 0.5044085 0.4659392 -0.03846922
#> TM 0.5040576 0.4656468 -0.03841079
```

The transformation model's fitted quantile functions are evaluated at 20,000
equally spaced ranks and passed through the same computations as the sample
quantiles, so every output, plot and argument works in the same way. Its
contributions add up to the change in the index of the fitted distributions,
which here differs from the sample change by 0.2%. `tm_control` sets the grids
used to invert the fitted distribution functions and the optimiser's settings,
and `tm$tm` holds the two fitted models and their convergence codes. mlt may
warn that the optimiser did not converge when it stops at the optimum without
confirming it at the default tolerance. Comparing the log-likelihood across
tolerances shows whether this matters.

### Survey weights

Pass `w0` and `w1` to weight the two samples. The weights enter the weighted
sample quantiles and means, and observations with missing values or zero weight
are dropped. To rank persons rather than households with household data, weight
each household by its expansion factor times its size.

### What a fit contains

Both functions return a list with the index in each year and its change
(`indices`), the rank and constant $k$ of each reference (`references`), the
curve on the `bins` intervals (`curve`), the cumulative curve and the delta
Lorenz curve at the ranks in `ranks` (`cumulative`), the group contributions
(`groups`), and the check that the contributions add up (`check`).
`return_steps = TRUE` also returns the curve on every interval of the step
functions, and with `method = "TM"` the list also holds the fitted models
(`tm`).

See `?iic_estimate`, `?iic_gini`, `?iic_ge`, `?plot.iic` and `?plot_comparison`
for full argument documentation.

## License

MIT © Pedro J. Torres-Lopez
