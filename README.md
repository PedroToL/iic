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

### 1. Fit the curves with `iic_gini()`

```r
library(iic)

set.seed(123)
n <- 20000
y0 <- rlnorm(n, meanlog = 0,   sdlog = 0.85)   # base year
y1 <- rlnorm(n, meanlog = 0.1, sdlog = 0.78)   # end year, less unequal

fit <- iic_gini(y0, y1, reference = c("median", "proportional", "top"))
fit
#> Inequality incidence curve: Gini
#>
#> Base:    0.4534
#> End:     0.4187
#> Change: -0.03468
#>
#> Reference ranks
#>     reference   rank       k
#>        median 0.5000  0.0000
#>  proportional 0.7267 -0.4534
#>           top 1.0000 -1.0000
#>
#> Contributions of groups of ranks
#>  group share_change   median proportional      top
#>     D1      0.00313 -0.00279     -0.00421 -0.00593
#>     D2      0.00385 -0.00269     -0.00444 -0.00654
#>     D3      0.00419 -0.00209     -0.00399 -0.00629
#>     D4      0.00427 -0.00128     -0.00322 -0.00555
#>     D5      0.00420 -0.00041     -0.00232 -0.00462
#>     D6      0.00439  0.00043     -0.00156 -0.00396
#>     D7      0.00402  0.00120     -0.00062 -0.00282
#>     D8      0.00189  0.00090      0.00004 -0.00099
#>     D9     -0.00206 -0.00152     -0.00058  0.00054
#>    D10     -0.02789 -0.02642     -0.01378  0.00147
#>
#> Largest gap between the sum of contributions and the change: 6.9e-18
```

`reference` takes ranks between 0 and 1 and four rules, which can be mixed. At
`"median"` the reference rank is 1/2. The `"uniform"` rule takes the offsetting
change equally from all ranks, the `"proportional"` rule from each rank in
proportion to its base-year share, and the `"top"` rule from the richest rank.
For the Gini the uniform rule gives the median, and the proportional rule gives
the rank $(1 + G_0)/2$, here 0.7267.

The printout gives, for each decile, the change in its income share and its
contribution under each reference. In this example the top decile lost 2.8
points of income share and accounts for 76% of the fall in the Gini at the
median. Contributions differ across references in proportion to each decile's
share change, so the top decile, whose share changed most, is the one whose
contribution moves most. The last line checks that the contributions add up to
the change in the index.

### 2. Plot the curves

```r
plot(fit, reference = "median")
```

<p align="center">
<img src="man/figures/README-curve.png" width="600"/>
</p>

The curve is the average contribution per unit of rank within each of 1,000
equal intervals of rank (`bins`), shaded blue where ranks lower the index and red
where they raise it. The dashed vertical line marks the reference rank. The
vertical scale leaves out the top 1% of ranks (`tail = 0.01`), where single
observations can make the curve much steeper than anywhere else.

```r
plot(fit, type = "cumulative")
```

<p align="center">
<img src="man/figures/README-cumulative.png" width="600"/>
</p>

The cumulative curves give the contribution of all ranks below each rank. They
end at the change in the index under every reference, and they differ from one
another by a multiple of the delta Lorenz curve.

`plot()` also draws `type = "groups"`, `"weights"`, `"gic"` and `"delta_lorenz"`.
Every plot is a ggplot object, so it can be restyled with further ggplot2 layers
and themes.

### 3. Contributions of groups of ranks

```r
segments <- list("Bottom 40" = c(0, 0.4), "Middle 50" = c(0.4, 0.9), "Top 10" = c(0.9, 1))
by_segment <- iic_gini(y0, y1, reference = c("median", "proportional"), groups = segments)

by_segment$groups
#>      reference     group lower upper share_change  contribution
#> 1       median Bottom 40   0.0   0.4   0.01544687 -0.0088562161
#> 2       median Middle 50   0.4   0.9   0.01244812  0.0005962723
#> 3       median    Top 10   0.9   1.0  -0.02789499 -0.0264241186
#> 4 proportional Bottom 40   0.0   0.4   0.01544687 -0.0158602389
#> 5 proportional Middle 50   0.4   0.9   0.01244812 -0.0050480376
#> 6 proportional    Top 10   0.9   1.0  -0.02789499 -0.0137757858

plot(by_segment, type = "groups")
```

<p align="center">
<img src="man/figures/README-groups.png" width="600"/>
</p>

Groups are a named list of rank intervals, deciles by default, and they may
overlap. Their bounds are added to the breakpoints of the step functions, so
every group contribution is exact. The middle 50% raises the Gini at the median
and lowers it under the proportional rule, because its income share rose and the
contribution of a group whose share changed depends on the reference.

### 4. Other indices

```r
fits <- list(
  "Gini"               = iic_gini(y0, y1),
  "G(3)"               = iic_gini(y0, y1, nu = 3),
  "Mean log deviation" = iic_ge(y0, y1, alpha = 0),
  "Theil"              = iic_ge(y0, y1, alpha = 1)
)

plot_comparison(fits)
```

<p align="center">
<img src="man/figures/README-comparison.png" width="600"/>
</p>

`iic_gini()` takes the inequality aversion parameter `nu`, with `nu = 2` for the
Gini, and `iic_ge()` takes the sensitivity parameter `alpha`, with `alpha = 0`
for the mean log deviation and `alpha = 1` for the Theil index.
`plot_comparison()` draws several fits at the same reference, one panel each,
because the indices are measured in different units. Larger values of `nu`
give more weight to the bottom of the distribution, and larger values of `alpha`
give more weight to the top.

### 5. Smooth curves with transformation models

```r
tm <- iic_gini(y0, y1, method = "TM")

rbind(QR = fit$indices[, c("base", "end", "change")],
      TM = tm$indices[, c("base", "end", "change")])
#>         base       end      change
#> QR 0.4534267 0.4187426 -0.03468406
#> TM 0.4531901 0.4184060 -0.03478410
```

`method = "TM"` fits each year the model $F(y) = \Phi\big(\eta(y)\big)$, with
$\eta$ a monotone Bernstein polynomial in log income, using the
[mlt](https://cran.r-project.org/package=mlt) package, which must be
installed along with basefun and variables. The polynomial's `order`, 200 by
default, acts as a smoothing parameter. The fitted quantile functions are
evaluated at 20,000 equally spaced ranks and passed through the same
computations as the sample quantiles, so every output, plot and argument works
in the same way. The contributions add up to the change in the index of the
fitted distributions, which here differs from the sample change by 0.3%.

`tm_control` sets the grids used to invert the fitted distribution functions
and the optimiser's settings, and `fit$tm` holds the two fitted models and
their convergence codes. mlt may warn that the optimiser did not converge when
it stops at the optimum without confirming it at the default tolerance.
Comparing the log-likelihood across tolerances shows whether this matters.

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

See `?iic_gini`, `?iic_ge`, `?plot.iic` and `?plot_comparison` for full argument
documentation.

## License

MIT © Pedro J. Torres-Lopez
