test_that("invalid arguments stop with a message", {
  y <- c(1, 2, 3, 4)
  expect_error(iic_gini(y, y, nu = 1), "greater than 1")
  expect_error(iic_gini(y, y, reference = "mean"), "neither a rule")
  expect_error(iic_gini(y, y, reference = 1.5), "neither a rule")
  expect_error(iic_gini(y, y, reference = c("median", "median")), "only once")
  expect_error(iic_gini(y, y, groups = list(c(0, 0.5))), "named list")
  expect_error(iic_gini(y, y, groups = list(a = c(0.6, 0.5))), "lower < upper")
  expect_error(iic_gini(y, y, w0 = c(1, 1)), "same length")
  expect_error(iic_gini(y, y, bins = 0), "positive integer")
})

test_that("missing values and zero weights are dropped", {
  y0 <- c(1, 2, 3, NA, 5)
  y1 <- c(2, 3, 4, 5, 6)
  w1 <- c(1, 1, 1, 1, 0)
  fit <- iic_gini(y0, y1, w1 = w1, bins = 10)
  expect_equal(fit$indices$base, standard_gini(c(1, 2, 3, 5), rep(1, 4), 2),
               tolerance = 1e-12)
  expect_equal(fit$indices$end, standard_gini(c(2, 3, 4, 5), rep(1, 4), 2),
               tolerance = 1e-12)
})

test_that("weighted quantiles match weighted quantile regression on a constant", {
  skip_if_not_installed("quantreg")
  s <- simulated_samples()
  taus <- c(0.01, 0.1, 0.25, 0.5, 0.75, 0.9, 0.99)
  sample0 <- iic:::prepare_sample(s$y0, s$w0, "y0")
  fit <- quantreg::rq(s$y0 ~ 1, tau = taus, weights = s$w0)
  expect_equal(iic:::quantile_at(sample0, taus), as.numeric(stats::coef(fit)),
               tolerance = 1e-10)
})

