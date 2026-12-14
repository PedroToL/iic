test_that("the transformation model reproduces the sample estimates", {
  skip_if_not_installed("mlt")
  skip_if_not_installed("basefun")
  skip_if_not_installed("variables")
  s <- simulated_samples()

  qr <- iic_gini(s$y0, s$y1, s$w0, s$w1, bins = 100)
  tm <- suppressWarnings(
    iic_gini(s$y0, s$y1, s$w0, s$w1, bins = 100, method = "TM", order = 50,
             tm_control = list(n_ranks = 5000, n_incomes = 10000)))

  expect_equal(tm$settings$method, "TM")
  expect_equal(tm$tm$order, 50)
  expect_true(all(abs(tm$check) < 1e-12))
  expect_equal(tm$indices$base, qr$indices$base, tolerance = 0.01)
  expect_equal(tm$indices$change, qr$indices$change, tolerance = 0.1)
  expect_output(print(tm), "transformation model of order 50")

  ge <- suppressWarnings(
    iic_ge(s$y0, s$y1, s$w0, s$w1, alpha = 1, bins = 100, method = "TM",
           order = 50, tm_control = list(n_ranks = 5000, n_incomes = 10000)))
  expect_true(all(abs(ge$check) < 1e-12))
})

test_that("method and its settings are checked", {
  y <- c(1, 2, 3, 4)
  expect_error(iic_gini(y, y, method = "OLS"), "must be")
  expect_null(iic_gini(y, y, bins = 10)$tm)
  skip_if_not_installed("mlt")
  expect_error(iic_gini(c(0, 1, 2), y[1:3], method = "TM"), "strictly positive")
  expect_error(iic_gini(y, y, method = "TM", order = 0), "positive integer")
  expect_error(iic_gini(y, y, method = "TM", tm_control = list(grid = 5)),
               "Unknown entries")
})
