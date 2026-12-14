test_that("print shows the index, references and groups", {
  s <- simulated_samples()
  fit <- iic_gini(s$y0, s$y1, reference = c("median", "top"), bins = 50)
  expect_output(print(fit), "Inequality incidence curve: Gini")
  expect_output(print(fit), "Reference ranks")
  expect_output(print(fit), "Contributions of groups of ranks")
})

test_that("every view of one fit builds, with one or several references", {
  s <- simulated_samples()
  fit <- iic_ge(s$y0, s$y1, s$w0, s$w1, alpha = 1,
                reference = c("median", "proportional"), bins = 50)
  types <- c("curve", "cumulative", "groups", "weights", "gic", "delta_lorenz")
  for (type in types) {
    one <- plot(fit, type = type, reference = "median")
    several <- plot(fit, type = type)
    expect_s3_class(one, "ggplot")
    expect_s3_class(several, "ggplot")
    expect_silent(ggplot2::ggplot_build(one))
    expect_silent(ggplot2::ggplot_build(several))
  }
  expect_error(plot(fit, reference = "uniform"), "not in the fit")
})

test_that("the weights are zero at the reference rank", {
  s <- simulated_samples()
  fit <- iic_gini(s$y0, s$y1, reference = 0.25, bins = 100)
  # The interval midpoint closest to 0.25 is 0.245 or 0.255
  near <- abs(fit$curve$rank - 0.25) < 0.006
  expect_true(all(abs(fit$curve$weight[near]) < 0.02))
})

test_that("the comparison plot builds and checks its inputs", {
  s <- simulated_samples()
  fits <- list(
    "Gini" = iic_gini(s$y0, s$y1, bins = 50),
    "Mean log deviation" = iic_ge(s$y0, s$y1, alpha = 0, bins = 50)
  )
  for (type in c("curve", "cumulative")) {
    plot <- plot_comparison(fits, type = type)
    expect_s3_class(plot, "ggplot")
    expect_silent(ggplot2::ggplot_build(plot))
  }
  expect_error(plot_comparison(fits, reference = "top"), "not in element")
  expect_error(plot_comparison(list(1, 2)), "not a fit")
})

test_that("two estimators can share a panel in every view", {
  skip_if_not_installed("mlt")
  s <- simulated_samples()
  qr <- iic_gini(s$y0, s$y1, s$w0, s$w1, bins = 50,
                 reference = c("median", "top"))
  tm <- suppressWarnings(
    iic_gini(s$y0, s$y1, s$w0, s$w1, bins = 50, method = "TM", order = 30,
             reference = c("median", "top"),
             tm_control = list(n_ranks = 4000, n_incomes = 8000)))
  types <- c("curve", "cumulative", "groups", "weights", "gic", "delta_lorenz")
  for (type in types) {
    plot <- plot(qr, type = type, reference = "top", compare = tm)
    expect_s3_class(plot, "ggplot")
    expect_silent(ggplot2::ggplot_build(plot))
  }
  theil <- iic_ge(s$y0, s$y1, alpha = 1, bins = 50)
  expect_error(plot(qr, compare = theil), "same index")
  expect_error(plot(qr, compare = 1), "must be a fit")
})
