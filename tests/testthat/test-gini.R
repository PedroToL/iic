test_that("the generalised Gini matches the usual weighted estimator", {
  s <- simulated_samples()
  for (nu in c(1.5, 2, 3, 5)) {
    fit <- iic_gini(s$y0, s$y1, s$w0, s$w1, nu = nu, bins = 100)
    expect_equal(fit$indices$base, standard_gini(s$y0, s$w0, nu),
                 tolerance = 1e-12)
    expect_equal(fit$indices$end, standard_gini(s$y1, s$w1, nu),
                 tolerance = 1e-12)
  }
})

test_that("contributions add up exactly under every reference", {
  s <- simulated_samples()
  references <- c("median", "uniform", "proportional", "top", 0.25)
  fit <- iic_gini(s$y0, s$y1, s$w0, s$w1, nu = 3, reference = references,
                  bins = 100)
  expect_true(all(abs(fit$check) < 1e-12))

  for (label in references) {
    groups <- fit$groups[fit$groups$reference == label, ]
    curve <- fit$curve[fit$curve$reference == label, ]
    cumulative <- fit$cumulative[fit$cumulative$reference == label, ]
    expect_equal(sum(groups$contribution), fit$indices$change,
                 tolerance = 1e-12)
    expect_equal(mean(curve$contribution), fit$indices$change,
                 tolerance = 1e-12)
    expect_equal(cumulative$cumulative[cumulative$rank == 1],
                 fit$indices$change, tolerance = 1e-12)
    expect_equal(cumulative$delta_lorenz[cumulative$rank == 1], 0,
                 tolerance = 1e-12)
  }
})

test_that("reference rules give the ranks in closed form", {
  s <- simulated_samples()
  fit <- iic_gini(s$y0, s$y1, s$w0, s$w1, nu = 2,
                  reference = c("median", "uniform", "proportional", "top"),
                  bins = 100)
  ranks <- setNames(fit$references$rank, fit$references$reference)
  expect_equal(unname(ranks["median"]), 0.5)
  expect_equal(unname(ranks["uniform"]), 0.5)
  expect_equal(unname(ranks["proportional"]), (1 + fit$indices$base) / 2)
  expect_equal(unname(ranks["top"]), 1)

  fit3 <- iic_gini(s$y0, s$y1, s$w0, s$w1, nu = 3, reference = "uniform",
                   bins = 100)
  expect_equal(fit3$references$rank, 1 - 3^(-1 / 2))
})

test_that("curves at two references differ by a multiple of the share change", {
  s <- simulated_samples()
  fit <- iic_gini(s$y0, s$y1, s$w0, s$w1, reference = c(0.3, 0.8),
                  bins = 100)
  low <- fit$groups[fit$groups$reference == "0.3", ]
  high <- fit$groups[fit$groups$reference == "0.8", ]
  # For the Gini the multiple is 2 (r' - r)
  expect_equal(low$contribution - high$contribution,
               2 * (0.8 - 0.3) * low$share_change, tolerance = 1e-12)
})

test_that("a group whose share did not change has the same contribution", {
  y0 <- c(1, 2, 3, 4, 10)
  y1 <- c(1, 2, 3, 4, 10) * 2
  fit <- iic_gini(y0, y1, reference = c("median", "top"), bins = 10)
  expect_equal(fit$indices$change, 0, tolerance = 1e-12)
  expect_true(all(abs(fit$groups$contribution) < 1e-12))
})
