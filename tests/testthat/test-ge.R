test_that("generalised entropy indices match the usual weighted estimator", {
  s <- simulated_samples()
  for (alpha in c(-1, 0, 0.5, 1, 2)) {
    fit <- iic_ge(s$y0, s$y1, s$w0, s$w1, alpha = alpha, bins = 100)
    expect_equal(fit$indices$base, standard_ge(s$y0, s$w0, alpha),
                 tolerance = 1e-12)
    expect_equal(fit$indices$change,
                 standard_ge(s$y1, s$w1, alpha) - standard_ge(s$y0, s$w0, alpha),
                 tolerance = 1e-12)
    expect_true(all(abs(fit$check) < 1e-12))
  }
})

test_that("reference rules give the ranks of the means in the table", {
  s <- simulated_samples()
  rules <- c("uniform", "proportional")

  mld <- iic_ge(s$y0, s$y1, s$w0, s$w1, alpha = 0, reference = rules,
                bins = 100)
  harmonic <- 1 / (sum(s$w0 / s$y0) / sum(s$w0))
  arithmetic <- sum(s$w0 * s$y0) / sum(s$w0)
  expect_equal(mld$references$rank[1], weighted_rank(s$y0, s$w0, harmonic),
               tolerance = 1e-12)
  expect_equal(mld$references$rank[2], weighted_rank(s$y0, s$w0, arithmetic),
               tolerance = 1e-12)

  theil <- iic_ge(s$y0, s$y1, s$w0, s$w1, alpha = 1, reference = rules,
                  bins = 100)
  geometric <- exp(sum(s$w0 * log(s$y0)) / sum(s$w0))
  T0 <- standard_ge(s$y0, s$w0, 1)
  expect_equal(theil$references$rank[1], weighted_rank(s$y0, s$w0, geometric),
               tolerance = 1e-12)
  expect_equal(theil$references$rank[2],
               weighted_rank(s$y0, s$w0, arithmetic * exp(T0)),
               tolerance = 1e-12)
})

test_that("with k = 0 the mean log deviation curve is minus log relative growth", {
  s <- simulated_samples()
  fit <- iic_ge(s$y0, s$y1, s$w0, s$w1, alpha = 0, reference = "top",
                return_steps = TRUE, bins = 100)
  steps <- fit$steps
  k <- fit$references$k
  without_k <- steps$contribution - k * steps$delta_q
  expect_equal(without_k, -log(steps$q1 / steps$q0), tolerance = 1e-10)
})

test_that("incomes must suit alpha", {
  expect_error(iic_ge(c(0, 1, 2), c(1, 2, 3), alpha = 0), "strictly positive")
  expect_error(iic_ge(c(-1, 1, 2), c(1, 2, 3), alpha = 2), "nonnegative")
  expect_silent(iic_ge(c(0, 1, 2), c(1, 2, 3), alpha = 1, bins = 10))
})
