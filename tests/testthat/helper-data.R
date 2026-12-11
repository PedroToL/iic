# Simulated weighted samples shared by the tests.
simulated_samples <- function() {
  set.seed(1)
  list(
    y0 = rlnorm(3000, 0, 0.85), w0 = runif(3000, 0.5, 2),
    y1 = rlnorm(3500, 0.1, 0.78), w1 = runif(3500, 0.5, 2)
  )
}

# Usual weighted estimators, written independently of the package.
standard_gini <- function(y, w, nu) {
  order_y <- order(y)
  y <- y[order_y]
  w <- w[order_y]
  F <- cumsum(w) / sum(w)
  F_previous <- c(0, F[-length(F)])
  q <- y / (sum(w * y) / sum(w))
  1 - sum(q * ((1 - F_previous)^nu - (1 - F)^nu))
}

standard_ge <- function(y, w, alpha) {
  q <- y / (sum(w * y) / sum(w))
  p <- w / sum(w)
  if (alpha == 0) return(sum(p * -log(q)))
  if (alpha == 1) return(sum(p * q * log(q)))
  sum(p * (q^alpha - 1)) / (alpha * (alpha - 1))
}

# Base-year rank of an income level, as the weight share at or below it.
weighted_rank <- function(y, w, level) {
  sum(w[y <= level]) / sum(w)
}
