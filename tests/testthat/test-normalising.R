### Tests of the normalising constant, logK = log integral exp{-tau d(u)} du.

# Brute-force log normalising constant, for comparison
logK.brute <- function(tau, k, g) {
  f <- function(u) exp(-tau * .ghf.dev(u, k, g))
  log(stats::integrate(f, -Inf, 0, rel.tol = 1e-12)$value +
      stats::integrate(f, 0, Inf, rel.tol = 1e-12)$value)
}

test_that("normal case: logK = log sqrt(2 pi / tau)", {
  expect_equal(.ghf.logK(2.5, 0, 0), 0.5 * log(2 * pi / 2.5))
})

test_that("closed forms (symmetric, log-gamma) agree with numerical integration", {
  for (p in list(c(1, 1, 1), c(0.3, 2, 2), c(5, 0.5, 0.5),  # symmetric (Bessel)
                 c(1, 0, 1.5), c(1, 1.5, 0), c(4, 0, 0.3))) {  # log-gamma
    expect_equal(.ghf.logK(p[1], p[2], p[3]), logK.brute(p[1], p[2], p[3]),
                 tolerance = 1e-8, info = paste(p, collapse = ", "))
  }
})

test_that("the general case agrees with numerical integration", {
  for (p in list(c(1, 2, 0.5), c(0.1, 3, 0.5), c(10, 0.5, 3), c(0.5, 0.05, 0.4))) {
    expect_equal(.ghf.logK(p[1], p[2], p[3]), logK.brute(p[1], p[2], p[3]),
                 tolerance = 1e-8, info = paste(p, collapse = ", "))
  }
})

test_that("logK is continuous where the closed forms take over", {
  # Near the symmetric case
  expect_equal(.ghf.logK(1, 1, 1 + 1e-6), .ghf.logK(1, 1, 1), tolerance = 1e-5)
  # Near the log-gamma case
  expect_equal(.ghf.logK(1, 1e-6, 1.5), .ghf.logK(1, 0, 1.5), tolerance = 1e-5)
})

test_that("large-tau expansion of the constant (paper, eq. 9) is accurate", {
  k <- 2; g <- 0.5; tau <- 100
  c3 <- k - g; c4 <- k^2 - k * g + g^2
  approx <- 0.5 * log(2 * pi / tau) + log(1 + (5 * c3^2 / 24 - c4 / 8) / tau)
  # The neglected term is O(tau^-2), about 2e-5 here
  expect_equal(.ghf.logK(tau, k, g), approx, tolerance = 1e-4)
})

test_that("integration bounds bracket the mode and give tau d = 60", {
  b <- .ghf.bounds(2, 3, 0.5)
  expect_true(b[1] < 0 && b[2] > 0)
  expect_equal(2 * .ghf.dev(unname(b), 3, 0.5), c(60, 60), tolerance = 1e-8)
})
