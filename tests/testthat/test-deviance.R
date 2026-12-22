### Tests of the unit deviance d(t) and its derivatives (internal functions).

# Closed form, computed directly, for comparison
d.closed <- function(t, k, g) ( expm1(k * t) / k + expm1(-g * t) / g ) / (k + g)

test_that("d(0) = 0 and d(t) > 0 for t != 0", {
  t <- c(-5, -1, -1e-4, 1e-4, 1, 5)
  for (sh in list(c(1, 1), c(3, 0.5), c(0.5, 3), c(0, 2), c(2, 0), c(0, 0))) {
    expect_equal(.ghf.dev(0, sh[1], sh[2]), 0)
    expect_true(all(.ghf.dev(t, sh[1], sh[2]) > 0))
  }
})

test_that("d(t) agrees with the closed form away from zero", {
  t <- c(-4, -1.5, -0.6, 0.6, 1.5, 4)
  expect_equal(.ghf.dev(t, 2, 0.5), d.closed(t, 2, 0.5), tolerance = 1e-12)
  expect_equal(.ghf.dev(t, 0.3, 1.7), d.closed(t, 0.3, 1.7), tolerance = 1e-12)
})

test_that("the series and closed form agree where they meet", {
  # The series is used for (kappa + gamma)|t| < 0.1
  k <- 2; g <- 0.5; s <- k + g
  t <- 0.1 / s * c(0.999, 1.001)
  d <- .ghf.dev(t, k, g)
  expect_equal(d[1], d.closed(t[1], k, g), tolerance = 1e-12)
  expect_equal(d[2], d.closed(t[2], k, g), tolerance = 1e-12)
})

test_that("near zero, d(t) = t^2/2 + (kappa - gamma) t^3/6 + ... without cancellation", {
  k <- 2; g <- 0.5
  t <- c(-1e-6, 1e-6, 1e-9)
  approx <- t^2 / 2 + (k - g) * t^3 / 6 + (k^2 - k * g + g^2) * t^4 / 24
  expect_equal(.ghf.dev(t, k, g), approx, tolerance = 1e-12)
})

test_that("reflection: d_{kappa, gamma}(-t) = d_{gamma, kappa}(t)", {
  t <- c(-3, -0.01, 0.2, 2.5)
  expect_equal(.ghf.dev(-t, 3, 0.5), .ghf.dev(t, 0.5, 3), tolerance = 1e-14)
})

test_that("limiting cases: normal and log-gamma", {
  t <- c(-2, -0.5, 0.5, 2)
  expect_equal(.ghf.dev(t, 0, 0), t^2 / 2)
  g <- 1.5
  expect_equal(.ghf.dev(t, 0, g), (g * t + exp(-g * t) - 1) / g^2, tolerance = 1e-12)
  # Small shapes approach the zero-shape case
  expect_equal(.ghf.dev(t, 1e-8, g), .ghf.dev(t, 0, g), tolerance = 1e-7)
  expect_equal(.ghf.dev(t, 1e-8, 1e-8), t^2 / 2, tolerance = 1e-7)
})

test_that("first and second derivatives match numerical derivatives", {
  k <- 2; g <- 0.5; h <- 1e-5
  t <- c(-2, -0.3, 1e-4, 0.4, 1.8)
  num1 <- (.ghf.dev(t + h, k, g) - .ghf.dev(t - h, k, g)) / (2 * h)
  num2 <- (.ghf.dev(t + h, k, g) - 2 * .ghf.dev(t, k, g) + .ghf.dev(t - h, k, g)) / h^2
  expect_equal(.ghf.dev1(t, k, g), num1, tolerance = 1e-7)
  expect_equal(.ghf.dev2(t, k, g), num2, tolerance = 1e-4)
  expect_equal(.ghf.dev2(0, k, g), 1)
})

test_that("the differential equation d'' = 1 + (kappa - gamma) d' + kappa gamma d holds", {
  k <- 1.3; g <- 0.4
  t <- c(-2, -0.5, 0.3, 1.5)
  lhs <- .ghf.dev2(t, k, g)
  rhs <- 1 + (k - g) * .ghf.dev1(t, k, g) + k * g * .ghf.dev(t, k, g)
  expect_equal(lhs, rhs, tolerance = 1e-12)
})
