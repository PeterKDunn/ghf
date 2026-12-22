### Tests of dghf(), pghf(), qghf() and rghf().

pars <- list(c(tau = 2,   kappa = 3,   gamma = 1),
             c(tau = 0.5, kappa = 0.5, gamma = 3),
             c(tau = 1,   kappa = 0,   gamma = 1.5),
             c(tau = 1,   kappa = 1.5, gamma = 0),
             c(tau = 4,   kappa = 0.2, gamma = 0.2),
             c(tau = 1,   kappa = 0,   gamma = 0))
lab <- function(p) paste(names(p), p, sep = " = ", collapse = ", ")

test_that("dghf integrates to one", {
  for (p in pars) {
    tot <- stats::integrate(function(x) dghf(x, tau = p[1], kappa = p[2], gamma = p[3]),
                            -Inf, Inf, rel.tol = 1e-10)$value
    expect_equal(tot, 1, tolerance = 1e-7, info = lab(p))
  }
})

test_that("dghf: normal case matches dnorm", {
  x <- c(-2, 0, 1.3)
  expect_equal(dghf(x, mu = 1, tau = 4, kappa = 0, gamma = 0),
               dnorm(x, mean = 1, sd = 1 / 2))
})

test_that("dghf: the normalising constant does not depend on mu", {
  expect_equal(dghf(100.88, mu = 99.8, tau = 2.37, kappa = 2, gamma = 0.5),
               dghf(1.08,   mu = 0,    tau = 2.37, kappa = 2, gamma = 0.5))
})

test_that("dghf: log = TRUE, normalize = FALSE and vectorised mu", {
  x <- c(-1, 0.2, 1)
  expect_equal(dghf(x, tau = 2, kappa = 3, gamma = 1, log = TRUE),
               log(dghf(x, tau = 2, kappa = 3, gamma = 1)))
  # Far in the tail the density underflows, but log = TRUE stays finite
  expect_equal(dghf(3, tau = 2, kappa = 3, gamma = 1), 0)
  expect_true(is.finite(dghf(3, tau = 2, kappa = 3, gamma = 1, log = TRUE)))
  expect_equal(dghf(0, tau = 2, kappa = 3, gamma = 1, normalize = FALSE), 1)
  expect_equal(dghf(1, mu = c(0, 1, 2), tau = 1, kappa = 1, gamma = 1),
               c(dghf(1, tau = 1), dghf(0, tau = 1), dghf(-1, tau = 1)))
})

test_that("dghf: location-scale closure (paper, Proposition 2)", {
  # If X ~ GHF(mu, tau; k, g) then cX + b ~ GHF(c mu + b, tau/c^2; k/c, g/c)
  x <- c(-1.5, 0.3, 2); mu <- 0.4; tau <- 1.7; k <- 2; g <- 0.6; cc <- 3; b <- -5
  expect_equal(dghf(cc * x + b, mu = cc * mu + b, tau = tau / cc^2, kappa = k / cc, gamma = g / cc),
               dghf(x, mu = mu, tau = tau, kappa = k, gamma = g) / cc, tolerance = 1e-10)
})

test_that("pghf agrees with integrating dghf", {
  x <- c(-3, -0.5, 0, 0.7, 2)
  for (p in pars) {
    direct <- sapply(x, function(q) stats::integrate(
      function(z) dghf(z, tau = p[1], kappa = p[2], gamma = p[3]),
      -Inf, q, rel.tol = 1e-10)$value)
    expect_equal(pghf(x, tau = p[1], kappa = p[2], gamma = p[3]), direct,
                 tolerance = 1e-8, info = lab(p))
  }
})

test_that("pghf: lower.tail, log.p and special values", {
  q <- c(-2, 0.5, 3)
  P <- pghf(q, tau = 2, kappa = 3, gamma = 1)
  expect_equal(pghf(q, tau = 2, kappa = 3, gamma = 1, lower.tail = FALSE), 1 - P)
  expect_equal(pghf(q, tau = 2, kappa = 3, gamma = 1, log.p = TRUE), log(P))
  expect_equal(pghf(c(-Inf, Inf), tau = 1, kappa = 1, gamma = 2), c(0, 1))
  expect_true(is.na(pghf(NA, tau = 1, kappa = 1, gamma = 2)))
  # Increasing in q
  expect_true(all(diff(pghf(seq(-3, 2, by = 0.5), tau = 1, kappa = 2, gamma = 0.5)) > 0))
})

test_that("pghf: far tails are accurate on the log scale", {
  # Beyond the integration range, P(U <= u) ~ f(u) / (tau |d'(u)|)
  lp <- pghf(-12, tau = 1, kappa = 0.5, gamma = 0.5, log.p = TRUE)
  expect_true(is.finite(lp) && lp < -100)
})

test_that("qghf inverts pghf, including far tails", {
  p <- c(1e-12, 0.01, 0.3, 0.5, 0.9, 0.99, 1 - 1e-12)
  for (pp in pars) {
    q <- qghf(p, tau = pp[1], kappa = pp[2], gamma = pp[3])
    expect_equal(pghf(q, tau = pp[1], kappa = pp[2], gamma = pp[3]), p,
                 tolerance = 1e-7, info = lab(pp))
  }
})

test_that("qghf: mu, lower.tail, log.p and special values", {
  expect_equal(qghf(0.3, mu = 5, tau = 1, kappa = 2, gamma = 1),
               5 + qghf(0.3, tau = 1, kappa = 2, gamma = 1))
  expect_equal(qghf(0.2, tau = 1, kappa = 2, gamma = 1, lower.tail = FALSE),
               qghf(0.8, tau = 1, kappa = 2, gamma = 1))
  expect_equal(qghf(log(0.4), tau = 1, kappa = 2, gamma = 1, log.p = TRUE),
               qghf(0.4, tau = 1, kappa = 2, gamma = 1))
  expect_equal(qghf(c(0, 1), tau = 1, kappa = 1, gamma = 2), c(-Inf, Inf))
  expect_true(is.na(qghf(NA, tau = 1, kappa = 1, gamma = 2)))
  expect_error(qghf(1.2, tau = 1), "between 0 and 1")
})

test_that("rghf: length, reproducibility and n = 0", {
  set.seed(1); a <- rghf(50, mu = 2, tau = 1, kappa = 2, gamma = 0.5)
  set.seed(1); b <- rghf(50, mu = 2, tau = 1, kappa = 2, gamma = 0.5)
  expect_length(a, 50)
  expect_identical(a, b)
  expect_length(rghf(0), 0)
  expect_length(rghf(1:7), 7)
})

test_that("rghf samples follow pghf (Kolmogorov-Smirnov)", {
  for (p in pars) {
    set.seed(2026)
    y <- rghf(3000, mu = 1, tau = p[1], kappa = p[2], gamma = p[3])
    ks <- suppressWarnings(stats::ks.test(y, function(q)
      pghf(q, mu = 1, tau = p[1], kappa = p[2], gamma = p[3])))
    expect_gt(ks$p.value, 0.001, label = lab(p))
  }
})

test_that("invalid parameters give errors", {
  expect_error(dghf(0, tau = 0), "tau must be positive")
  expect_error(dghf(0, tau = -1), "tau must be positive")
  expect_error(dghf(0, kappa = -1), "kappa must be non-negative")
  expect_error(pghf(0, gamma = -1), "gamma must be non-negative")
  expect_error(rghf(5, tau = c(1, 2)), "scalars")
})
