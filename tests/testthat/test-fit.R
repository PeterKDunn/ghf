### Tests of ghf.fit() and its methods.

set.seed(2026)
y.big <- rghf(2000, mu = 10, tau = 0.5, kappa = 1.5, gamma = 0.4)
fit.big <- ghf.fit(y.big)

test_that("ghf.fit recovers the parameters from a large sample", {
  expect_false(fit.big$boundary)
  est <- coef(fit.big)
  se <- sqrt(diag(vcov(fit.big)))
  truth <- c(mu = 10, tau = 0.5, kappa = 1.5, gamma = 0.4)
  # Each estimate within four standard errors of the truth
  expect_true(all(abs(est[names(truth)] - truth) < 4 * se[names(truth)]))
})

test_that("ghf.fit reports the maximised log-likelihood", {
  ll <- sum(dghf(y.big, mu = fit.big$mu, tau = fit.big$tau,
                 kappa = fit.big$kappa, gamma = fit.big$gamma, log = TRUE))
  expect_equal(fit.big$loglik, ll, tolerance = 1e-8)
  expect_equal(fit.big$llh, fit.big$loglik)
})

test_that("ghf.fit is a maximum: perturbing the estimates lowers the log-likelihood", {
  ll <- function(p) sum(dghf(y.big, p[1], p[2], p[3], p[4], log = TRUE))
  p0 <- c(fit.big$mu, fit.big$tau, fit.big$kappa, fit.big$gamma)
  for (j in 1:4) {
    for (sgn in c(-1, 1)) {
      p <- p0; p[j] <- p[j] * (1 + sgn * 0.01)
      expect_lt(ll(p), fit.big$loglik + 1e-6)
    }
  }
})

test_that("the closed-form location estimate matches the paper (eq. 5)", {
  k <- 1.5; g <- 0.4; x <- y.big - 10
  expect_equal(.ghf.muhat(x, k, g),
               log(sum(exp(k * x)) / sum(exp(-g * x))) / (k + g), tolerance = 1e-10)
})

test_that("ghf.fit is equivariant under location-scale change (Proposition 2)", {
  set.seed(7)
  x <- rghf(300, mu = 0, tau = 1, kappa = 2, gamma = 0.5)
  f1 <- ghf.fit(x, hessian = FALSE)
  cc <- 50; b <- 1000
  f2 <- suppressWarnings(ghf.fit(cc * x + b, hessian = FALSE))
  expect_equal(f2$mu, cc * f1$mu + b, tolerance = 1e-5)
  expect_equal(f2$tau, f1$tau / cc^2, tolerance = 1e-5)
  expect_equal(f2$kappa, f1$kappa / cc, tolerance = 1e-5)
  expect_equal(f2$gamma, f1$gamma / cc, tolerance = 1e-5)
  expect_equal(f2$loglik, f1$loglik - length(x) * log(cc), tolerance = 1e-6)
})

test_that("ghf.fit works for normal data far from zero (failed in version 0.51)", {
  set.seed(100)
  x <- rnorm(100, mean = 100)
  f <- suppressWarnings(ghf.fit(x))
  expect_true(is.finite(f$loglik))
  # The GHF contains the normal as a limit, so it fits at least as well
  ll.norm <- sum(dnorm(x, mean(x), sqrt(mean((x - mean(x))^2)), log = TRUE))
  expect_gt(f$loglik, ll.norm - 1e-3)
})

test_that("symmetric fits have gamma = kappa", {
  set.seed(3)
  f <- ghf.fit(rghf(300, mu = -5, tau = 3, kappa = 2, gamma = 2), symmetric = TRUE)
  expect_equal(f$gamma, f$kappa)
  expect_true(f$symmetric)
  expect_equal(f$npar, 3)
})

test_that("methods: coef, vcov, logLik, AIC and print", {
  expect_named(coef(fit.big), c("mu", "tau", "kappa", "gamma"))
  expect_equal(dim(vcov(fit.big)), c(4, 4))
  L <- logLik(fit.big)
  expect_s3_class(L, "logLik")
  expect_equal(attr(L, "df"), 4)
  expect_equal(AIC(fit.big), -2 * fit.big$loglik + 8)
  expect_output(print(fit.big), "General hyperbola family")
})

test_that("bad input gives clear errors and warnings", {
  expect_error(ghf.fit(c(1, 2, 3)), "at least four")
  expect_error(ghf.fit(rep(2, 10)), "no spread")
  expect_warning(ghf.fit(y.big[1:200], start = c(1, 1, 1, 1), hessian = FALSE),
                 "starting values are no longer used")
  # Non-finite values are dropped
  f <- ghf.fit(c(y.big[1:200], NA, Inf), hessian = FALSE)
  expect_equal(f$n, 200)
})
