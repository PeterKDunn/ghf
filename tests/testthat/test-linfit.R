### Tests of ghf.linfit() (regression on the mode).

set.seed(7)
n <- 300
xx <- runif(n, 0, 10)
yy <- 2 + 0.7 * xx + rghf(n, 0, tau = 1, kappa = 3, gamma = 0.5)
fit <- ghf.linfit(yy ~ xx)

test_that("ghf.linfit recovers the slope", {
  se <- sqrt(diag(vcov(fit)))
  expect_lt(abs(fit$beta[["xx"]] - 0.7), 4 * se[["xx"]])
  expect_s3_class(fit, c("ghf.linfit", "ghf.fit"))
})

test_that("fitted values and residuals add up to the response", {
  expect_equal(unname(fit$fitted + fit$residuals), yy)
})

test_that("the location fit minimises sum d(y - X beta) (paper, Sect. 5.2)", {
  X <- cbind(1, xx)
  Q <- function(b) sum(.ghf.dev(yy - drop(X %*% b), fit$kappa, fit$gamma))
  b0 <- unname(fit$beta)
  for (j in 1:2) for (h in c(-1e-3, 1e-3)) {
    b <- b0; b[j] <- b[j] + h
    expect_gt(Q(b), Q(b0))
  }
})

test_that("shifting a covariate changes only the intercept, with finite SEs (0.6.1 fix)", {
  x2 <- xx + 1900
  fit2 <- ghf.linfit(yy ~ x2)
  expect_equal(fit2$beta[["x2"]], fit$beta[["xx"]], tolerance = 1e-5)
  expect_equal(fit2$beta[["(Intercept)"]],
               fit$beta[["(Intercept)"]] - 1900 * fit$beta[["xx"]], tolerance = 1e-5)
  expect_true(all(is.finite(diag(vcov(fit2)))))
  expect_equal(fit2$loglik, fit$loglik, tolerance = 1e-6)
})

test_that("an intercept-only model gives the same fit as ghf.fit", {
  f0 <- ghf.linfit(yy ~ 1, hessian = FALSE)
  f1 <- ghf.fit(yy, hessian = FALSE)
  expect_equal(f0$loglik, f1$loglik, tolerance = 1e-6)
  expect_equal(unname(f0$beta), f1$mu, tolerance = 1e-5)
})

test_that("data argument and models without an intercept work", {
  d <- data.frame(y = yy, x = xx)
  f <- ghf.linfit(y ~ x, data = d, hessian = FALSE)
  expect_equal(unname(f$beta), unname(fit$beta), tolerance = 1e-6)
  f.noint <- ghf.linfit(y ~ x - 1, data = d, hessian = FALSE)
  expect_named(f.noint$beta, "x")
})
