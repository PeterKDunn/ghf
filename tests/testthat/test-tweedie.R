### Tests of tweedie.post(), tweedie.marglik() and tweedie.eb().

# Log-likelihood kernel of theta = log(mu) for Tweedie data (paper, eq. 11),
# with prior weights w: -tau sum w_i { exp(kappa theta)/kappa + y_i exp(-gamma theta)/gamma }
tw.loglik <- function(theta, y, w, xi, phi) {
  k <- 2 - xi; g <- xi - 1
  sapply(theta, function(th) -sum(w * (exp(k * th) / k + y * exp(-g * th) / g)) / phi)
}

y  <- c(0, 0, 2.3, 7.1, 0, 4.4, 12.0, 0.8)
w  <- c(1, 0.5, 1, 2, 1, 0.7, 1, 1.3)
xi <- 1.55; phi <- 2.5; y0 <- 4; n0 <- 1.5

test_that("tweedie.post gives the credibility estimate (paper, eq. 13)", {
  p <- tweedie.post(y, y0 = y0, n0 = n0, xi = xi, phi = phi, weights = w)
  W <- sum(w); S <- sum(w * y)
  expect_equal(exp(p$m.star), (n0 * y0 + S) / (n0 + W))
  expect_equal(p$Z, W / (n0 + W))
  expect_equal(p$kappa + p$gamma, 1)
  expect_s3_class(p, "ghf.tweedie.post")
  expect_output(print(p), "Conjugate GHF posterior")
})

test_that("the posterior density matches prior x likelihood, normalised numerically", {
  p <- tweedie.post(y, y0 = y0, n0 = n0, xi = xi, phi = phi, weights = w)
  k <- 2 - xi; g <- xi - 1
  logpost <- function(th) {
    dghf(th, mu = log(y0), tau = p$prior[["delta0"]], kappa = k, gamma = g, log = TRUE) +
      tw.loglik(th, y, w, xi, phi)
  }
  lo <- p$m.star - 4; hi <- p$m.star + 4
  shift <- logpost(p$m.star)
  Z <- stats::integrate(function(th) exp(logpost(th) - shift), lo, hi, rel.tol = 1e-11)$value
  th <- p$m.star + c(-1, -0.3, 0, 0.5, 1.2)
  expect_equal(exp(logpost(th) - shift) / Z,
               dghf(th, mu = p$m.star, tau = p$delta.star, kappa = k, gamma = g),
               tolerance = 1e-6)
})

test_that("tweedie.marglik matches direct numerical integration (paper, Proposition 4)", {
  k <- 2 - xi; g <- xi - 1
  p <- tweedie.post(y, y0 = y0, n0 = n0, xi = xi, phi = phi, weights = w)
  integrand <- function(th) {
    exp(dghf(th, mu = log(y0), tau = p$prior[["delta0"]], kappa = k, gamma = g, log = TRUE) +
          tw.loglik(th, y, w, xi, phi) - p$logmarg)
  }
  # Scaled so that the integral is 1 if logmarg is right
  val <- stats::integrate(integrand, p$m.star - 6, p$m.star + 6, rel.tol = 1e-11)$value
  expect_equal(val, 1, tolerance = 1e-7)
  expect_equal(tweedie.marglik(y, y0 = y0, n0 = n0, xi = xi, phi = phi, weights = w),
               p$logmarg)
})

test_that("the snowfall example of the paper is reproduced (Table 3, n0 = 1)", {
  # The posterior depends on the data only through W and S.
  # Table 3 of the paper was computed with xi = 1.53 and tau = 1/phi = 0.222.
  ysnow <- rep(245.85 / 55, 55)
  p <- tweedie.post(ysnow, y0 = 5, n0 = 1, xi = 1.53, phi = 1 / 0.222)
  expect_equal(p$prior[["delta0"]], 0.473, tolerance = 1e-3)
  expect_equal(p$summary[["mode"]], 4.479, tolerance = 1e-3)
  expect_equal(p$delta.star, 25.16, tolerance = 1e-3)
  expect_equal(unname(p$summary[c("lower", "upper")]), c(3.04, 6.63), tolerance = 2e-3)
  expect_equal(p$summary[["mean"]], 4.574, tolerance = 1e-3)
})

test_that("posterior summaries are consistent", {
  p <- tweedie.post(y, y0 = y0, n0 = n0, xi = xi, phi = phi, weights = w, level = 0.9)
  s <- p$summary
  expect_true(s[["lower"]] < s[["median"]] && s[["median"]] < s[["upper"]])
  # Mean of mu by direct integration over theta
  k <- 2 - xi; g <- xi - 1
  m <- stats::integrate(function(th) exp(th + dghf(th, p$m.star, p$delta.star, k, g, log = TRUE)),
                        -Inf, Inf, rel.tol = 1e-10)$value
  expect_equal(s[["mean"]], m, tolerance = 1e-7)
  expect_equal(qghf(0.05, p$m.star, p$delta.star, k, g), log(s[["lower"]]))
})

test_that("all-zero data give a proper posterior below the prior value", {
  p <- tweedie.post(c(0, 0, 0), y0 = 5, n0 = 2, xi = 1.5, phi = 2)
  expect_equal(p$summary[["mode"]], 2 * 5 / (2 + 3))
  expect_true(is.finite(p$delta.star) && p$delta.star > 0)
})

test_that("tweedie.eb maximises the summed marginal likelihood", {
  set.seed(2)
  g <- rep(letters[1:6], times = c(2, 5, 10, 20, 40, 80))
  ww <- runif(length(g), 0.5, 1)
  yy <- ifelse(runif(length(g)) < 0.3, rgamma(length(g), 2, 0.2), 0)
  y0s <- c(2, 3, 2.5, 4, 3, 3.5)
  eb <- tweedie.eb(yy, strata = g, y0 = y0s, xi = 1.6, phi = 5, weights = ww)
  total <- function(n0) sum(sapply(seq_along(y0s), function(j) {
    sel <- g == letters[j]
    tweedie.marglik(yy[sel], y0 = y0s[j], n0 = n0, xi = 1.6, phi = 5, weights = ww[sel])
  }))
  expect_equal(eb$logmarg, total(eb$n0), tolerance = 1e-8)
  # optimize() locates the maximum to about 1e-4 on the log scale
  expect_gt(eb$logmarg, total(eb$n0 * 1.2) - 1e-6)
  expect_gt(eb$logmarg, total(eb$n0 / 1.2) - 1e-6)
  # Each stratum's posterior agrees with tweedie.post at the estimated n0
  sel <- g == "c"
  pc <- tweedie.post(yy[sel], y0 = 2.5, n0 = eb$n0, xi = 1.6, phi = 5, weights = ww[sel])
  row <- eb$table[eb$table$stratum == "c", ]
  expect_equal(row$mode, pc$summary[["mode"]])
  expect_equal(row$upper, pc$summary[["upper"]])
  expect_equal(row$Z, pc$Z)
  expect_s3_class(eb, "ghf.tweedie.eb")
  expect_output(print(eb), "estimated prior weight")
})

test_that("tweedie.eb accepts y0 per stratum, named, or per observation", {
  set.seed(3)
  g <- rep(c("x", "y", "z"), times = c(10, 20, 30))
  yy <- ifelse(runif(60) < 0.4, rgamma(60, 2, 0.5), 0)
  y0s <- c(x = 2, y = 3, z = 4)
  e1 <- tweedie.eb(yy, g, y0 = unname(y0s), xi = 1.5, phi = 3)
  e2 <- tweedie.eb(yy, g, y0 = y0s[c("z", "x", "y")], xi = 1.5, phi = 3)
  e3 <- tweedie.eb(yy, g, y0 = unname(y0s[g]), xi = 1.5, phi = 3)
  expect_equal(e1$n0, e2$n0)
  expect_equal(e1$n0, e3$n0)
  expect_error(tweedie.eb(yy, g, y0 = c(1, 2), xi = 1.5, phi = 3), "one value per stratum")
  expect_error(tweedie.eb(yy, g, y0 = runif(60) + 1, xi = 1.5, phi = 3), "constant within")
})

test_that("bad input gives clear errors", {
  expect_error(tweedie.post(y, 5, 1, xi = 2.5, phi = 1), "1 < xi < 2")
  expect_error(tweedie.post(y, 5, 1, xi = 1.5, phi = 0), "phi must be")
  expect_error(tweedie.post(c(-1, 2), 5, 1, xi = 1.5, phi = 1), "non-negative")
  expect_error(tweedie.post(y, 0, 1, xi = 1.5, phi = 1), "y0 must be")
  expect_error(tweedie.post(y, 5, -1, xi = 1.5, phi = 1), "n0 must be")
  expect_error(tweedie.post(y, 5, 1, xi = 1.5, phi = 1, weights = 1:3), "same length")
})
