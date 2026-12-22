### Tests of ghf.plot().

test_that("ghf.plot returns the density invisibly, and can add to a plot", {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  x <- seq(-3, 3, length = 50)
  expect_invisible(f <- ghf.plot(x, kappa = 2, gamma = 0.5))
  expect_equal(f, dghf(x, kappa = 2, gamma = 0.5))
  expect_silent(ghf.plot(x, kappa = 0.5, gamma = 2, add = TRUE, lty = 2))
})
