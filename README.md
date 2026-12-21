
<!-- README.md is generated from README.Rmd. Please edit that file. -->

# ghf: the general hyperbola family of distributions

The **ghf** package provides the density, distribution function,
quantile function, random generation and maximum likelihood fitting for
the general hyperbola family (GHF) of distributions.

The GHF is a location–dispersion family on the real line, with density
$$
  f(x;\mu,\tau,\kappa,\gamma) = a(\tau;\kappa,\gamma) \exp\lbrace -\tau d(x-\mu) \rbrace,
  \qquad
  d(t) = \frac{1}{\kappa+\gamma}\left\lbrace \frac{e^{\kappa t}-1}{\kappa}+\frac{e^{-\gamma t}-1}{\gamma}\right\rbrace,
$$

where $\mu$ is the mode, $\tau > 0$ the precision, and
$\kappa, \gamma \ge 0$ the shape parameters. The family:

- is log-concave and unimodal, with tails lighter than the normal’s on
  both sides;
- is left-skewed when $\kappa > \gamma$, right-skewed when
  $\kappa < \gamma$, and symmetric when $\kappa = \gamma$;
- contains the normal distribution (as $\kappa, \gamma \to 0$),
  log-gamma distributions (as one shape tends to 0) and the logarithm of
  the hyperbola distribution ($\kappa = \gamma = 1$);
- is closed under location–scale change;
- is closed under conjugate updating, and gives a conjugate prior for
  the log-mean of Tweedie (Poisson–gamma) models.

## Installation

``` r
# From a source tarball:
install.packages("ghf_0.6.1.tar.gz", repos = NULL, type = "source")
```

## Distribution functions

The `d`, `p`, `q` and `r` functions follow the usual R conventions
(`log`, `lower.tail` and `log.p` arguments).

``` r
library(ghf)

x <- c(-1, 0, 1)
dghf(x, mu = 0, tau = 2, kappa = 3, gamma = 1)
#> [1] 0.29892967 0.60243539 0.03433337
p <- pghf(x, mu = 0, tau = 2, kappa = 3, gamma = 1)
p
#> [1] 0.1445868 0.6259586 0.9972263
qghf(p, mu = 0, tau = 2, kappa = 3, gamma = 1)
#> [1] -1.000000e+00  4.250118e-12  1.000000e+00

set.seed(1)
y <- rghf(5, mu = 10, tau = 0.5, kappa = 1.5, gamma = 0.4)
y
#> [1]  7.272809  9.103593 11.009978  7.517073  5.256528
```

The normalising constant does not depend on $\mu$, so the density is
accurate for data far from the origin:

``` r
dghf(100.88, mu = 99.8, tau = 2.37, kappa = 1, gamma = 1)
#> [1] 0.1402038
```

Random variates are exact: `rghf()` uses Devroye’s (1984) rejection
algorithm for log-concave densities.

## Plotting densities

``` r
x <- seq(-4, 4, length = 300)
ghf.plot(x, kappa = 1, gamma = 1, lwd = 2)
ghf.plot(x, kappa = 3, gamma = 0.5, add = TRUE, lty = 2, lwd = 2)
ghf.plot(x, kappa = 0.5, gamma = 3, add = TRUE, lty = 3, lwd = 2)
legend("topleft", lty = 1:3, lwd = 2, bty = "n",
       legend = c("kappa = gamma = 1", "kappa = 3, gamma = 0.5", "kappa = 0.5, gamma = 3"))
```

<img src="man/figures/README-densities-1.png" alt="" width="100%" />

## Maximum likelihood fitting

`ghf.fit()` fits the GHF to a sample. It standardises the data, profiles
out the mode (in closed form) and the precision (a concave
one-dimensional problem), and maximises the profile likelihood over the
two shape parameters. It returns estimates, standard errors and the
log-likelihood, and warns when a shape estimate reaches the edge of its
search range (the normal or log-gamma boundary).

``` r
set.seed(2026)
y <- rghf(1000, mu = 10, tau = 0.5, kappa = 1.5, gamma = 0.4)
fit <- ghf.fit(y)
fit
#> 
#> General hyperbola family: maximum likelihood fit
#> Call: ghf.fit(x = y)
#> 
#>       Estimate Std. Error
#> mu     10.0300    0.09122
#> tau     0.5028    0.05762
#> kappa   1.5780    0.23330
#> gamma   0.3977    0.07138
#> 
#> Log-likelihood: -1696.653   on 4 parameters;  n = 1000 
#> AIC: 3401.306
AIC(fit)
#> [1] 3401.306
```

A symmetric fit constrains $\kappa = \gamma$:

``` r
ghf.fit(rghf(300, mu = -5, tau = 3, kappa = 2, gamma = 2), symmetric = TRUE)
#> 
#> General hyperbola family: maximum likelihood fit
#> Call: ghf.fit(x = rghf(300, mu = -5, tau = 3, kappa = 2, gamma = 2), 
#>     symmetric = TRUE)
#> 
#>                 Estimate Std. Error
#> mu                -5.007    0.02444
#> tau                3.913    0.98160
#> kappa              2.053    0.76820
#> gamma (= kappa)    2.053         NA
#> 
#> Log-likelihood: -170.0924   on 3 parameters;  n = 300 
#> AIC: 346.1849
```

## Regression on the mode

`ghf.linfit()` fits a linear model for the mode,
$\mu_i = x_i^\top\beta$, with GHF errors. The fitted model is for the
conditional **mode**, which differs from the conditional mean (estimated
by least squares) when the errors are skewed.

``` r
set.seed(7)
n <- 300
z <- runif(n, 0, 10)
w <- 2 + 0.7 * z + rghf(n, 0, tau = 1, kappa = 3, gamma = 0.5)
ghf.linfit(w ~ z)
#> 
#> General hyperbola family: maximum likelihood fit
#> Call: ghf.linfit(formula = w ~ z)
#> 
#>             Estimate Std. Error
#> (Intercept)   1.8620    0.17710
#> z             0.7030    0.01664
#> tau           0.7302    0.18300
#> kappa         2.8310    0.77490
#> gamma         0.6927    0.16960
#> 
#> Log-likelihood: -427.0185   on 5 parameters;  n = 300 
#> AIC: 864.037
coef(lm(w ~ z))
#> (Intercept)           z 
#>   1.1443820   0.7156344
```

Fitted objects have `print`, `coef`, `vcov` and `logLik` methods.

## Reference

Dunn, P. K. and Ohnishi, T. *The general hyperbola family of
distributions*. In preparation.
