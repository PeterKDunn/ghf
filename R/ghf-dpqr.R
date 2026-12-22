### Density, distribution function, quantile function and random generation
### for the general hyperbola family GHF(mu, tau; kappa, gamma).



#' The general hyperbola family of distributions
#'
#' Density, distribution function, quantile function and random generation
#' for the general hyperbola family (GHF) with mode \code{mu},
#' precision \code{tau} and shape parameters \code{kappa} and \code{gamma}.
#'
#' The density is
#' \deqn{f(x) = a(\tau;\kappa,\gamma)\exp\{-\tau d(x-\mu)\},}{
#' f(x) = a(tau; kappa, gamma) exp(-tau d(x - mu)),}
#' with unit deviance
#' \deqn{d(t) = \frac{1}{\kappa+\gamma}\left\{\frac{e^{\kappa t}-1}{\kappa}+\frac{e^{-\gamma t}-1}{\gamma}\right\}.}{
#' d(t) = ((exp(kappa t) - 1)/kappa + (exp(-gamma t) - 1)/gamma) / (kappa + gamma).}
#' The density is log-concave and unimodal with mode \eqn{\mu}{mu}. It is
#' left-skewed when \eqn{\kappa > \gamma}{kappa > gamma}, right-skewed when
#' \eqn{\kappa < \gamma}{kappa < gamma} and symmetric when they are equal.
#' Special cases: \eqn{\kappa = \gamma = 0}{kappa = gamma = 0} gives the normal
#' distribution with variance \eqn{1/\tau}{1/tau}; one shape equal to zero gives a
#' log-gamma distribution; \eqn{\kappa = \gamma = 1}{kappa = gamma = 1} gives the
#' logarithm of a hyperbola distribution.
#'
#' The normalising constant does not depend on \eqn{\mu}{mu}. It is computed in
#' closed form where one exists (normal, log-gamma and symmetric cases, the last
#' using \code{\link{besselK}}), and otherwise by numerical integration on the
#' centred scale \eqn{u = x - \mu}{u = x - mu}, over the interval where
#' \eqn{\tau d(u) \le 60}{tau d(u) <= 60}. The deviance is evaluated with a power
#' series where the closed form would lose accuracy.
#'
#' \code{pghf} integrates the density over the tail beyond \code{q} on the far side of the mode, using an
#' asymptotic tail bound beyond the integration range; \code{qghf} inverts
#' \code{pghf} with \code{\link{uniroot}}, working on the log scale of the
#' smaller tail. \code{rghf} uses Devroye's (1984) rejection algorithm for
#' log-concave densities on each side of the mode, so it is exact and needs at
#' most two uniform pairs per variate on average.
#'
#' @param x,q vector of quantiles.
#' @param p vector of probabilities.
#' @param n number of observations.
#' @param mu the mode \eqn{\mu}{mu}; may be a vector.
#' @param tau the precision \eqn{\tau > 0}{tau > 0}; a scalar.
#' @param kappa,gamma the shape parameters \eqn{\kappa \ge 0}{kappa >= 0} and
#'   \eqn{\gamma \ge 0}{gamma >= 0}; scalars.
#' @param log,log.p logical; if \code{TRUE}, densities or probabilities are
#'   given on the log scale.
#' @param normalize logical; if \code{FALSE}, \code{dghf} returns the
#'   unnormalised kernel \eqn{\exp\{-\tau d(x-\mu)\}}{exp(-tau d(x - mu))}.
#'   The default is \code{TRUE}.
#' @param lower.tail logical; if \code{TRUE} (the default), probabilities are
#'   \eqn{P(X \le x)}{P(X <= x)}, otherwise \eqn{P(X > x)}{P(X > x)}.
#'
#' @return \code{dghf} gives the density, \code{pghf} the distribution function,
#'   \code{qghf} the quantile function and \code{rghf} random deviates.
#'
#' @references
#' Devroye, L. (1984).
#' A simple algorithm for generating random variates with a log-concave density.
#' \emph{Computing}, \bold{33}, 247--257.
#'
#' Dunn, P. K. and Ohnishi, T. The general hyperbola family of distributions.
#' In preparation.
#'
#' Ohnishi, T. and Yanagimoto, T. (2007).
#' Conjugate location--dispersion families.
#' \emph{Journal of the Japan Statistical Society}.
#'
#' @author Peter K. Dunn
#' @seealso \code{\link{ghf.fit}}, \code{\link{ghf.plot}}
#' @keywords distribution
#'
#' @examples
#' x <- seq(-4, 3, length = 200)
#' plot(x, dghf(x, tau = 1, kappa = 2, gamma = 0.5), type = "l")
#'
#' # The normalising constant is unaffected by the location
#' dghf(100.88, mu = 99.8, tau = 2.37, kappa = 1, gamma = 1)
#' dghf(1.08, mu = 0, tau = 2.37, kappa = 1, gamma = 1)
#'
#' p <- pghf(c(-1, 0, 1), tau = 2, kappa = 3, gamma = 1)
#' qghf(p, tau = 2, kappa = 3, gamma = 1)
#'
#' set.seed(1)
#' y <- rghf(1000, mu = 5, tau = 0.5, kappa = 1.5, gamma = 0.4)
#' ks.test(y, function(q) pghf(q, mu = 5, tau = 0.5, kappa = 1.5, gamma = 0.4))
#'
#' @export
dghf <- function(x, mu = 0, tau = 1, kappa = 1, gamma = 1,
                 log = FALSE, normalize = TRUE) {
   .ghf.check(tau, kappa, gamma)
   n  <- max( length(x), length(mu) )
   x  <- rep_len(x, n)
   mu <- rep_len(mu, n)
   
   lf <- -tau * .ghf.dev( x - mu, 
                          kappa = kappa, 
                          gamma = gamma )
   if ( normalize ) lf <- lf - .ghf.logK(tau = tau, 
                                         kappa = kappa, 
                                         gamma = gamma)
   
   lf[ is.nan(lf) ] <- -Inf
   
   if ( log ) lf else exp(lf)
}


### Lower-tail probability P(U <= u) for U = X - mu, with u <= 0, on the log scale.
### Beyond the bounds, the tail is approximated by the (asymptotically exact)
### bound  f(u) / (tau |d'(u)|), which holds because the log-density is concave.
.ghf.lowertail <- function(u, tau, kappa, gamma, logK, b) {
   kern <- function(v) {
     exp( -tau * .ghf.dev(v, kappa = kappa, gamma = gamma) - logK )
   }
   
   if ( u < b[1] ) {
      return( -tau * .ghf.dev(u, kappa = kappa, gamma = gamma) - logK -
              log( tau * abs( .ghf.dev1(u, kappa = kappa, gamma = gamma) ) ) )
   }
   log( stats::integrate(kern, 
                         lower = b[1], 
                         upper = u, 
                         rel.tol = 1e-10, 
                         subdivisions = 500L)$value )
}


#' @rdname dghf
#' @export
pghf <- function(q, mu = 0, tau = 1, kappa = 1, gamma = 1,
                 lower.tail = TRUE, log.p = FALSE) {
   .ghf.check(tau = tau, 
              kappa = kappa, 
              gamma = gamma)
   n <- max( length(q), length(mu) )
   u <- rep_len(q, n) - rep_len(mu, n)
   logK <- .ghf.logK(tau = tau, 
                     kappa = kappa, 
                     gamma = gamma)
   b <- .ghf.bounds(tau = tau, 
                    kappa = kappa, 
                    gamma = gamma)
   ans <- numeric(n)
   for (i in seq_len(n)) {
      ui <- u[i]
      if ( is.na(ui) ) { 
        ans[i] <- NA; next }
      if ( ui == -Inf ) { lp.low <- -Inf; lp.up <- 0 }
      else if ( ui == Inf ) { lp.low <- 0; lp.up <- -Inf }
      else if ( ui <= 0 ) {
         lp.low <- .ghf.lowertail(ui, tau, kappa, gamma, logK, b)
         lp.up <- log1p( -exp(lp.low) )
      } else {
         # Upper tail of U is the lower tail of -U ~ GHF(0, tau; gamma, kappa)
         lp.up <- .ghf.lowertail(-ui, tau, gamma, kappa, logK, -rev(b))
         lp.low <- log1p( -exp(lp.up) )
      }
      ans[i] <- if ( lower.tail ) lp.low else lp.up
   }
   if ( log.p ) ans else exp(ans)
}


#' @rdname dghf
#' @export
qghf <- function(p, mu = 0, tau = 1, kappa = 1, gamma = 1,
                 lower.tail = TRUE, log.p = FALSE) {
   .ghf.check(tau = tau, kappa = kappa, gamma = gamma)
   n <- max( length(p), length(mu) )
   p <- rep_len(p, n)
   mu <- rep_len(mu, n)
   
   if ( log.p ) p <- exp(p)
   if ( !lower.tail ) p <- 1 - p
   
   if ( any( p < 0 | p > 1, na.rm = TRUE ) ) {
      stop("all values of p must be between 0 and 1.")
   }
   b <- .ghf.bounds(tau = tau, kappa = kappa, gamma = gamma)
   
   ans <- numeric(n)
   for (i in seq_len(n)) {
      if ( is.na(p[i]) ) { ans[i] <- NA; next }
      if ( p[i] == 0 ) { ans[i] <- -Inf; next }
      if ( p[i] == 1 ) { ans[i] <- Inf; next }
      # Solve on the log scale of the smaller tail, for accuracy in both tails
      if ( p[i] <= 0.5 ) {
         target <- log(p[i])
         f <- function(u) pghf(u, mu = 0, tau = tau, kappa = kappa, gamma = gamma, log.p = TRUE) - target
      } else {
         target <- log1p( -p[i] )
         f <- function(u) target - pghf(u, mu = 0, tau = tau, kappa = kappa, gamma = gamma,
                                        lower.tail = FALSE, 
                                        log.p = TRUE)
      }
      u <- stats::uniroot(f, 
                          interval = b, 
                          extendInt = "upX",
                          tol = 1e-10 * diff(b))$root
      ans[i] <- mu[i] + u
   }
   ans
}


### Random generation uses Devroye's (1984) rejection algorithm for
### log-concave densities, applied separately to each side of the mode.
### Each side, rescaled so its density at the mode is 1, is sampled by:
###   repeat { U ~ U(0, 2), V ~ U(0, 1)
###            if U <= 1: X = U,               accept if V <= g(X)
###            else:      X = 1 - log(U - 1),  accept if V (U - 1) <= g(X) }
### The expected number of iterations is at most 2.
#' @rdname dghf
#' @export
rghf <- function(n, mu = 0, tau = 1, kappa = 1, gamma = 1) {
   if ( length(n) > 1 ) n <- length(n)
   if ( n < 1 ) return( numeric(0) )
   
   .ghf.check(tau = tau, 
              kappa = kappa, 
              gamma = gamma)
   logK <- .ghf.logK(tau = tau, 
                     kappa = kappa, 
                     gamma = gamma)
   p.left <- pghf(0, 
                  mu = 0, 
                  tau = tau, 
                  kappa = kappa, 
                  gamma = gamma)          # P(U <= 0)
   n.left <- stats::rbinom(1, n, p.left)

   one.side <- function(m, k, g, pside) {
      # Half-density on (0, Inf): f(v) / pside, value at 0 is exp(-logK) / pside
      f0 <- exp(-logK) / pside
      g.fun <- function(x) {
        exp( -tau * .ghf.dev(x / f0, 
                             kappa = k, 
                             gamma = g) )   # rescaled, g(0) = 1
      }
      
      out <- numeric(0)
      while ( length(out) < m ) {
         need <- ceiling( 2.2 * (m - length(out)) ) + 10
         U <- stats::runif(need, 0, 2)
         V <- stats::runif(need)
         X <- ifelse( U <= 1, 
                      U, 
                      1 - log( pmax(U - 1, 1e-300) ) )
         W <- ifelse( U <= 1, 
                      V, 
                      V * (U - 1) )
         out <- c( out, 
                   X[ W <= g.fun(X) ] )
      }
      out[ seq_len(m) ] / f0
   }
   left  <- if ( n.left > 0 ) {
     -one.side(n.left, gamma, kappa, p.left) 
   } else {
      numeric(0)
   }
   right <- if ( n - n.left > 0 ) {
     one.side(n - n.left, kappa, gamma, 1 - p.left) 
   } else {
     numeric(0)
   }
   
   u <- c(left, right)
   u <- u[ sample.int(n) ]
   mu + u
}
