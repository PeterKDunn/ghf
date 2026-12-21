### Internal functions for the ghf package (not exported).
###
### Notation: the unit deviance is
###    d(t) = { expm1(kappa t)/kappa + expm1(-gamma t)/gamma } / (kappa + gamma)
### and the density is  a(tau; kappa, gamma) * exp{ -tau d(x - mu) }.
### logK = log(1/a) = log integral exp{-tau d(u)} du.


### Check parameter values; stop with a clear message if any are invalid.
.ghf.check <- function(tau, kappa, gamma) {
   if ( length(tau) != 1 || length(kappa) != 1 || length(gamma) != 1 )
      stop("tau, kappa and gamma must all be scalars.")
   if ( !is.finite(tau) || tau <= 0 ) stop("tau must be positive.")
   if ( !is.finite(kappa) || kappa < 0 ) stop("kappa must be non-negative.")
   if ( !is.finite(gamma) || gamma < 0 ) stop("gamma must be non-negative.")
   invisible(TRUE)
}


### Unit deviance d(t), computed stably.
### When (kappa + gamma)|t| is small, the closed form suffers from cancellation
### (the linear terms cancel), so a power series is used there:
###    d(t) = sum_{j >= 2} h_{j-1} t^j / j!,
###    h_1 = 1,  h_{n+1} = kappa h_n + (-gamma)^n.
.ghf.dev <- function(t, kappa, gamma) {
   s <- kappa + gamma
   if ( s == 0 ) return( t^2 / 2 )            # Normal limit
   d <- numeric( length(t) )
   small <- ( s * abs(t) < 0.1 ) & is.finite(t)
   if ( any(small) ) {
      ts <- t[small]
      h <- 1
      tj <- ts^2 / 2                           # t^j / j!  for j = 2
      out <- h * tj
      for (j in 3:30) {
         h <- kappa * h + (-gamma)^(j - 2)
         tj <- tj * ts / j
         out <- out + h * tj
      }
      d[small] <- out
   }
   big <- !small
   if ( any(big) ) {
      tb <- t[big]
      kp <- if ( kappa == 0 ) tb  else expm1(  kappa * tb ) / kappa
      gp <- if ( gamma == 0 ) -tb else expm1( -gamma * tb ) / gamma
      d[big] <- ( kp + gp ) / s
   }
   d
}


### First derivative d'(t) = { exp(kappa t) - exp(-gamma t) } / (kappa + gamma)
.ghf.dev1 <- function(t, kappa, gamma) {
   s <- kappa + gamma
   if ( s == 0 ) return( t )
   small <- s * abs(t) < 1e-3
   out <- ( exp( kappa * t ) - exp( -gamma * t ) ) / s
   # Near zero, use d'(t) = t + (kappa - gamma) t^2 / 2 + ...
   if ( any(small) ) {
      ts <- t[small]
      out[small] <- ts + (kappa - gamma) * ts^2 / 2 +
                    (kappa^2 - kappa * gamma + gamma^2) * ts^3 / 6
   }
   out
}


### Second derivative d''(t) = { kappa exp(kappa t) + gamma exp(-gamma t) } / (kappa + gamma)
.ghf.dev2 <- function(t, kappa, gamma) {
   s <- kappa + gamma
   if ( s == 0 ) return( rep(1, length(t)) )
   ( kappa * exp( kappa * t ) + gamma * exp( -gamma * t ) ) / s
}


### Points ul < 0 < uu where tau * d(u) = M.  Outside [ul, uu] the kernel is
### below exp(-M); because the log-kernel is concave, the mass outside is
### negligible for M = 60.
.ghf.bounds <- function(tau, kappa, gamma, M = 60) {
   # Solve log{tau d(sign * e^v)} = log(M) for v: increasing in v, and working
   # with v = log|u| gives a root accurate relative to its own size, whatever
   # the scale.  d() can overflow (large shapes) or underflow (tiny u), so the
   # function is capped at +/- 1e300.
   one.side <- function(sgn) {
      f <- function(v) {
         val <- log( tau * .ghf.dev( sgn * exp(v), kappa, gamma ) ) - log(M)
         if ( is.nan(val) ) val <- 1e300
         max( min( val, 1e300 ), -1e300 )
      }
      v0 <- 0.5 * log( 2 * M / tau )
      exp( stats::uniroot(f, v0 + c(-1, 1), extendInt = "upX", tol = 1e-12)$root )
   }
   c( lower = -one.side(-1), upper = one.side(1) )
}


### logK = log of the integral of exp{-tau d(u)} over the real line,
### so that the normalising constant is a = exp(-logK).
### Closed forms are used where they exist.
.ghf.logK <- function(tau, kappa, gamma) {
   if ( kappa == 0 && gamma == 0 ) return( 0.5 * log( 2 * pi / tau ) )
   if ( kappa == gamma ) {
      cc <- tau / kappa^2
      # integral = (2/kappa) exp(c) K_0(c);  besselK(expon.scaled=TRUE) = exp(c) K_0(c)
      return( log( 2 / kappa ) + log( besselK( cc, nu = 0, expon.scaled = TRUE ) ) )
   }
   if ( kappa == 0 || gamma == 0 ) {
      g <- max(kappa, gamma)
      cc <- tau / g^2
      # exp{-g U} (or exp{g U}) is gamma with shape = rate = cc
      return( cc + lgamma(cc) - cc * log(cc) - log(g) )
   }
   b <- .ghf.bounds(tau, kappa, gamma)
   kern <- function(u) exp( -tau * .ghf.dev(u, kappa, gamma) )
   lo <- stats::integrate(kern, b[1], 0, rel.tol = 1e-10, subdivisions = 500L)$value
   hi <- stats::integrate(kern, 0, b[2], rel.tol = 1e-10, subdivisions = 500L)$value
   out <- log( lo + hi )
   if ( !is.finite(out) ) stop("normalising constant could not be computed.")
   out
}


### Log-sum-exp, for the closed-form location estimate.
.lse <- function(v) { m <- max(v); m + log( sum( exp( v - m ) ) ) }


### Closed-form MLE of mu for fixed (kappa, gamma):
###    mu = { log sum exp(kappa x) - log sum exp(-gamma x) } / (kappa + gamma)
.ghf.muhat <- function(x, kappa, gamma) {
   s <- kappa + gamma
   if ( s < 1e-8 ) return( mean(x) )                      # Normal limit
   if ( kappa > 0 && gamma > 0 )
      return( ( .lse( kappa * x ) - .lse( -gamma * x ) ) / s )
   # One shape is zero (log-gamma case): solve the score equation,
   # sum d'(x - m) = 0, which is decreasing in m and changes sign on range(x).
   score <- function(m) sum( .ghf.dev1( x - m, kappa, gamma ) )
   stats::uniroot(score, range(x) + c(-1e-8, 1e-8), tol = 1e-12)$root
}


### For fixed (kappa, gamma) and fixed mean deviance D = mean d(x_i - mu),
### find tau maximising  -logK(tau) - tau * D  (a concave function of tau).
.ghf.tauhat <- function(D, kappa, gamma) {
   obj <- function(lt) { tau <- exp(lt); -.ghf.logK(tau, kappa, gamma) - tau * D }
   centre <- log( 1 / (2 * D) )
   opt <- stats::optimize(obj, c(centre - 12, centre + 12), maximum = TRUE,
                          tol = 1e-9)
   list( tau = exp(opt$maximum), value = opt$objective )
}


### Location fit for regression: minimise Q(beta) = sum d(y - X beta)
### (a convex function of beta) by Newton's method with step halving.
### tau does not affect beta-hat.
.ghf.betahat <- function(y, X, kappa, gamma, start, maxit = 100, tol = 1e-10) {
   Q <- function(b) sum( .ghf.dev( y - drop(X %*% b), kappa, gamma ) )
   beta <- start
   q.old <- Q(beta)
   if ( !is.finite(q.old) ) stop("starting values give an infinite deviance.")
   for (it in 1:maxit) {
      r <- y - drop(X %*% beta)
      g <- crossprod( X, .ghf.dev1(r, kappa, gamma) )          # = -gradient
      H <- crossprod( X * .ghf.dev2(r, kappa, gamma), X )
      step <- drop( solve(H, g) )
      lambda <- 1
      repeat {
         b.new <- beta + lambda * step
         q.new <- Q(b.new)
         if ( is.finite(q.new) && q.new <= q.old + 1e-12 * abs(q.old) ) break
         lambda <- lambda / 2
         if ( lambda < 1e-10 ) { b.new <- beta; q.new <- q.old; break }
      }
      done <- max( abs( b.new - beta ) ) < tol * ( 1 + max( abs(beta) ) )
      beta <- b.new
      q.old <- q.new
      if ( done ) break
   }
   list( beta = beta, Q = q.old, iterations = it )
}
