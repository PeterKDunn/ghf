### Maximum likelihood fitting for the general hyperbola family.
###
### Strategy (see the accompanying LaTeX notes):
###  1. Standardise the response, z = (y - centre)/scale.  The GHF is closed
###     under location-scale change:  c X ~ GHF(c mu, tau/c^2; kappa/c, gamma/c).
###  2. For fixed shapes (kappa, gamma) the location estimate does not depend on
###     tau: closed form for ghf.fit, a convex Newton problem for ghf.linfit.
###  3. For fixed shapes and location, the log-likelihood is concave in tau;
###     maximise over log(tau) in one dimension.
###  4. Maximise the resulting profile log-likelihood over (log kappa, log gamma),
###     starting from the best point of a coarse grid.
###  5. Back-transform; standard errors from the numerical Hessian of the full
###     log-likelihood in (location, log tau, log kappa, log gamma).


### Profile log-likelihood (per the standardised data) for given shapes.
.ghf.profile <- function(kappa, gamma, z, X = NULL, beta.start = NULL) {
   n <- length(z)
   if ( is.null(X) ) {
      mu <- .ghf.muhat(z, kappa, gamma)
      loc <- list( coef = mu, 
                   fitted = rep(mu, n) )
   } else {
      bh <- .ghf.betahat(z, X, kappa, gamma, start = beta.start)
      loc <- list( coef = bh$beta, 
                   fitted = drop(X %*% bh$beta) )
   }
   D <- mean( .ghf.dev( z - loc$fitted, kappa, gamma ) )
   
   if ( !is.finite(D) || D <= 0 ) return( list( loglik = -Inf ) )
   
   th <- .ghf.tauhat(D, kappa, gamma)
   
   list( loglik = n * th$value, 
         tau = th$tau, 
         coef = loc$coef )
}


### Full log-likelihood of standardised data, parameters on the working scale.
.ghf.loglik.full <- function(par, z, X = NULL, symmetric = FALSE) {
   p <- if ( is.null(X) ) 1 else ncol(X)
   
   loc <- par[ seq_len(p) ]
   tau <- exp( par[p + 1] )
   kappa <- exp( par[p + 2] )
   gamma <- if ( symmetric ) {
     kappa 
    } else {
      exp( par[p + 3] )
    }
   fitted <- if ( is.null(X) ) {
     rep(loc, length(z)) 
    } else {
      drop(X %*% loc)
    }
   
   sum( -tau * .ghf.dev( z - fitted, kappa, gamma ) ) -
      length(z) * .ghf.logK(tau, kappa, gamma)
}


### The engine shared by ghf.fit() and ghf.linfit().
.ghf.engine <- function(y, X = NULL, symmetric = FALSE,
                        shape.limits = c(1e-3, 30), hessian = TRUE, trace = FALSE) {
   n <- length(y)
   if ( n < 4 ) stop("at least four observations are needed.")
   if ( is.null(X) ) {
      centre <- mean(y)
      scale <- stats::sd(y)
   } else {
      centre <- 0
      scale <- stats::sd( stats::lm.fit(X, y)$residuals )
   }
   if ( !is.finite(scale) || scale <= 0 ) stop("the data have no spread.")
   z <- ( y - centre ) / scale
   beta.start <- if ( is.null(X) ) NULL else stats::lm.fit(X, z)$coefficients

   lims <- log(shape.limits)
   prof <- function(lsh) {
      k <- exp( lsh[1] )
      g <- if ( symmetric ) k else exp( lsh[2] )
      out <- tryCatch( .ghf.profile(k, g, z, X, beta.start)$loglik,
                       error = function(e) -Inf )
      if ( trace ) cat("kappa =", signif(k, 5), " gamma =", signif(g, 5),
                       " profile loglik =", signif(out, 8), "\n")
      out
   }

   ### Coarse grid for starting values (standardised scale)
   grid.vals <- log( c(0.05, 0.3, 1, 2.5) )
   if ( symmetric ) {
      gv <- sapply(grid.vals, prof)
      start <- grid.vals[ which.max(gv) ]
      opt <- stats::optimize(function(l) prof(l), lims, maximum = TRUE, tol = 1e-7)
      lsh <- opt$maximum
      conv <- 0L
   } else {
      grid <- as.matrix( expand.grid(grid.vals, grid.vals) )
      gv <- apply(grid, 1, prof)
      start <- unname( grid[ which.max(gv), ] )
      # Nelder-Mead, restarted once from its own answer (a standard guard
      # against a collapsed simplex). Gradient-based methods were unreliable:
      # a long first step can land where the profile is badly behaved.
      negprof <- function(l) {
         if ( any( l < lims[1] - 1e-9 | l > lims[2] + 1e-9 ) ) return(1e100)
         v <- prof(l)
         if ( is.finite(v) ) -v else 1e100
      }
      opt <- stats::optim(start, 
                          negprof, 
                          method = "Nelder-Mead",
                          control = list(reltol = 1e-10, 
                                         maxit = 1000))
      opt <- stats::optim(opt$par, 
                          negprof, 
                          method = "Nelder-Mead",
                          control = list(reltol = 1e-12, 
                                         maxit = 1000))
      lsh <- pmin( pmax( opt$par, lims[1] ), 
                   lims[2] )
      conv <- opt$convergence
   }
   k.z <- exp( lsh[1] )
   g.z <- if ( symmetric ) k.z else exp( lsh[2] )
   pr <- .ghf.profile(k.z, g.z, z, X, beta.start)

   at.lower <- abs( c(lsh[1], if (!symmetric) lsh[2]) - lims[1] ) < 0.05
   at.upper <- abs( c(lsh[1], if (!symmetric) lsh[2]) - lims[2] ) < 0.05

   boundary <- any(at.lower) || any(at.upper)

   ### Back-transform to the original scale
   if ( is.null(X) ) {
      loc <- centre + scale * pr$coef
      names(loc) <- "mu"
   } else {
      loc <- scale * pr$coef
      names(loc) <- colnames(X)
   }
   tau <- pr$tau / scale^2
   kappa <- k.z / scale
   gamma <- g.z / scale
   loglik <- pr$loglik - n * log(scale)

   ### Standard errors from the Hessian of the full log-likelihood
   p <- length(pr$coef)
   npar <- p + if ( symmetric ) 2 else 3
   vc <- matrix(NA_real_, npar, npar)
   if ( hessian && !boundary ) {
      wpar <- c( pr$coef, log(pr$tau), 
                 log(k.z), 
                 if (!symmetric) log(g.z) )
      H <- tryCatch( stats::optimHess(wpar, .ghf.loglik.full, z = z, X = X,
                                      symmetric = symmetric),
                     error = function(e) NULL )
      if ( !is.null(H) ) {
         V <- tryCatch( solve(-H), error = function(e) NULL )
         # A numerical Hessian that is not negative definite (a flat or
         # ridge-shaped likelihood) gives no usable standard errors.
         if ( !is.null(V) && any( diag(V) <= 0 ) ) {
            warning("the observed information is not positive definite; ",
                    "standard errors are not given.")
            V <- NULL
         }
         if ( !is.null(V) ) {
            J <- diag( c( rep(scale, p), 
                          tau, 
                          kappa, 
                          if (!symmetric) gamma ),
                       nrow = npar )
            vc <- J %*% V %*% J
         }
      }
   }
   est <- c( loc, 
             tau = tau, 
             kappa = kappa, 
             if (!symmetric) c(gamma = gamma) )
   dimnames(vc) <- list( names(est), 
                         names(est) )
   if ( symmetric ) est <- c( est, gamma = kappa )

   if ( boundary )
      warning("a shape parameter is at the limit of its search range ",
              "(standardised value ", paste(signif(shape.limits, 3), collapse = " or "),
              "); the MLE may be on the boundary (normal or log-gamma limit), ",
              "and standard errors are not given.")

   list( estimates = est, 
         vcov = vc, 
         loglik = loglik, 
         npar = npar, 
         n = n,
         boundary = boundary, 
         convergence = conv, 
         symmetric = symmetric,
         shapes.standardised = c(kappa = k.z, gamma = g.z),
         fitted = if ( is.null(X) ) rep(loc, n) else drop( X %*% loc ) )
}



#' Maximum likelihood fitting for the general hyperbola family
#'
#' \code{ghf.fit} finds maximum likelihood estimates of
#' \eqn{\mu}{mu}, \eqn{\tau}{tau}, \eqn{\kappa}{kappa} and \eqn{\gamma}{gamma}
#' for a sample. \code{ghf.linfit} fits a linear regression in which the mode is
#' \eqn{\mu_i = x_i^T\beta}{mu_i = x_i' beta} and the errors are GHF.
#'
#' The fit uses four facts about the family (see the accompanying notes):
#' \enumerate{
#' \item The family is closed under change of location and scale:
#'   \eqn{cX}{cX} is GHF with parameters
#'   \eqn{(c\mu, \tau/c^2; \kappa/c, \gamma/c)}{(c mu, tau/c^2; kappa/c, gamma/c)}.
#'   The data are therefore standardised before fitting, and the estimates
#'   transformed back. In \code{ghf.linfit} the covariates are also centred
#'   and scaled internally.
#' \item For fixed shapes, the estimate of \eqn{\mu}{mu} does not depend on
#'   \eqn{\tau}{tau} and has the closed form
#'   \deqn{\hat\mu = \frac{1}{\kappa+\gamma}\log\frac{\sum_i e^{\kappa x_i}}{\sum_i e^{-\gamma x_i}}.}{
#'   mu-hat = log{ sum exp(kappa x) / sum exp(-gamma x) } / (kappa + gamma).}
#'   For regression, \eqn{\hat\beta}{beta-hat} minimises the convex function
#'   \eqn{\sum_i d(y_i - x_i^T\beta)}{sum d(y_i - x_i' beta)} and is found by
#'   Newton's method with step halving.
#' \item For fixed shapes and location, the log-likelihood is concave in
#'   \eqn{\tau}{tau}, so \eqn{\hat\tau}{tau-hat} is found by a one-dimensional
#'   search.
#' \item This leaves a profile likelihood in
#'   \eqn{(\log\kappa, \log\gamma)}{(log kappa, log gamma)}, which is maximised by
#'   the Nelder--Mead method (\code{\link{optim}}), restarted once, from the best
#'   point of a 4-by-4 grid.
#' }
#' Standard errors come from the numerical Hessian of the full log-likelihood
#' in (location, \eqn{\log\tau}{log tau}, \eqn{\log\kappa}{log kappa},
#' \eqn{\log\gamma}{log gamma}), transformed by the delta method.
#'
#' As both shapes tend to zero the GHF tends to the normal distribution, and
#' as one shape tends to zero it tends to a log-gamma distribution. If an
#' estimate reaches \code{shape.limits}, a warning is given and no standard
#' errors are reported: the maximum may then be on the boundary of the
#' parameter space.
#'
#' @param x for \code{ghf.fit}, a numeric vector of data (non-finite values
#'   are dropped); for \code{print}, a fitted object.
#' @param formula,data a model formula and an optional data frame, as for
#'   \code{\link{lm}}.
#' @param symmetric if \code{TRUE}, the fit is constrained to
#'   \eqn{\kappa = \gamma}{kappa = gamma}.
#' @param shape.limits the search range for the shapes \emph{on the
#'   standardised scale} (that is, for \eqn{\kappa s}{kappa s} and
#'   \eqn{\gamma s}{gamma s}, where \eqn{s}{s} is the standard deviation of the
#'   data or of the least-squares residuals).
#' @param hessian if \code{TRUE}, standard errors are computed from a numerical
#'   Hessian.
#' @param trace if \code{TRUE}, each evaluation of the profile likelihood is
#'   printed.
#' @param ... ignored by \code{ghf.fit}; accepted so that old calls supplying
#'   starting values still run (with a warning). Passed on, and unused, by the
#'   methods.
#' @param object,digits for the methods: a fitted object, and the number of
#'   significant digits to print.
#'
#' @return An object of class \code{"ghf.fit"} (and \code{"ghf.linfit"} for
#'   \code{ghf.linfit}), a list including
#'   \item{mu, tau, kappa, gamma}{the estimates (\code{ghf.fit}); for
#'     \code{ghf.linfit}, \code{beta} replaces \code{mu}.}
#'   \item{estimates}{all estimates as a named vector.}
#'   \item{vcov}{their estimated covariance matrix.}
#'   \item{loglik, llh}{the maximised log-likelihood (\code{llh} is kept for
#'     compatibility with version 0.51).}
#'   \item{npar, n}{the number of parameters and of observations.}
#'   \item{boundary}{\code{TRUE} if a shape estimate is at \code{shape.limits}.}
#'   \item{shapes.standardised}{the shape estimates on the standardised scale.}
#'   There are \code{print}, \code{coef}, \code{vcov} and \code{logLik} methods,
#'   so \code{AIC} also works.
#'
#' @note Version 0.6 replaced the version 0.51 fitting code, which optimised all
#'   four parameters jointly on their raw scales from fixed starting values, and
#'   which normalised the density by integrating over \eqn{x}{x} rather than
#'   \eqn{x - \mu}{x - mu}; for data far from zero this gave infinite
#'   log-likelihoods.
#'
#' @author Peter K. Dunn
#' @seealso \code{\link{dghf}}
#' @keywords models distribution
#'
#' @examples
#' set.seed(2026)
#' y <- rghf(500, mu = 10, tau = 0.5, kappa = 1.5, gamma = 0.4)
#' fit <- ghf.fit(y)
#' fit
#' AIC(fit)
#'
#' # Data far from zero (this failed in version 0.51)
#' x <- rnorm(100, mean = 100)
#' ghf.fit(x)
#'
#' # Symmetric fit
#' ghf.fit(rghf(300, mu = -5, tau = 3, kappa = 2, gamma = 2), symmetric = TRUE)
#'
#' # Regression
#' n <- 200; z <- runif(n, 0, 10)
#' w <- 2 + 0.7 * z + rghf(n, 0, tau = 1, kappa = 3, gamma = 0.5)
#' ghf.linfit(w ~ z)
#'
#' @export
ghf.fit <- function(x, symmetric = FALSE, shape.limits = c(1e-3, 30),
                    hessian = TRUE, trace = FALSE, ...) {
   if ( length( list(...) ) > 0 )
      warning("starting values are no longer used and have been ignored; ",
              "ghf.fit() now chooses its own.")
   x <- x[ is.finite(x) ]
   fit <- .ghf.engine(x, NULL, symmetric, shape.limits, hessian, trace)
   est <- fit$estimates
   out <- c( list( mu = unname(est["mu"]), 
                   tau = unname(est["tau"]),
                   kappa = unname(est["kappa"]), 
                   gamma = unname(est["gamma"]),
                   llh = fit$loglik ),
             fit, list( call = match.call(), 
                        data = x ) )
   class(out) <- "ghf.fit"
   out
}


#' @rdname ghf.fit
#' @export
ghf.linfit <- function(formula, data, symmetric = FALSE, shape.limits = c(1e-3, 30),
                       hessian = TRUE, trace = FALSE) {
  mf <- stats::model.frame(formula, data = if ( missing(data) ) parent.frame() else data)
  y <- stats::model.response(mf)
  X <- stats::model.matrix( attr(mf, "terms"), mf )
  p <- ncol(X)
  
  ### Centre and scale the covariates (not the intercept) before fitting.
  ### Unscaled covariates (e.g. Year ~ 1900) make the numerical Hessian badly
  ### conditioned, giving NaN standard errors. The fit is mathematically the
  ### same; estimates and covariances are transformed back below.
  is.int <- apply(X, 2, function(v) all(v == 1))
  has.int <- any(is.int)
  centre <- rep(0, p)
  scl <- rep(1, p)
  for (j in which(!is.int)) {
    s <- stats::sd(X[, j])
    if ( is.finite(s) && s > 0 ) {
      scl[j] <- s
      if ( has.int ) centre[j] <- mean(X[, j])
    }
  }
  Xs <- sweep( sweep(X, 2, centre, "-"), 2, scl, "/" )
  if ( has.int ) Xs[, is.int] <- 1
  
  fit <- .ghf.engine(y, Xs, symmetric, shape.limits, hessian, trace)
  
  ### Back-transform: beta_j = beta*_j / scl_j for covariates, and the
  ### intercept absorbs the centring: beta_0 = beta*_0 - sum(beta*_j centre_j / scl_j)
  Tm <- diag( 1 / scl, nrow = p )
  if ( has.int ) Tm[ which(is.int), ] <- Tm[ which(is.int), ] - centre / scl
  nother <- fit$npar - p
  Tfull <- diag( fit$npar )
  Tfull[ seq_len(p), seq_len(p) ] <- Tm
  est.all <- fit$estimates
  est.all[ seq_len(p) ] <- drop( Tm %*% est.all[ seq_len(p) ] )
  names(est.all)[ seq_len(p) ] <- colnames(X)
  fit$estimates <- est.all
  fit$vcov <- Tfull %*% fit$vcov %*% t(Tfull)
  nm <- names(est.all)[ seq_len(fit$npar) ]
  dimnames(fit$vcov) <- list(nm, nm)
  fit$fitted <- drop( X %*% est.all[ seq_len(p) ] )
  
  est <- fit$estimates
  out <- c( list( beta = est[ seq_len(p) ], 
                  tau = unname(est["tau"]),
                  kappa = unname(est["kappa"]), 
                  gamma = unname(est["gamma"]) ),
            fit, 
            list( call = match.call(), 
                  residuals = y - fit$fitted ) )
  class(out) <- c("ghf.linfit", 
                  "ghf.fit")
  out
}


#' @rdname ghf.fit
#' @export
print.ghf.fit <- function(x, digits = max(3L, getOption("digits") - 3L), ...) {
   cat("\nGeneral hyperbola family: maximum likelihood fit\n")
   cat("Call: "); print(x$call)
   se <- sqrt( diag(x$vcov) )
   est <- x$estimates
   tab <- cbind( Estimate = est, "Std. Error" = se[ match(names(est), names(se)) ] )
   if ( x$symmetric ) rownames(tab)[ nrow(tab) ] <- "gamma (= kappa)"
   cat("\n")
   print( signif(tab, digits) )
   
   cat("\nLog-likelihood:", format(x$loglik, digits = digits + 3),
       "  on", x$npar, "parameters;  n =", x$n, "\n")
   cat("AIC:", format( -2 * x$loglik + 2 * x$npar, digits = digits + 3 ), "\n")
   
   if ( x$boundary ) cat("Note: a shape estimate is at the boundary of the search range.\n")
   invisible(x)
}


#' @rdname ghf.fit
#' @export
logLik.ghf.fit <- function(object, ...) {
   structure( object$loglik, df = object$npar, nobs = object$n, class = "logLik" )
}


#' @rdname ghf.fit
#' @export
coef.ghf.fit <- function(object, ...) object$estimates


#' @rdname ghf.fit
#' @export
vcov.ghf.fit <- function(object, ...) object$vcov
