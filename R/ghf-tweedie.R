### Conjugate analysis of the mean of Tweedie (Poisson-gamma) models with a
### log link, 1 < xi < 2, using the GHF as conjugate prior for theta = log(mu).
###
### With kappa = 2 - xi, gamma = xi - 1 (so kappa + gamma = 1), tau = 1/phi,
### total prior weight W = sum(w) and S = sum(w * y):
###   prior     theta ~ GHF(m0, delta0; kappa, gamma),  delta0 = n0 tau y0^kappa
###   posterior theta | y ~ GHF(m*, delta*; kappa, gamma), with
###     A = delta0 exp(-kappa m0) + tau W = tau (n0 + W)
###     B = delta0 exp(gamma m0) + tau S  = tau (n0 y0 + S)
###     exp(m*) = B / A = (n0 y0 + S) / (n0 + W),   delta* = A^gamma B^kappa.
### The marginal likelihood, apart from sum(log c(y_i, w_i tau)), which does
### not involve the prior, is
###     log a(delta0) - log a(delta*) + (delta0 - delta*) / (kappa gamma).


.ghf.tw.check <- function(xi, phi) {
   if ( length(xi) != 1 || !is.finite(xi) || xi <= 1 || xi >= 2 ) {
      stop("xi must be a single number with 1 < xi < 2.")
   }
   if ( length(phi) != 1 || !is.finite(phi) || phi <= 0 ) {
      stop("phi must be a single positive number.")
   }
   invisible(TRUE)
}


.ghf.tw.data <- function(y, weights) {
   if ( any( !is.finite(y) ) || any(y < 0) ) {
      stop("y must contain finite, non-negative values.")
   }
   if ( is.null(weights) ) weights <- rep(1, length(y))
   if ( length(weights) != length(y) ) {
      stop("weights must have the same length as y.")
   }
   if ( any( !is.finite(weights) ) || any(weights <= 0) ) {
      stop("weights must be positive.")
   }
   list( W = sum(weights),
         S = sum(weights * y) )
}


### Posterior quantities for one stratum, given W, S and the prior.
.ghf.tw.update <- function(W, S, y0, n0, xi, phi) {
   kappa <- 2 - xi
   gamma <- xi - 1
   tau <- 1 / phi
   A <- tau * (n0 + W)
   B <- tau * (n0 * y0 + S)
   delta0 <- n0 * tau * y0^kappa
   list( mode = B / A,
         delta = A^gamma * B^kappa,
         delta0 = delta0,
         Z = W / (n0 + W) )
}


### Log marginal likelihood, apart from sum(log c(y_i, w_i tau)).
.ghf.tw.logmarg <- function(delta0, delta.star, kappa, gamma) {
   # logK = log of the integral of exp(-delta d(u)), so log a(delta) = -logK
   -.ghf.logK(delta0, kappa, gamma) +
     .ghf.logK(delta.star, kappa, gamma) +
      (delta0 - delta.star) / (kappa * gamma)
}


### E[exp(U)] for U ~ GHF(0, delta; kappa, gamma), by quadrature.
.ghf.EexpU <- function(delta, kappa, gamma) {
   f <- function(u) exp( u + dghf(u,
                                  tau = delta,
                                  kappa = kappa,
                                  gamma = gamma,
                                  log = TRUE) )
   stats::integrate(f, -Inf, 0, rel.tol = 1e-10)$value +
     stats::integrate(f, 0, Inf, rel.tol = 1e-10)$value
}


### Summaries of the posterior for mu = exp(theta).
.ghf.tw.summary <- function(m.star, delta, kappa, gamma, level) {
   a <- (1 - level) / 2
   q <- qghf(c(a, 0.5, 1 - a),
             mu = m.star,
             tau = delta,
             kappa = kappa,
             gamma = gamma)
   c( mode = exp(m.star),
      median = exp(q[2]),
      mean = exp(m.star) * .ghf.EexpU(delta, kappa, gamma),
      lower = exp(q[1]),
      upper = exp(q[3]) )
}



#' Conjugate analysis of Tweedie means with a GHF prior
#'
#' For a Tweedie model with power index \eqn{1 < \xi < 2}{1 < xi < 2} and known
#' \eqn{\xi}{xi} and dispersion \eqn{\phi}{phi}, the likelihood for
#' \eqn{\theta = \log\mu}{theta = log(mu)} is a GHF kernel with shapes
#' \eqn{\kappa = 2 - \xi}{kappa = 2 - xi} and \eqn{\gamma = \xi - 1}{gamma = xi - 1},
#' so a GHF prior on \eqn{\theta}{theta} is conjugate.
#' \code{tweedie.post} computes the posterior for one sample;
#' \code{tweedie.marglik} computes its marginal log-likelihood;
#' \code{tweedie.eb} estimates a common prior weight across strata by
#' empirical Bayes and gives every stratum's posterior.
#'
#' The prior is specified by a prior value \code{y0} for \eqn{\mu}{mu} (the
#' prior mode of \eqn{\theta}{theta} is \eqn{\log y_0}{log(y0)}) and a prior
#' sample size \code{n0}, in the same units as \code{weights}. The prior is
#' \eqn{\mathrm{GHF}(\log y_0, \delta_0; 2 - \xi, \xi - 1)}{GHF(log(y0), delta0; 2 - xi, xi - 1)}
#' with \eqn{\delta_0 = n_0 y_0^{2-\xi}/\phi}{delta0 = n0 y0^(2 - xi) / phi}.
#' The posterior is GHF with mode \eqn{m^*}{m*} and precision
#' \eqn{\delta^*}{delta*}, where
#' \deqn{e^{m^*} = \frac{n_0 y_0 + S}{n_0 + W} = Z\bar y + (1 - Z) y_0,
#'   \qquad Z = \frac{W}{n_0 + W},}{exp(m*) = (n0 y0 + S)/(n0 + W) = Z ybar + (1 - Z) y0,  Z = W/(n0 + W),}
#' with \eqn{W = \sum w_i}{W = sum(w)} and \eqn{S = \sum w_i y_i}{S = sum(w y)}:
#' the credibility estimate. The posterior is proper even when every
#' \eqn{y_i} is zero.
#'
#' Throughout, the posterior \dQuote{mode} of \eqn{\mu}{mu} means
#' \eqn{e^{m^*}}{exp(m*)}, the posterior mode of \eqn{\theta}{theta}
#' transformed to the scale of \eqn{\mu}{mu}. Quantiles transform directly;
#' the posterior mean is \eqn{e^{m^*} E[e^U]}{exp(m*) E[exp(U)]} with
#' \eqn{U \sim \mathrm{GHF}(0, \delta^*; \kappa, \gamma)}{U ~ GHF(0, delta*; kappa, gamma)},
#' computed by numerical integration.
#'
#' \code{tweedie.marglik} returns the log marginal likelihood of the data
#' apart from \eqn{\sum_i \log c(y_i, w_i/\phi)}{sum(log c(y_i, w_i/phi))},
#' the Tweedie density's normalising term, which does not involve the prior.
#' It is therefore suitable for comparing priors, not models with different
#' \eqn{\xi}{xi} or \eqn{\phi}{phi}.
#'
#' \code{tweedie.eb} treats each level of \code{strata} as a separate mean
#' \eqn{\mu_j}{mu_j}, with prior value \code{y0} (one per stratum, for
#' example the fitted values of a main-effects Tweedie GLM) and a common
#' prior weight \eqn{n_0}{n0}, which it estimates by maximising the sum of the
#' strata's marginal log-likelihoods (a one-dimensional search over
#' \eqn{\log n_0}{log(n0)}).
#'
#' @param y vector of non-negative responses.
#' @param y0 prior value for \eqn{\mu}{mu}: a positive scalar for
#'   \code{tweedie.post} and \code{tweedie.marglik}; for \code{tweedie.eb},
#'   either one value per level of \code{strata} (in the order of
#'   \code{levels(factor(strata))}, or named by level) or one value per
#'   observation, constant within strata.
#' @param n0 prior sample size (positive), in the units of \code{weights}.
#' @param xi Tweedie power index, \eqn{1 < \xi < 2}{1 < xi < 2}.
#' @param phi Tweedie dispersion parameter, \eqn{\phi > 0}{phi > 0}.
#' @param weights optional prior weights (for example, exposures), with
#'   \eqn{\mathrm{Var}(y_i) = \phi\mu^\xi/w_i}{Var(y_i) = phi mu^xi / w_i}.
#'   The default is 1 for every observation.
#' @param strata a factor (or vector coercible to one) defining the strata.
#' @param level the probability content of the equal-tailed posterior
#'   intervals for \eqn{\mu}{mu}.
#' @param interval the search interval for \eqn{\log n_0}{log(n0)} in
#'   \code{tweedie.eb}.
#' @param x an object returned by \code{tweedie.post} or \code{tweedie.eb}.
#' @param ... ignored.
#'
#' @return \code{tweedie.post} returns an object of class
#'   \code{"ghf.tweedie.post"}, a list with components \code{W}, \code{S},
#'   \code{prior} (\code{y0}, \code{n0}, \code{m0}, \code{delta0}),
#'   \code{m.star} and \code{delta.star} (the posterior GHF parameters for
#'   \eqn{\theta}{theta}), \code{kappa}, \code{gamma}, \code{Z} (the
#'   credibility weight), \code{summary} (the posterior mode, median, mean
#'   and interval for \eqn{\mu}{mu}), \code{level}, \code{logmarg} and
#'   \code{xi}, \code{phi}.
#'
#'   \code{tweedie.marglik} returns a number: the log marginal likelihood,
#'   apart from the term described in Details.
#'
#'   \code{tweedie.eb} returns an object of class \code{"ghf.tweedie.eb"}, a
#'   list with components \code{n0} (the estimate), \code{logmarg} (the
#'   maximised sum of marginal log-likelihoods, apart from the term in
#'   Details), \code{table} (a data frame with one row per stratum: the
#'   stratum, \code{W}, \code{S}, the raw estimate \code{S/W}, the prior
#'   value \code{y0}, the credibility weight \code{Z}, the posterior
#'   \code{mode}, \code{median}, \code{mean}, \code{lower} and \code{upper}
#'   for \eqn{\mu}{mu}, and the posterior precision \code{delta.star}),
#'   \code{level}, \code{xi}, \code{phi}, \code{kappa} and \code{gamma}.
#'
#' @references
#' Dunn, P. K. and Ohnishi, T. The general hyperbola family: closed-form
#' conjugate inference for Tweedie models with a log link. Submitted.
#'
#' @author Peter K. Dunn
#' @seealso \code{\link{dghf}}, \code{\link{qghf}}
#' @keywords models
#'
#' @examples
#' # One sample: a weak prior worth one observation, centred on 5
#' set.seed(1)
#' y <- c(0, 0, 2.3, 7.1, 0, 4.4, 12.0, 0.8)
#' post <- tweedie.post(y, y0 = 5, n0 = 1, xi = 1.5, phi = 2)
#' post
#' post$summary
#'
#' # All-zero data still give a proper posterior
#' tweedie.post(c(0, 0, 0), y0 = 5, n0 = 1, xi = 1.5, phi = 2)$summary
#'
#' # Comparing prior weights by marginal likelihood
#' sapply(c(0.1, 1, 10), function(n0)
#'    tweedie.marglik(y, y0 = 5, n0 = n0, xi = 1.5, phi = 2))
#'
#' # Empirical Bayes across strata, with exposures as weights
#' set.seed(2)
#' g <- rep(letters[1:6], times = c(2, 5, 10, 20, 40, 80))
#' w <- runif(length(g), 0.5, 1)
#' y <- ifelse(runif(length(g)) < 0.3, rgamma(length(g), 2, 0.2), 0)
#' eb <- tweedie.eb(y, strata = g, y0 = rep(3, 6), xi = 1.6, phi = 5, weights = w)
#' eb
#' @export
tweedie.post <- function(y, y0, n0, xi, phi, weights = NULL, level = 0.95) {
   .ghf.tw.check(xi, phi)
   if ( length(y0) != 1 || !is.finite(y0) || y0 <= 0 ) stop("y0 must be a single positive number.")
   if ( length(n0) != 1 || !is.finite(n0) || n0 <= 0 ) stop("n0 must be a single positive number.")
   if ( length(level) != 1 || level <= 0 || level >= 1 ) stop("level must be between 0 and 1.")
   d <- .ghf.tw.data(y, weights)
   kappa <- 2 - xi
   gamma <- xi - 1
   u <- .ghf.tw.update(d$W, d$S, y0, n0, xi, phi)
   m.star <- log(u$mode)
   out <- list( W = d$W,
                S = d$S,
                prior = c(y0 = y0, n0 = n0, m0 = log(y0), delta0 = u$delta0),
                m.star = m.star,
                delta.star = u$delta,
                kappa = kappa,
                gamma = gamma,
                Z = u$Z,
                summary = .ghf.tw.summary(m.star, u$delta, kappa, gamma, level),
                level = level,
                logmarg = .ghf.tw.logmarg(u$delta0, u$delta, kappa, gamma),
                xi = xi,
                phi = phi )
   class(out) <- "ghf.tweedie.post"
   out
}


#' @rdname tweedie.post
#' @export
tweedie.marglik <- function(y, y0, n0, xi, phi, weights = NULL) {
   .ghf.tw.check(xi, phi)
   if ( length(y0) != 1 || !is.finite(y0) || y0 <= 0 ) stop("y0 must be a single positive number.")
   if ( length(n0) != 1 || !is.finite(n0) || n0 <= 0 ) stop("n0 must be a single positive number.")
   d <- .ghf.tw.data(y, weights)
   u <- .ghf.tw.update(d$W, d$S, y0, n0, xi, phi)
   .ghf.tw.logmarg(u$delta0, u$delta, 2 - xi, xi - 1)
}


#' @rdname tweedie.post
#' @export
tweedie.eb <- function(y, strata, y0, xi, phi, weights = NULL, level = 0.95,
                       interval = c(-10, 15)) {
   .ghf.tw.check(xi, phi)
   if ( length(strata) != length(y) ) stop("strata must have the same length as y.")
   if ( is.null(weights) ) weights <- rep(1, length(y))
   .ghf.tw.data(y, weights)                     # checks y and weights
   strata <- factor(strata)
   lev <- levels(strata)
   J <- length(lev)

   ### Prior values: one per stratum, or one per observation (constant within strata)
   if ( length(y0) == J ) {
      if ( !is.null(names(y0)) ) {
         if ( !all(lev %in% names(y0)) ) stop("names(y0) must include every level of strata.")
         y0 <- y0[lev]
      }
      y0 <- as.numeric(y0)
   } else if ( length(y0) == length(y) ) {
      y0s <- tapply(y0, strata, function(v) v[1])
      spread <- tapply(y0, strata, function(v) diff(range(v)))
      if ( any(spread > 1e-8 * pmax(1, abs(y0s))) ) stop("y0 must be constant within each stratum.")
      y0 <- as.numeric(y0s[lev])
   } else {
      stop("y0 must have one value per stratum or one per observation.")
   }
   if ( any( !is.finite(y0) ) || any(y0 <= 0) ) stop("y0 must be positive.")

   W <- as.numeric( tapply(weights, strata, sum)[lev] )
   S <- as.numeric( tapply(weights * y, strata, sum)[lev] )
   kappa <- 2 - xi
   gamma <- xi - 1

   total <- function(logn0) {
      n0 <- exp(logn0)
      sum( vapply(seq_len(J), function(j) {
         u <- .ghf.tw.update(W[j], S[j], y0[j], n0, xi, phi)
         .ghf.tw.logmarg(u$delta0, u$delta, kappa, gamma)
      }, numeric(1)) )
   }
   opt <- stats::optimize(total, interval = interval, maximum = TRUE)
   if ( min( abs(opt$maximum - interval) ) < 1e-3 ) {
      warning("the estimate of n0 is at the edge of the search interval; ",
              "the data may favour no pooling (n0 -> 0) or complete pooling (n0 -> Inf).")
   }
   n0 <- exp(opt$maximum)

   rows <- lapply(seq_len(J), function(j) {
      u <- .ghf.tw.update(W[j], S[j], y0[j], n0, xi, phi)
      s <- .ghf.tw.summary(log(u$mode), u$delta, kappa, gamma, level)
      data.frame( stratum = lev[j],
                  W = W[j],
                  S = S[j],
                  raw = S[j] / W[j],
                  y0 = y0[j],
                  Z = u$Z,
                  mode = s[["mode"]],
                  median = s[["median"]],
                  mean = s[["mean"]],
                  lower = s[["lower"]],
                  upper = s[["upper"]],
                  delta.star = u$delta,
                  stringsAsFactors = FALSE )
   })
   out <- list( n0 = n0,
                logmarg = opt$objective,
                table = do.call(rbind, rows),
                level = level,
                xi = xi,
                phi = phi,
                kappa = kappa,
                gamma = gamma )
   class(out) <- "ghf.tweedie.eb"
   out
}


#' @rdname tweedie.post
#' @export
print.ghf.tweedie.post <- function(x, ...) {
   cat("Conjugate GHF posterior for a Tweedie mean\n")
   cat(sprintf("xi = %g, phi = %g; prior: y0 = %g, n0 = %g\n",
               x$xi, x$phi, x$prior[["y0"]], x$prior[["n0"]]))
   cat(sprintf("Data: total weight W = %g, total S = %g; credibility weight Z = %.4f\n",
               x$W, x$S, x$Z))
   cat(sprintf("Posterior for log(mu): GHF(%.5g, %.5g; %.4g, %.4g)\n",
               x$m.star, x$delta.star, x$kappa, x$gamma))
   cat(sprintf("Posterior for mu: mode %.5g, median %.5g, mean %.5g; %g%% interval (%.5g, %.5g)\n",
               x$summary[["mode"]], x$summary[["median"]], x$summary[["mean"]],
               100 * x$level, x$summary[["lower"]], x$summary[["upper"]]))
   invisible(x)
}


#' @rdname tweedie.post
#' @export
print.ghf.tweedie.eb <- function(x, ...) {
   cat("Empirical Bayes conjugate GHF analysis of Tweedie means\n")
   cat(sprintf("xi = %g, phi = %g; %d strata; estimated prior weight n0 = %.5g\n",
               x$xi, x$phi, nrow(x$table), x$n0))
   z <- x$table$Z
   cat(sprintf("Credibility weights Z: min %.3g, median %.3g, max %.3g\n",
               min(z), stats::median(z), max(z)))
   tab <- x$table[, c("stratum", "W", "raw", "y0", "Z", "mode", "lower", "upper")]
   if ( nrow(tab) > 10 ) {
      print(tab[1:10, ], digits = 4, row.names = FALSE)
      cat("... (", nrow(tab) - 10, " more rows in $table)\n", sep = "")
   } else {
      print(tab, digits = 4, row.names = FALSE)
   }
   invisible(x)
}
