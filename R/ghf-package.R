#' The general hyperbola family of distributions
#'
#' Density, distribution function, quantiles, random generation and
#' maximum likelihood fitting (including linear regression on the mode) for
#' the general hyperbola family (GHF) of distributions, a location--dispersion
#' family on the real line that is closed under conjugate updating.
#'
#' The GHF has density proportional to
#' \eqn{\exp\{-\tau d(x-\mu)\}}{exp(-tau d(x - mu))}, where
#' \deqn{d(t) = \frac{1}{\kappa+\gamma}\left\{\frac{e^{\kappa t}-1}{\kappa}+\frac{e^{-\gamma t}-1}{\gamma}\right\}.}{
#' d(t) = ((exp(kappa t) - 1)/kappa + (exp(-gamma t) - 1)/gamma) / (kappa + gamma).}
#' It is closed under conjugate updating (Ohnishi and Yanagimoto, 2007), and
#' gives a conjugate prior for the log-mean of Tweedie (Poisson--gamma) models.
#'
#' The main functions are \code{\link{dghf}}, \code{\link{pghf}},
#' \code{\link{qghf}} and \code{\link{rghf}} for the distribution,
#' \code{\link{ghf.fit}} and \code{\link{ghf.linfit}} for maximum likelihood
#' fitting, and \code{\link{ghf.plot}} for plotting.
#'
#' @references
#' Dunn, P. K. and Ohnishi, T. The general hyperbola family of distributions.
#' In preparation.
#'
#' Ohnishi, T. and Yanagimoto, T. (2007).
#' Conjugate location--dispersion families.
#' \emph{Journal of the Japan Statistical Society}.
#'
#' @keywords package models distribution regression
#' @aliases ghf
#' @importFrom stats integrate uniroot optimize optim optimHess sd lm.fit
#'   model.frame model.response model.matrix runif rbinom
#' @importFrom graphics plot lines
"_PACKAGE"
