
#' Plot a general hyperbola family density
#'
#' Plots (or adds to a plot) a general hyperbola family density.
#'
#' @param x the values at which to evaluate the density.
#' @param mu,tau,kappa,gamma the parameters, as for \code{\link{dghf}}.
#' @param add if \code{TRUE}, add the density to the current plot.
#' @param xlab,ylab,type passed to \code{\link{plot}}.
#' @param ... further graphical parameters.
#'
#' @return The density values, invisibly.
#' @author Peter K. Dunn
#' @seealso \code{\link{dghf}}
#' @keywords hplot
#'
#' @examples
#' x <- seq(-4, 4, length = 300)
#' ghf.plot(x, kappa = 1, gamma = 1)
#' ghf.plot(x, kappa = 3, gamma = 0.5, add = TRUE, lty = 2)
#' ghf.plot(x, kappa = 0.5, gamma = 3, add = TRUE, lty = 3)
#'
#' @export
ghf.plot <- function(x, mu = 0, tau = 1, kappa = 1, gamma = 1, add = FALSE,
                     xlab = expression(italic(x)), ylab = "Density", type = "l", ...) {
   f <- dghf(x, mu = mu, tau = tau, kappa = kappa, gamma = gamma)
   if ( add ) {
      graphics::lines(x, f, ...)
   } else {
      graphics::plot(x, f, type = type, xlab = xlab, ylab = ylab, ...)
   }
   invisible(f)
}
