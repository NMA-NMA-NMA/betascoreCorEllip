#' Samples from normal, contaminated normal and t distributions
#'
#' Generates the samples of the simulation study of the paper, a multivariate
#' normal distribution with correlation matrix \code{R}, standard deviations
#' \code{sigma} and means \code{mu}, with or without contamination. It is meant
#' for teaching and for reproducing the simulation study, where it shows at once
#' when the classical tests fail and the robust ones do not.
#'
#' \describe{
#'   \item{\code{"normal"}}{no contamination;}
#'   \item{\code{"cont.scale"}}{a binomial number, with probability \code{eps},
#'     of observations drawn from the same normal distribution with the standard
#'     deviations multiplied by \code{kappa};}
#'   \item{\code{"cont.shift"}}{the same number of observations shifted by
#'     \code{kappa} standard deviations in every coordinate;}
#'   \item{\code{"t5"}}{a multivariate t distribution with 5 degrees of freedom
#'     and scale matrix built from \code{R} and \code{sigma}.}
#' }
#'
#' The contaminated observations, if any, are the first rows of the result.
#'
#' @param n Sample size.
#' @param R Correlation matrix.
#' @param sigma Standard deviations.
#' @param mu Means.
#' @param scheme One of \code{"normal"}, \code{"cont.scale"},
#'   \code{"cont.shift"} or \code{"t5"}.
#' @param eps Proportion of contamination, for \code{"cont.scale"} and
#'   \code{"cont.shift"}.
#' @param kappa Size of the contamination.
#'
#' @return An \code{n} by \code{ncol(R)} matrix.
#' @examples
#' set.seed(5)
#' x <- bcsample(50, equimatrix(3, 0.5), scheme = "cont.shift", eps = 0.1)
#' round(cor(x), 2)
#' @export
bcsample <- function(n, R, sigma = rep(1, ncol(R)), mu = rep(0, ncol(R)),
                     scheme = c("normal", "cont.scale", "cont.shift", "t5"),
                     eps = 0, kappa = 3) {
  scheme <- match.arg(scheme)
  R <- as.matrix(R); p <- ncol(R)
  if (length(sigma) != p || length(mu) != p)
    stop("'sigma' and 'mu' must have length ncol(R)")
  if (eps < 0 || eps > 1) stop("'eps' must lie in [0, 1]")
  if (scheme == "t5") {
    Z <- bc_rmvn(n, R, sigma)
    return(sweep(Z / sqrt(stats::rchisq(n, 5) / 5), 2, mu, "+"))
  }
  X <- bc_rmvn(n, R, sigma)
  m <- if (scheme == "normal") 0L else stats::rbinom(1, n, eps)
  if (m > 0) {
    idx <- seq_len(m)
    X[idx, ] <- if (scheme == "cont.scale") kappa * bc_rmvn(m, R, sigma)
                else bc_rmvn(m, R, sigma) + rep(kappa * sigma, each = m)
  }
  sweep(X, 2, mu, "+")
}
