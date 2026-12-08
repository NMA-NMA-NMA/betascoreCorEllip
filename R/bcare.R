#' Asymptotic relative efficiency of the beta-score tests
#'
#' Computes the asymptotic relative efficiency of the Rao's \eqn{\beta}-score
#' test with respect to the classical Rao's score test (\eqn{\beta=0}) under
#' contiguous alternatives,
#' \deqn{\mathrm{ARE}(\beta,p)=\frac{(1+2\beta)^{p/2+2}}{(1+\beta)^{p+4}},}
#' which is the same for the four hypotheses and depends neither on the null
#' correlation matrix, nor on the direction of the alternative, nor on the
#' nuisance parameters. It is equal to one only for \eqn{\beta=0} and, for
#' \eqn{\beta>0}, it decreases in \eqn{\beta} and in \eqn{p}, so the tuning
#' parameter should be chosen smaller as the dimension increases.
#'
#' @param beta Numeric vector of tuning parameters, \code{beta >= 0}.
#' @param p Numeric vector of dimensions.
#' @param level If not \code{NULL}, a number in \eqn{(0,1)}; the function then
#'   returns, for each \code{p}, the largest \code{beta} whose efficiency is at
#'   least \code{level}.
#'
#' @return If \code{level} is \code{NULL}, a matrix with one row per value of
#'   \code{beta} and one column per value of \code{p}; otherwise a named
#'   numeric vector.
#'
#' @examples
#' bcare(c(0.05, 0.1, 0.2, 0.3, 0.5), p = c(2, 3, 5, 10, 20))
#' bcare(p = c(2, 3, 5, 10, 20), level = 0.95)
#' @export
bcare <- function(beta, p, level = NULL) {
  are <- function(b, p) (1 + 2 * b)^(p / 2 + 2) / (1 + b)^(p + 4)
  if (!is.null(level)) {
    if (level <= 0 || level >= 1) stop("'level' must lie in (0, 1)")
    out <- vapply(p, function(pp)
      stats::uniroot(function(b) are(b, pp) - level, c(0, 50), tol = 1e-10)$root,
      numeric(1))
    names(out) <- paste0("p=", p)
    return(out)
  }
  if (any(beta < 0)) stop("'beta' must be non-negative")
  out <- outer(beta, p, are)
  dimnames(out) <- list(paste0("beta=", beta), paste0("p=", p))
  out
}
