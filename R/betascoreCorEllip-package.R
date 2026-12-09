#' betascoreCorEllip: Robust Rao's Score Tests on Correlation Matrices under
#' Elliptical Distributions
#'
#' Rao's \eqn{\beta}-score tests for four hypotheses on the correlation matrix,
#' built on the restricted minimum density power divergence estimators of the
#' multivariate normal model and corrected so that they keep their asymptotic
#' size over the whole family of elliptical distributions. A tuning parameter
#' \eqn{\beta \ge 0} balances robustness and efficiency, and \eqn{\beta = 0}
#' gives the classical Rao's score tests. Every robust test is reported together
#' with the classical tests of the same hypothesis.
#'
#' The package extends \pkg{betascoreCor} and will be merged into it; the
#' functions have the same names, so the two packages should not be attached
#' at the same time.
#'
#' The main functions are
#' \describe{
#'   \item{\code{\link{bctest}}}{the test at a single value of \eqn{\beta},
#'     with the classical tests of the same hypothesis;}
#'   \item{\code{\link{bcpath}}}{the test-statistic over a grid of values of
#'     \eqn{\beta}, with the root diagnostic and a \code{plot} method;}
#'   \item{\code{\link{bcfit}}}{the restricted minimum density power divergence
#'     estimators;}
#'   \item{\code{\link{bcare}}}{the asymptotic relative efficiency, for the
#'     choice of \eqn{\beta};}
#'   \item{\code{\link{bctau}}}{the correction for elliptical distributions,
#'     used by \code{bctest(..., correction = "tau")};}
#'   \item{\code{\link{bcelliptic}}}{the two scalars \eqn{\sigma_1(\beta,g)}
#'     and \eqn{\tau(\beta,g)} at the normal, \eqn{t} and power exponential
#'     distributions;}
#'   \item{\code{\link{bcsigma1}}}{the estimator of the ratio of the constants
#'     of Tyler, for comparison;}
#'   \item{\code{\link{bckendall}}}{the test of equicorrelation based on
#'     Kendall's rank correlations;}
#'   \item{\code{\link{bcsample}}}{samples with and without contamination.}
#' }
#'
#' @references
#' Martin, N. and Almaraz, E. (2026). Rao's score tests on correlation matrices.
#' arXiv:2012.14238v3. \url{https://arxiv.org/abs/2012.14238v3}
#'
#' Martin, N. and Marin, J. M. (2026). Robust Rao's score tests on correlation
#' matrices under elliptical distributions. arXiv:2612.12504v1.
#' \url{https://arxiv.org/abs/2612.12504v1}
#'
#' @importFrom graphics abline legend lines plot points
#' @importFrom stats cor mad median optim pchisq qchisq rbinom rchisq rnorm sd
#'   uniroot
#' @keywords internal
"_PACKAGE"
