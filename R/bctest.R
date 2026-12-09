#' Rao's beta-score tests on correlation matrices
#'
#' Tests a null hypothesis on the correlation matrix of a multivariate normal
#' distribution with the Rao's \eqn{\beta}-score test built on the restricted
#' minimum density power divergence estimators. The tuning parameter
#' \code{beta} balances robustness and efficiency, and \code{beta = 0} gives the
#' classical Rao's score test.
#'
#' The four hypotheses of the paper are available.
#'
#' \describe{
#'   \item{\code{"independence"}}{complete uncorrelatedness,
#'     \eqn{\boldsymbol{R}=\boldsymbol{I}_p}, with \eqn{p(p-1)/2} degrees of
#'     freedom;}
#'   \item{\code{"specified"}}{a specified correlation matrix,
#'     \eqn{\boldsymbol{R}=\boldsymbol{R}_0}, with \eqn{p(p-1)/2} degrees of
#'     freedom;}
#'   \item{\code{"equi.fixed"}}{an equicorrelation with a fixed common
#'     coefficient \code{rho0}, with \eqn{p(p-1)/2} degrees of freedom;}
#'   \item{\code{"equi.unknown"}}{an equicorrelation with an unknown common
#'     coefficient, with \eqn{(p+1)(p-2)/2} degrees of freedom.}
#' }
#'
#' The test-statistic is
#' \deqn{\widetilde{R}_{\beta,n}=n\tilde{\kappa}_0^{2}\kappa_1^{-1}\,
#'   \mathrm{trace}((\boldsymbol{R}_0^{-1}\widetilde{\boldsymbol{R}}_{\beta}-\boldsymbol{I}_p)^{2}),}
#' with \eqn{\widetilde{\boldsymbol{R}}_{\beta}} the weighted correlation
#' matrix at the restricted estimators, and its asymptotic distribution under
#' the null hypothesis is chi-square.
#'
#' The classical tests of the same hypothesis are always computed as well, see
#' \code{\link{bcclassical}}, and they are printed below the robust test. Their
#' comparison with the robust test is the quickest way to see whether a few
#' observations drive the decision.
#'
#' For \code{beta > 0} the root of the estimating equations is checked as
#' described in \code{\link{bcfit}}. A warning is given when it is not
#' identified, in which case the test-statistic should be discarded; this
#' happens for large values of \code{beta} in small samples. The behaviour of the
#' test-statistic over an interval of values of \code{beta} is obtained with
#' \code{\link{bcpath}}, and the loss of asymptotic efficiency with
#' \code{\link{bcare}}.
#'
#' With \code{correction = "tau"} the test-statistic is divided by the
#' estimate of the factor \eqn{\tau(\beta,g)} given by \code{\link{bctau}},
#' and the test keeps its asymptotic size over the whole family of elliptical
#' distributions, not only under normality; for complete uncorrelatedness it
#' also does so when the components are independent. \code{"tau.radial"} uses
#' the estimator based on the squared radius instead, which is valid under
#' ellipticity only. The correction is recommended whenever normality is in
#' doubt; with \code{correction = "none"} (the default) the test is the one of
#' Martin and Almaraz (2026) for the multivariate normal model.
#' \code{"sigma1"} divides by the estimate of the ratio of the constants of
#' Tyler given by \code{\link{bcsigma1}}; it is given for comparison only,
#' because it does not restore the size for \eqn{\beta>0}.
#'
#' @inheritParams bcfit
#' @param correction \code{"none"} (the default), \code{"tau"},
#'   \code{"tau.radial"} or \code{"sigma1"}, see Details.
#' @param classical If \code{TRUE}, the classical tests are added.
#' @param ... Further arguments passed to \code{\link{bcfit}}.
#'
#' @return An object of class \code{c("bctest", "htest")}, with the usual
#'   components \code{statistic}, \code{parameter} (the degrees of freedom),
#'   \code{p.value}, \code{method} and \code{data.name}, and in addition
#'   \code{beta}, \code{fit}, the restricted fit of class \code{"bcfit"},
#'   \code{Rtilde}, the weighted correlation matrix, \code{weights}, the
#'   weights of the observations, \code{tau}, the estimated correction factor
#'   (the estimate of the ratio of the constants of Tyler for
#'   \code{correction = "sigma1"})
#'   (\code{NA} when \code{correction = "none"}), \code{statistic.uncorrected},
#'   and \code{classical}, a data frame with the classical tests.
#'
#' @references
#' Martin, N. and Almaraz, E. (2026). Rao's score tests on correlation matrices.
#' arXiv:2012.14238v3. \url{https://arxiv.org/abs/2012.14238v3}
#'
#' Martin, N. and Marin, J. M. (2026). Robust Rao's score tests on correlation
#' matrices under elliptical distributions. arXiv:2612.12504v1.
#' \url{https://arxiv.org/abs/2612.12504v1}
#'
#' @examples
#' set.seed(2)
#' x <- bcsample(100, diag(3), scheme = "cont.scale", eps = 0.05)
#' bctest(x, "independence", beta = 0.2)
#'
#' if (requireNamespace("HSAUR2", quietly = TRUE)) {
#'   data("heptathlon", package = "HSAUR2")
#'   X <- as.matrix(heptathlon[, 1:7])
#'   X[, c("hurdles", "run200m", "run800m")] <- -X[, c("hurdles", "run200m", "run800m")]
#'   bctest(X, "equi.unknown", beta = 0.1)
#'   bctest(X, "equi.unknown", beta = 0.1, correction = "tau")
#' }
#' @export
bctest <- function(x, hypothesis = c("independence", "specified", "equi.fixed",
                                     "equi.unknown"),
                   beta = 0.1, R0 = NULL, rho0 = NULL,
                   correction = c("none", "tau", "tau.radial", "sigma1"), classical = TRUE, ...) {
  dname <- deparse1(substitute(x))
  x <- bc_check_x(x)
  hypothesis <- match.arg(hypothesis)
  correction <- match.arg(correction)
  p <- ncol(x)
  fit <- bcfit(x, hypothesis, beta = beta, R0 = R0, rho0 = rho0, ...)
  if (fit$boundary) {
    stat <- NA_real_; a <- list(Rt = NULL, w = NULL)
  } else {
    a <- bc_pieces(x, fit$mu, fit$sigma, fit$R, beta)
    stat <- a$statistic
  }
  stat0 <- stat
  tau <- NA_real_
  if (correction != "none" && !fit$boundary) {
    tau <- bc_correction(x, fit, correction)
    stat <- stat / tau
  }
  if (!fit$root.ok)
    warning("the root of the estimating equations is not identified for beta = ",
            beta, "; the test-statistic should be discarded", call. = FALSE)
  d <- bc_df(hypothesis, p)
  names(stat) <- "R"
  names(d) <- "df"
  out <- list(statistic = stat, parameter = d,
              p.value = stats::pchisq(stat, d, lower.tail = FALSE),
              method = paste0("Rao's beta-score test of ", bc_hyp_label(hypothesis),
                              ", beta = ", format(beta),
                              if (correction != "none")
                                paste0(",\n corrected for elliptical distributions, ",
                                       if (correction == "sigma1") "sigma1 ratio" else "tau",
                                       " = ", format(tau, digits = 4))),
              data.name = dname, beta = beta, fit = fit, Rtilde = a$Rt,
              weights = a$w, hypothesis = hypothesis, correction = correction,
              tau = tau, statistic.uncorrected = unname(stat0))
  if (classical) out$classical <- bcclassical(x, hypothesis, R0 = R0, rho0 = rho0)
  class(out) <- c("bctest", "htest")
  out
}

#' @export
print.bctest <- function(x, digits = getOption("digits"), ...) {
  cl <- x$classical
  class(x) <- "htest"
  x$classical <- NULL
  print(x, digits = digits, ...)
  if (!is.null(cl)) {
    cat("Classical tests of the same hypothesis\n")
    tab <- data.frame(statistic = format(cl$statistic, digits = 4),
                      df = cl$df, p.value = format.pval(cl$p.value, digits = 3),
                      row.names = cl$test)
    print(tab)
    cat("\n")
  }
  if (!x$fit$root.ok)
    cat("The root of the estimating equations is not identified;",
        "the test-statistic should be discarded.\n\n")
  invisible(x)
}

#' Classical tests on correlation matrices
#'
#' Computes the classical tests of a hypothesis on the correlation matrix, all
#' of them with their asymptotic chi-square distribution under the null
#' hypothesis.
#'
#' \describe{
#'   \item{\code{Rao (beta = 0)}}{the classical Rao's score test, for the four
#'     hypotheses;}
#'   \item{\code{LRT}}{the likelihood ratio test,
#'     \eqn{n(\log|\widehat{\boldsymbol{\Sigma}}_0|-\log|\boldsymbol{S}|)}, for
#'     the four hypotheses;}
#'   \item{\code{Bartlett}}{the likelihood ratio test of complete
#'     uncorrelatedness with the correction factor of Bartlett (1954);}
#'   \item{\code{Spearman}}{a rank-based test of complete uncorrelatedness,
#'     \eqn{n\sum_{i<j}r_{S,ij}^{2}}, with the Spearman coefficients;}
#'   \item{\code{Jennrich}}{the test of Jennrich (1970) for a specified
#'     correlation matrix, also used for an equicorrelation with a fixed
#'     coefficient;}
#'   \item{\code{Lawley}}{the test of Lawley (1963) for an equicorrelation with
#'     an unknown common coefficient;}
#'   \item{\code{Kendall}}{the test of Perreault, Neslehova and Duchesne (2023)
#'     for an equicorrelation with an unknown common coefficient, based on
#'     Kendall's rank correlations, see \code{\link{bckendall}}; unlike the
#'     others, it is valid over the elliptical family.}
#' }
#'
#' @inheritParams bcfit
#' @return A data frame with columns \code{test}, \code{statistic}, \code{df}
#'   and \code{p.value}.
#'
#' @references
#' Bartlett, M. S. (1954). A note on the multiplying factors for various
#' \eqn{\chi^2} approximations. \emph{Journal of the Royal Statistical Society,
#' Series B} 16, 296-298.
#'
#' Jennrich, R. I. (1970). An asymptotic \eqn{\chi^2} test for the equality of
#' two correlation matrices. \emph{Journal of the American Statistical
#' Association} 65, 904-912.
#'
#' Lawley, D. N. (1963). On testing a set of correlation coefficients for
#' equality. \emph{The Annals of Mathematical Statistics} 34, 149-151.
#'
#' Perreault, S., Neslehova, J. G. and Duchesne, T. (2023). Hypothesis tests
#' for structured rank correlation matrices. \emph{Journal of the American
#' Statistical Association} 118, 2889-2900.
#'
#' @examples
#' set.seed(3)
#' x <- bcsample(200, equimatrix(4, 0.3))
#' bcclassical(x, "equi.unknown")
#' @export
bcclassical <- function(x, hypothesis = c("independence", "specified", "equi.fixed",
                                          "equi.unknown"),
                        R0 = NULL, rho0 = NULL) {
  x <- bc_check_x(x)
  hypothesis <- match.arg(hypothesis)
  n <- nrow(x); p <- ncol(x); d <- bc_df(hypothesis, p)
  tests <- list()

  f0 <- bcfit(x, hypothesis, beta = 0, R0 = R0, rho0 = rho0)
  tests[["Rao (beta = 0)"]] <- bc_pieces(x, f0$mu, f0$sigma, f0$R, 0)$statistic

  Sig0 <- diag(f0$sigma, p) %*% f0$R %*% diag(f0$sigma, p)
  S <- crossprod(sweep(x, 2, colMeans(x))) / n
  ld <- function(M) as.numeric(determinant(M, logarithm = TRUE)$modulus)
  tests[["LRT"]] <- n * (ld(Sig0) - ld(S))

  Rp <- stats::cor(x)
  if (hypothesis == "independence") {
    tests[["Bartlett"]] <- -(n - 1 - (2 * p + 5) / 6) * ld(Rp)
    rs <- stats::cor(x, method = "spearman")
    tests[["Spearman"]] <- n * sum(rs[lower.tri(rs)]^2)
  }
  if (hypothesis %in% c("specified", "equi.fixed")) {
    R <- bc_null_matrix(hypothesis, p, R0, rho0)
    tests[["Jennrich"]] <- n / 2 * bc_quad_star(Rp - R, R, equi = FALSE)
  }
  if (hypothesis == "equi.unknown") {
    r <- Rp[lower.tri(Rp)]; rbar <- mean(r)
    rk <- (rowSums(Rp) - 1) / (p - 1); lam <- 1 - rbar
    muL <- (p - 1)^2 * (1 - lam^2) / (p - (p - 2) * lam^2)
    tests[["Lawley"]] <- n / lam^2 * (sum((r - rbar)^2) - muL * sum((rk - rbar)^2))
    tests[["Kendall"]] <- bckendall(x)$statistic
  }
  st <- unlist(tests)
  data.frame(test = names(st), statistic = unname(st), df = d,
             p.value = stats::pchisq(unname(st), d, lower.tail = FALSE),
             stringsAsFactors = FALSE)
}

# Correction factor of the test-statistic, see bctest()
bc_correction <- function(x, fit, correction) {
  switch(correction,
         tau = as.numeric(bctau(x, fit, "pairs")),
         tau.radial = as.numeric(bctau(x, fit, "radial")),
         sigma1 = as.numeric(bcsigma1(x, fit)))
}
