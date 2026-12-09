#' Correction factor of the beta-score tests for elliptical distributions
#'
#' Estimates the factor \eqn{\tau(\beta,g)} by which the asymptotic
#' distribution of the Rao's \eqn{\beta}-score test-statistic under the null
#' hypothesis departs from the chi-square distribution when the data come from
#' an elliptical distribution with radial density \eqn{g} instead of the
#' multivariate normal distribution. Dividing the test-statistic by the
#' estimate gives a test with asymptotic size equal to the nominal level over
#' the whole elliptical family; this is what \code{\link{bctest}} does with
#' \code{correction = "tau"}.
#'
#' With \eqn{\widetilde{\boldsymbol{\Sigma}}_\beta=\widetilde{\boldsymbol{\Lambda}}_\beta^{1/2}
#' \widetilde{\boldsymbol{P}}_\beta\widetilde{\boldsymbol{\Lambda}}_\beta^{1/2}}
#' the restricted estimator of the scatter matrix, with
#' \eqn{\widetilde{\boldsymbol{\Lambda}}_\beta} diagonal and
#' \eqn{\widetilde{\boldsymbol{P}}_\beta} a correlation matrix,
#' \eqn{\widetilde{\boldsymbol{Z}}_h=\widetilde{\boldsymbol{P}}_\beta^{-1/2}
#' \widetilde{\boldsymbol{\Lambda}}_\beta^{-1/2}(\boldsymbol{X}_h-\widetilde{\boldsymbol{\mu}}_\beta)}
#' the standardized observations, with the symmetric square root of
#' \eqn{\widetilde{\boldsymbol{P}}_\beta}, \eqn{\widetilde{t}_h} their squared norms and
#' \eqn{\widetilde{w}_h=\exp(-\beta\widetilde{t}_h/2)}, the two estimators are
#' \deqn{\widehat{\tau}=\frac{(1+2\beta)^{p/2+2}}{np(p-1)}\sum_{h=1}^{n}
#'   \sum_{i\neq j}\widetilde{w}_h^{2}\widetilde{Z}_{hi}^{2}\widetilde{Z}_{hj}^{2},
#'   \qquad
#'   \widehat{\tau}_{\mathrm{rad}}=\frac{(1+2\beta)^{p/2+2}}{np(p+2)}
#'   \sum_{h=1}^{n}\widetilde{w}_h^{2}\widetilde{t}_h^{2}.}
#' Both are consistent under ellipticity, and with this standardization both,
#' and hence the corrected test-statistic, do not depend on the units of the
#' variables. The estimator based on cross moments,
#' \code{type = "pairs"}, is the recommended one: it also keeps the test valid
#' for complete uncorrelatedness when the components are independent, and in
#' small samples its downward bias compensates the shrinkage of the
#' test-statistic. For \eqn{\beta=0} the two estimators are those of
#' \eqn{1+\kappa}, with \eqn{\kappa} the kurtosis parameter, based on cross
#' moments and of Mardia type.
#'
#' The correction is not the constant \eqn{\sigma_1(\beta,g)} of Tyler (1983)
#' for the estimator of the scatter matrix, which governs the efficiency of the
#' tests and not their size; the two coincide only for \eqn{\beta=0}. See
#' \code{\link{bcelliptic}}.
#'
#' @param x The data, as in \code{\link{bcfit}}.
#' @param fit An object of class \code{"bcfit"} computed from \code{x}.
#' @param type \code{"pairs"} (the default) or \code{"radial"}.
#'
#' @return The estimate of \eqn{\tau(\beta,g)}, with the effective sample size
#'   \eqn{n_\beta=(\sum_h\widetilde{w}_h)^2/\sum_h\widetilde{w}_h^2} as
#'   attribute \code{"n.beta"}.
#'
#' @references
#' Martin, N. and Marin, J. M. (2026). Robust Rao's score tests on correlation
#' matrices under elliptical distributions. arXiv:2612.12504v1.
#' \url{https://arxiv.org/abs/2612.12504v1}
#'
#' Tyler, D. E. (1983). Robustness and efficiency properties of scatter
#' matrices. \emph{Biometrika} 70, 411-420.
#'
#' @seealso \code{\link{bcsigma1}}, the estimator of the ratio of the
#'   constants of Tyler, which does not restore the size.
#'
#' @examples
#' set.seed(5)
#' x <- bcsample(200, equimatrix(4, 0.4), scheme = "t5")
#' f <- bcfit(x, "equi.unknown", beta = 0.1)
#' bctau(x, f)
#' bctau(x, f, "radial")
#' @export
bctau <- function(x, fit, type = c("pairs", "radial")) {
  x <- bc_check_x(x)
  type <- match.arg(type)
  if (!inherits(fit, "bcfit")) stop("'fit' must be an object of class \"bcfit\"")
  p <- ncol(x); beta <- fit$beta
  Z <- bc_standardize(x, fit)
  t <- rowSums(Z^2)
  w <- exp(-beta * t / 2)
  K <- (1 + 2 * beta)^(p / 2 + 2)
  tau <- if (type == "pairs") {
    Z2 <- Z^2
    K * mean(w^2 * (rowSums(Z2)^2 - rowSums(Z2^2))) / (p * (p - 1))
  } else {
    K * mean(w^2 * t^2) / (p * (p + 2))
  }
  attr(tau, "n.beta") <- sum(w)^2 / sum(w^2)
  tau
}

#' Estimator of the ratio of the constants of Tyler
#'
#' Estimates \eqn{\sigma_1(\beta,g)/\sigma_1(\beta,\phi)}, the ratio of the
#' constant of Tyler (1983) for the minimum density power divergence estimator
#' of the scatter matrix at the elliptical distribution with radial density
#' \eqn{g} to its value under normality. It is the natural extension of the
#' correction of the likelihood theory, and it is given for comparison only:
#' for \eqn{\beta>0} it governs the efficiency of the tests and not their size,
#' and dividing the test-statistic by it does not restore the nominal size.
#' The correction that does is \code{\link{bctau}}.
#'
#' With the standardized observations, squared norms and weights of
#' \code{\link{bctau}}, \eqn{A_1}, \eqn{A_2} and \eqn{B} are estimated by the
#' sample means of \eqn{\widetilde{w}_h\widetilde{t}_h},
#' \eqn{\widetilde{w}_h\widetilde{t}_h^{2}} and
#' \eqn{\widetilde{w}_h^{2}\widetilde{t}_h^{2}}, and
#' \deqn{\widehat{\sigma}_1=\frac{p(p+2)B}{\{(p+2)A_1-\beta A_2\}^2},\qquad
#'   \sigma_1(\beta,\phi)=\frac{(1+\beta)^{p+4}}{(1+2\beta)^{p/2+2}}.}
#'
#' @inheritParams bctau
#'
#' @return The estimate of \eqn{\sigma_1(\beta,g)/\sigma_1(\beta,\phi)}.
#'
#' @references
#' Martin, N. and Marin, J. M. (2026). Robust Rao's score tests on correlation
#' matrices under elliptical distributions. arXiv:2612.12504v1.
#' \url{https://arxiv.org/abs/2612.12504v1}
#'
#' Tyler, D. E. (1983). Robustness and efficiency properties of scatter
#' matrices. \emph{Biometrika} 70, 411-420.
#'
#' @examples
#' set.seed(5)
#' x <- bcsample(200, equimatrix(4, 0.4), scheme = "t5")
#' f <- bcfit(x, "equi.unknown", beta = 0.1)
#' bcsigma1(x, f)
#' bctau(x, f)
#' @export
bcsigma1 <- function(x, fit) {
  x <- bc_check_x(x)
  if (!inherits(fit, "bcfit")) stop("'fit' must be an object of class \"bcfit\"")
  p <- ncol(x); beta <- fit$beta
  Z <- bc_standardize(x, fit)
  t <- rowSums(Z^2)
  w <- exp(-beta * t / 2)
  A1 <- mean(w * t); A2 <- mean(w * t^2); B <- mean(w^2 * t^2)
  s1 <- p * (p + 2) * B / ((p + 2) * A1 - beta * A2)^2
  s1 / ((1 + beta)^(p + 4) / (1 + 2 * beta)^(p / 2 + 2))
}

# Observations standardized by the restricted estimators,
# Z_h = P^{-1/2} Lambda^{-1/2} (X_h - mu), with the symmetric square root of the
# correlation matrix P, so that the result does not depend on the units of the
# variables. Rows are the observations.
bc_standardize <- function(x, fit) {
  p <- ncol(x)
  ev <- eigen(fit$R, symmetric = TRUE)
  Pih <- ev$vectors %*% diag(1 / sqrt(ev$values), p) %*% t(ev$vectors)
  sweep(sweep(x, 2, fit$mu), 2, fit$sigma, "/") %*% Pih
}

#' The two scalars of the beta-score tests at an elliptical distribution
#'
#' Computes, for an elliptical distribution, the scale factor
#' \eqn{c_\beta(g)} of the minimum density power divergence functional of the
#' scatter matrix, the constant \eqn{\sigma_1(\beta,g)} of Tyler (1983), which
#' governs the efficiency of the Rao's \eqn{\beta}-score tests, and the factor
#' \eqn{\tau(\beta,g)}, which governs their size.
#'
#' With \eqn{t} the squared Mahalanobis distance with respect to
#' \eqn{c_\beta(g)\boldsymbol{\Sigma}_0}, \eqn{w=\exp(-\beta t/2)},
#' \eqn{A_k=\mathrm{E}[wt^k]} and \eqn{B=\mathrm{E}[w^2t^2]},
#' \deqn{\sigma_1(\beta,g)=\frac{p(p+2)B}{\{(p+2)A_1-\beta A_2\}^2},\qquad
#'   \tau(\beta,g)=(1+2\beta)^{p/2+2}\frac{B}{p(p+2)},}
#' and \eqn{c_\beta(g)} solves
#' \eqn{\mathrm{E}[wt]/p=\mathrm{E}[w]-\beta(1+\beta)^{-(p/2+1)}}. Under
#' normality \eqn{\tau=1} and \eqn{\sigma_1} is the inverse of the asymptotic
#' relative efficiency given by \code{\link{bcare}}; for \eqn{\beta=0} both
#' equal \eqn{1+\kappa}. The ratio \eqn{\sigma_1(\beta,g)/\sigma_1(\beta,\phi)}
#' is the correction of the Wald-type tests; it differs from \eqn{\tau(\beta,g)}
#' for \eqn{\beta>0}, and using it to correct the score tests moves their size
#' in the wrong direction.
#'
#' The families available are the multivariate normal, the multivariate
#' \eqn{t} with \code{df} degrees of freedom (\code{df > 4} for \eqn{\beta=0})
#' and the multivariate power exponential distribution of Gomez,
#' Gomez-Villegas and Marin (1998), with density proportional to
#' \eqn{\exp(-t^{s}/2)} in the squared radius and shape parameter
#' \code{shape} \eqn{=s>0}, which has lighter tails than the normal one for
#' \eqn{s>1}.
#'
#' @param beta Tuning parameter, a single value \code{beta >= 0}.
#' @param p Dimension.
#' @param family \code{"normal"}, \code{"t"} or \code{"powerexp"}.
#' @param df Degrees of freedom of the \eqn{t} distribution.
#' @param shape Shape parameter of the power exponential distribution.
#'
#' @return A named vector with components \code{c}, \code{sigma1},
#'   \code{sigma1.ratio} (\eqn{\sigma_1(\beta,g)/\sigma_1(\beta,\phi)}) and
#'   \code{tau}.
#'
#' @references
#' Gomez, E., Gomez-Villegas, M. A. and Marin, J. M. (1998). A multivariate
#' generalization of the power exponential family of distributions.
#' \emph{Communications in Statistics - Theory and Methods} 27, 589-600.
#'
#' Tyler, D. E. (1983). Robustness and efficiency properties of scatter
#' matrices. \emph{Biometrika} 70, 411-420.
#'
#' @examples
#' bcelliptic(0.3, 3, "t", df = 5)
#' sapply(c(0.1, 0.3, 0.5), bcelliptic, p = 7, family = "t", df = 5)
#' bcelliptic(0.1, 4, "powerexp", shape = 2)
#' @export
bcelliptic <- function(beta, p, family = c("normal", "t", "powerexp"),
                       df = NULL, shape = NULL) {
  family <- match.arg(family)
  if (!is.numeric(beta) || length(beta) != 1L || beta < 0)
    stop("'beta' must be a single non-negative number")
  if (p < 2) stop("'p' must be at least 2")
  dens <- switch(family,
    normal = function(s) stats::dchisq(s, p),
    t = {
      if (is.null(df) || df <= 0) stop("'df' must be positive")
      if (beta == 0 && df <= 4) stop("for beta = 0 the t distribution needs df > 4")
      function(s) stats::df(s / p, p, df) / p
    },
    powerexp = {
      if (is.null(shape) || shape <= 0) stop("'shape' must be positive")
      lk <- log(shape) + lgamma(p / 2) - p / (2 * shape) * log(2) - lgamma(p / (2 * shape))
      function(s) ifelse(s > 0, exp(lk + (p / 2 - 1) * log(s) - s^shape / 2), 0)
    })
  E <- function(f) stats::integrate(function(s) f(s) * dens(s), 0, Inf,
                                    rel.tol = 1e-10, subdivisions = 1000L)$value
  if (beta == 0) {
    cb <- E(function(s) s) / p
  } else {
    eq <- function(cc) E(function(s) exp(-beta * s / cc / 2) * s / cc) / p -
      E(function(s) exp(-beta * s / cc / 2)) + beta * (1 + beta)^(-(p / 2 + 1))
    cb <- stats::uniroot(eq, c(1e-3, 50), tol = 1e-12)$root
  }
  A1 <- E(function(s) exp(-beta * s / cb / 2) * s / cb)
  A2 <- E(function(s) exp(-beta * s / cb / 2) * (s / cb)^2)
  B  <- E(function(s) exp(-beta * s / cb) * (s / cb)^2)
  s1 <- p * (p + 2) * B / ((p + 2) * A1 - beta * A2)^2
  s1phi <- (1 + beta)^(p + 4) / (1 + 2 * beta)^(p / 2 + 2)
  c(c = cb, sigma1 = s1, sigma1.ratio = s1 / s1phi,
    tau = (1 + 2 * beta)^(p / 2 + 2) * B / (p * (p + 2)))
}

#' Test of equicorrelation based on Kendall's rank correlations
#'
#' Computes the test of equicorrelation with an unknown common coefficient
#' based on Kendall's rank correlations with the structured weighting of
#' Perreault, Neslehova and Duchesne (2023) under exchangeability. It is valid
#' over the elliptical family without moment conditions and is reported by
#' \code{\link{bcclassical}} for comparison.
#'
#' The asymptotic variance-covariance matrix of the Kendall's correlations is
#' estimated by the plug-in estimator \eqn{4\,\mathrm{Cov}(\hat h)} of the
#' first-order projections, and its entries are averaged over the three
#' classes (variances, pairs with a common index, disjoint pairs). The
#' statistic is \eqn{n(\hat{\boldsymbol\tau}-\bar\tau\boldsymbol1)^{\top}
#' \bar{\boldsymbol\Sigma}^{-}(\hat{\boldsymbol\tau}-\bar\tau\boldsymbol1)},
#' with \eqn{(p+1)(p-2)/2} degrees of freedom. Ties are given sign zero.
#'
#' @param x The data, as in \code{\link{bcfit}}, with at least three columns.
#'
#' @return A list with components \code{statistic}, \code{df},
#'   \code{p.value} and \code{tau}, the mean Kendall's correlation.
#'
#' @references
#' Perreault, S., Neslehova, J. G. and Duchesne, T. (2023). Hypothesis tests
#' for structured rank correlation matrices. \emph{Journal of the American
#' Statistical Association} 118, 2889-2900.
#'
#' @examples
#' set.seed(6)
#' bckendall(bcsample(100, equimatrix(4, 0.5), scheme = "t5"))
#' @export
bckendall <- function(x) {
  x <- bc_check_x(x)
  n <- nrow(x); p <- ncol(x)
  if (p < 3L) stop("the test of equicorrelation needs at least three variables")
  pr <- t(utils::combn(p, 2)); q <- nrow(pr)
  H <- matrix(0, n, q); tau <- numeric(q)
  for (m in seq_len(q)) {
    sg <- sign(outer(x[, pr[m, 1]], x[, pr[m, 1]], "-")) *
      sign(outer(x[, pr[m, 2]], x[, pr[m, 2]], "-"))
    H[, m] <- rowSums(sg) / (n - 1)
    tau[m] <- sum(sg) / (n * (n - 1))
  }
  Sig <- 4 * stats::cov(H)
  common <- outer(seq_len(q), seq_len(q),
                  Vectorize(function(u, v) length(intersect(pr[u, ], pr[v, ]))))
  Sbar <- ifelse(common == 2, mean(diag(Sig)),
                 ifelse(common == 1, mean(Sig[common == 1]), mean(Sig[common == 0])))
  # the structured matrix has the eigenvalue of the direction 1 and two others;
  # the vector of deviations is orthogonal to 1, so the inverse on the
  # orthogonal complement is obtained from the spectral decomposition
  e <- eigen(Sbar, symmetric = TRUE)
  keep <- e$values > 1e-10 * max(e$values)
  d <- tau - mean(tau)
  pd <- crossprod(e$vectors[, keep, drop = FALSE], d)
  stat <- n * sum(pd^2 / e$values[keep])
  df <- (p + 1) * (p - 2) / 2
  list(statistic = stat, df = df,
       p.value = stats::pchisq(stat, df, lower.tail = FALSE), tau = mean(tau))
}
