#' Restricted minimum density power divergence estimators
#'
#' Computes the minimum density power divergence estimators of the means and
#' standard deviations of a multivariate normal distribution, and of the common
#' correlation coefficient for the hypothesis \code{"equi.unknown"}, restricted
#' to the null hypothesis on the correlation matrix. For \code{beta = 0} they
#' are the restricted maximum likelihood estimators.
#'
#' The estimator is the consistent root of the restricted estimating
#' equations. For \code{beta > 0} it is not the global minimizer of the
#' objective function, which is unbounded from below for small sample sizes, so
#' it is reached by a descent algorithm (BFGS) started at consistent values, the
#' classical ones (means, standard deviations, Pearson correlations) and the
#' robust ones (medians, median absolute deviations and
#' \eqn{\sin(\frac{\pi}{2}\tau_{ij})}, with \eqn{\tau_{ij}} the Kendall
#' coefficients), with the analytic gradient of the objective function,
#' together with any starting value supplied in
#' \code{extra.starts}. When the starts reach different solutions, the one with
#' the smallest value of the objective function is taken.
#'
#' The root diagnostic compares the values of the objective function reached
#' from the different starts. Under the null hypothesis and for a sample size
#' that is not too small they coincide up to the tolerance of the optimizer.
#' When they differ by more than \code{tol} times \code{max(1, |objective|)},
#' or when the solution lies on the boundary of the parameter space, the root is
#' flagged as not identified and the test-statistics built on it should be
#' discarded.
#'
#' @param x A numeric matrix or data frame, one row per observation.
#' @param hypothesis The null hypothesis, one of \code{"independence"}
#'   (the default), \code{"specified"}, \code{"equi.fixed"} or
#'   \code{"equi.unknown"}.
#' @param beta Tuning parameter, \code{beta >= 0}.
#' @param R0 The correlation matrix of the hypothesis \code{"specified"}.
#' @param rho0 The common correlation coefficient of the hypothesis
#'   \code{"equi.fixed"}.
#' @param extra.starts A list of additional starting values. For the
#'   hypotheses with a fixed correlation matrix each element is the vector
#'   \code{c(mu, log(sigma))}; for \code{"equi.unknown"} a third block is added
#'   with the logit transformation of the common coefficient used internally.
#' @param tol Relative tolerance of the root diagnostic.
#' @param reltol Relative convergence tolerance of \code{\link[stats]{optim}}.
#'   The closed forms of the test-statistic in the paper rely on the
#'   estimating equations, which are satisfied up to this tolerance.
#' @param maxit Maximum number of iterations of \code{\link[stats]{optim}}.
#'
#' @return An object of class \code{"bcfit"}, a list with components
#'   \code{mu}, \code{sigma}, \code{R} (the correlation matrix under the null
#'   hypothesis, estimated for \code{"equi.unknown"}), \code{rho} (the common
#'   coefficient, \code{NA} when the hypothesis is not an equicorrelation),
#'   \code{objective}, \code{all.objectives} (one value per start),
#'   \code{spread} (their range), \code{boundary}, \code{converged},
#'   \code{residuals} (the largest absolute residuals of the estimating
#'   equations), \code{root.ok} (the outcome of the root diagnostic),
#'   \code{beta} and \code{hypothesis}.
#'
#' @references
#' Basu, A., Harris, I. R., Hjort, N. L. and Jones, M. C. (1998). Robust and
#' efficient estimation by minimising a density power divergence.
#' \emph{Biometrika} 85, 549-559.
#'
#' @seealso \code{\link{bctest}}, which calls this function.
#' @examples
#' set.seed(1)
#' x <- bcsample(100, equimatrix(3, 0.5), sigma = c(1, 2, 0.5))
#' bcfit(x, "equi.unknown", beta = 0.2)
#' @export
bcfit <- function(x, hypothesis = c("independence", "specified", "equi.fixed",
                                    "equi.unknown"),
                  beta = 0, R0 = NULL, rho0 = NULL, extra.starts = list(),
                  tol = 1e-6, reltol = 1e-12, maxit = 2000) {
  x <- bc_check_x(x)
  hypothesis <- match.arg(hypothesis)
  if (!is.numeric(beta) || length(beta) != 1L || beta < 0)
    stop("'beta' must be a single non-negative number")
  p <- ncol(x)
  ctrl <- list(reltol = reltol, maxit = maxit)

  if (hypothesis != "equi.unknown") {
    R <- bc_null_matrix(hypothesis, p, R0, rho0)
    obj <- function(par) {
      v <- try(bc_objective(x, par[1:p], exp(par[(p + 1):(2 * p)]), R, beta),
               silent = TRUE)
      if (inherits(v, "try-error") || !is.finite(v)) 1e10 else v
    }
    grad <- function(par) {
      g <- try(bc_gradient(x, par[1:p], exp(par[(p + 1):(2 * p)]), R, beta),
               silent = TRUE)
      if (inherits(g, "try-error") || any(!is.finite(g))) rep(0, 2 * p) else g
    }
    starts <- c(lapply(bc_start_values(x), function(s) c(s$mu, log(s$sigma))),
                extra.starts)
    fits <- lapply(starts, function(s)
      stats::optim(s, obj, grad, method = "BFGS", control = ctrl))
    v <- vapply(fits, `[[`, numeric(1), "value")
    best <- fits[[which.min(v)]]
    rho <- if (hypothesis == "equi.fixed") rho0 else if (hypothesis == "independence") 0 else NA_real_
    out <- list(mu = best$par[1:p], sigma = exp(best$par[(p + 1):(2 * p)]), R = R,
                rho = rho, boundary = (min(v) >= 1e9))
  } else {
    if (p < 3L) stop("the hypothesis \"equi.unknown\" needs at least three variables")
    rho.of <- function(t) -1 / (p - 1) + p / (p - 1) / (1 + exp(-t))
    t.of <- function(r) -log(p / (p - 1) / (r + 1 / (p - 1)) - 1)
    obj <- function(par) {
      r <- rho.of(par[2 * p + 1])
      if (!is.finite(r) || r <= -1 / (p - 1) + 1e-6 || r >= 1 - 1e-6) return(1e10)
      v <- try(bc_objective(x, par[1:p], exp(par[(p + 1):(2 * p)]),
                            equimatrix(p, r), beta), silent = TRUE)
      if (inherits(v, "try-error") || !is.finite(v)) 1e10 else v
    }
    E <- matrix(1, p, p) - diag(p)
    grad <- function(par) {
      tt <- par[2 * p + 1]; r <- rho.of(tt)
      g <- try(bc_gradient(x, par[1:p], exp(par[(p + 1):(2 * p)]),
                           equimatrix(p, r), beta, E), silent = TRUE)
      if (inherits(g, "try-error") || any(!is.finite(g))) return(rep(0, 2 * p + 1))
      s <- 1 / (1 + exp(-tt))
      g[2 * p + 1] <- g[2 * p + 1] * p / (p - 1) * s * (1 - s)   # d rho / d t
      g
    }
    starts <- c(lapply(bc_start_values(x), function(s) {
      r <- min(max(mean(s$R[lower.tri(s$R)]), -1 / (p - 1) + 0.01), 0.99)
      c(s$mu, log(s$sigma), t.of(r))
    }), extra.starts)
    fits <- lapply(starts, function(s)
      stats::optim(s, obj, grad, method = "BFGS", control = ctrl))
    v <- vapply(fits, `[[`, numeric(1), "value")
    best <- fits[[which.min(v)]]
    rho <- rho.of(best$par[2 * p + 1])
    out <- list(mu = best$par[1:p], sigma = exp(best$par[(p + 1):(2 * p)]),
                R = equimatrix(p, rho), rho = rho,
                boundary = (rho <= -1 / (p - 1) + 1e-4 || rho >= 1 - 1e-4 || min(v) >= 1e9))
  }

  names(out$mu) <- names(out$sigma) <- colnames(x)
  dimnames(out$R) <- list(colnames(x), colnames(x))
  out$objective <- min(v)
  out$all.objectives <- v
  out$spread <- diff(range(v))
  out$converged <- all(vapply(fits, `[[`, numeric(1), "convergence") == 0)
  out$residuals <- if (out$boundary) NA else
    bc_residuals(x, out, beta, equi.unknown = (hypothesis == "equi.unknown"))
  out$root.ok <- !out$boundary && out$spread <= tol * max(1, abs(out$objective))
  out$beta <- beta
  out$hypothesis <- hypothesis
  class(out) <- "bcfit"
  out
}

#' @export
print.bcfit <- function(x, digits = 4, ...) {
  cat("Restricted minimum density power divergence estimators, beta =",
      format(x$beta), "\n")
  cat("Null hypothesis,", bc_hyp_label(x$hypothesis), "\n\n")
  print(rbind(mu = x$mu, sigma = x$sigma), digits = digits)
  if (x$hypothesis == "equi.unknown")
    cat("\ncommon correlation coefficient", format(x$rho, digits = digits), "\n")
  cat("\nobjective function", format(x$objective, digits = digits),
      "  spread over the starts", format(x$spread, digits = 2), "\n")
  if (!x$root.ok)
    cat("The root of the estimating equations is not identified;",
        "the starts reach different solutions or the boundary.\n")
  invisible(x)
}
