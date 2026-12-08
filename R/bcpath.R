#' The beta-score test-statistic as a function of the tuning parameter
#'
#' Computes the Rao's \eqn{\beta}-score test-statistic over a grid of values of
#' the tuning parameter, with the root diagnostic of \code{\link{bcfit}} at
#' each value, and returns an object that can be printed and plotted.
#'
#' Looking at the test-statistic along an interval of \code{beta} is the way
#' the method is meant to be used in practice. A steep descent from
#' \code{beta = 0} to small positive values reveals that a few observations
#' drive the classical test, and a decision that holds over the interval is
#' firm. The values of \code{beta} at which the root is not identified are kept
#' in the result, flagged in the column \code{root.ok}, and they are not joined
#' to the curve by the \code{plot} method.
#'
#' @inheritParams bcfit
#' @inheritParams bctest
#' @param beta Numeric vector, the grid of tuning parameters.
#' @param ... Further arguments passed to \code{\link{bcfit}}.
#'
#' @return An object of class \code{c("bcpath", "data.frame")} with one row per
#'   value of \code{beta} and columns \code{beta}, \code{statistic},
#'   \code{p.value}, \code{rho} (the estimated or fixed common coefficient, if
#'   any), \code{tau} (the correction factor, \code{NA} when
#'   \code{correction = "none"}), \code{spread}, \code{boundary} and
#'   \code{root.ok}. The degrees of
#'   freedom and the hypothesis are kept as attributes.
#'
#' @examples
#' set.seed(4)
#' x <- bcsample(80, diag(3), scheme = "cont.shift", eps = 0.05, kappa = 5)
#' pth <- bcpath(x, "independence", beta = seq(0, 0.5, by = 0.1))
#' pth
#' plot(pth)
#' @export
bcpath <- function(x, hypothesis = c("independence", "specified", "equi.fixed",
                                     "equi.unknown"),
                   beta = seq(0, 0.5, by = 0.05), R0 = NULL, rho0 = NULL,
                   correction = c("none", "tau", "tau.radial", "sigma1"), ...) {
  x <- bc_check_x(x)
  hypothesis <- match.arg(hypothesis)
  correction <- match.arg(correction)
  if (any(beta < 0)) stop("'beta' must be non-negative")
  beta <- sort(unique(beta))
  d <- bc_df(hypothesis, ncol(x))
  out <- data.frame(beta = beta, statistic = NA_real_, p.value = NA_real_,
                    rho = NA_real_, tau = NA_real_, spread = NA_real_, boundary = NA,
                    root.ok = FALSE)
  for (i in seq_along(beta)) {
    f <- try(bcfit(x, hypothesis, beta = beta[i], R0 = R0, rho0 = rho0, ...),
             silent = TRUE)
    if (inherits(f, "try-error")) next
    out$rho[i] <- f$rho
    out$spread[i] <- f$spread
    out$boundary[i] <- f$boundary
    out$root.ok[i] <- f$root.ok
    if (!f$boundary) {
      out$statistic[i] <- bc_pieces(x, f$mu, f$sigma, f$R, beta[i])$statistic
      if (correction != "none") {
        out$tau[i] <- bc_correction(x, f, correction)
        out$statistic[i] <- out$statistic[i] / out$tau[i]
      }
      out$p.value[i] <- stats::pchisq(out$statistic[i], d, lower.tail = FALSE)
    }
  }
  attr(out, "df") <- d
  attr(out, "hypothesis") <- hypothesis
  attr(out, "correction") <- correction
  class(out) <- c("bcpath", "data.frame")
  out
}

#' @export
print.bcpath <- function(x, digits = 4, ...) {
  corr <- !is.null(attr(x, "correction")) && attr(x, "correction") != "none"
  cat("Rao's beta-score test of", bc_hyp_label(attr(x, "hypothesis")),
      if (corr) "\ncorrected for elliptical distributions",
      "\ndegrees of freedom", attr(x, "df"), "\n\n")
  cols <- c("beta", "statistic", "p.value", "rho", if (corr) "tau", "root.ok")
  y <- as.data.frame(unclass(x)[cols])
  print(y, digits = digits, row.names = FALSE)
  if (!all(x$root.ok, na.rm = TRUE))
    cat("\nThe rows with root.ok = FALSE should be discarded.\n")
  invisible(x)
}

#' Plot of the beta-score test-statistic against the tuning parameter
#'
#' Draws the test-statistic against \code{beta}, with a horizontal line at the
#' upper \code{alpha} quantile of its asymptotic chi-square distribution. Values
#' of \code{beta} whose root is not identified are left out of the curve and
#' marked with open circles at the bottom of the plot.
#'
#' @param x An object of class \code{"bcpath"}.
#' @param alpha Significance level of the horizontal reference line.
#' @param xlab,ylab,main Axis labels and title.
#' @param ... Further graphical parameters passed to \code{\link[graphics]{plot}}
#'   or \code{\link[graphics]{lines}}.
#' @return The object \code{x}, invisibly.
#' @rdname plot.bcpath
#' @export
plot.bcpath <- function(x, alpha = 0.05, xlab = expression(beta),
                        ylab = "test-statistic", main = NULL, ...) {
  ok <- x$root.ok & !is.na(x$statistic)
  q <- stats::qchisq(1 - alpha, attr(x, "df"))
  yl <- range(c(0, x$statistic[ok], q), na.rm = TRUE)
  graphics::plot(x$beta[ok], x$statistic[ok], type = "b", pch = 16,
                 xlim = range(x$beta), ylim = yl, xlab = xlab, ylab = ylab,
                 main = main, ...)
  graphics::abline(h = q, lty = 3)
  if (any(!ok)) graphics::points(x$beta[!ok], rep(yl[1], sum(!ok)), pch = 1)
  invisible(x)
}

#' @rdname plot.bcpath
#' @export
lines.bcpath <- function(x, ...) {
  ok <- x$root.ok & !is.na(x$statistic)
  graphics::lines(x$beta[ok], x$statistic[ok], type = "b", ...)
  invisible(x)
}
