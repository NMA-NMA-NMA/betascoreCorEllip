# Internal functions ------------------------------------------------------------

#' Equicorrelation matrix
#'
#' Builds the \eqn{p \times p} correlation matrix with every off-diagonal
#' element equal to \code{rho}, \eqn{(1-\rho)\boldsymbol{I}_p+\rho\boldsymbol{1}_p\boldsymbol{1}_p^{\top}},
#' which is positive definite for \eqn{-1/(p-1)<\rho<1}.
#'
#' @param p Dimension.
#' @param rho Common correlation coefficient.
#' @return A \eqn{p \times p} matrix.
#' @examples
#' equimatrix(3, 0.4)
#' @export
equimatrix <- function(p, rho) (1 - rho) * diag(p) + rho * matrix(1, p, p)

# Hypotheses accepted by the package, in the order of the paper
bc_hypotheses <- c("specified", "equi.fixed", "independence", "equi.unknown")

bc_hyp_label <- function(hypothesis)
  switch(hypothesis,
         specified    = "a specified correlation matrix",
         equi.fixed   = "an equicorrelation with a fixed common coefficient",
         independence = "complete uncorrelatedness",
         equi.unknown = "an equicorrelation with an unknown common coefficient")

# Checks the data and returns a numeric matrix
bc_check_x <- function(x) {
  x <- as.matrix(x)
  if (!is.numeric(x)) stop("'x' must be a numeric matrix or data frame")
  storage.mode(x) <- "double"
  if (anyNA(x)) stop("'x' contains missing values")
  if (ncol(x) < 2L) stop("'x' must have at least two columns")
  if (nrow(x) <= ncol(x)) stop("'x' must have more rows than columns")
  x
}

# Correlation matrix of the null hypothesis, NULL when it is not fixed
bc_null_matrix <- function(hypothesis, p, R0, rho0) {
  if (hypothesis == "specified") {
    if (is.null(R0)) stop("'R0' is needed for the hypothesis \"specified\"")
    R0 <- as.matrix(R0)
    if (!all(dim(R0) == p)) stop("'R0' must be a ", p, " x ", p, " matrix")
    if (max(abs(R0 - t(R0))) > 1e-10 || max(abs(diag(R0) - 1)) > 1e-10)
      stop("'R0' must be a symmetric matrix with unit diagonal")
    if (min(eigen(R0, symmetric = TRUE, only.values = TRUE)$values) <= 0)
      stop("'R0' must be positive definite")
    return(R0)
  }
  if (hypothesis == "equi.fixed") {
    if (is.null(rho0)) stop("'rho0' is needed for the hypothesis \"equi.fixed\"")
    if (rho0 <= -1 / (p - 1) || rho0 >= 1)
      stop("'rho0' must lie in (-1/(p-1), 1)")
    return(equimatrix(p, rho0))
  }
  if (hypothesis == "independence") return(diag(p))
  NULL
}

# Degrees of freedom of the asymptotic chi-square distribution
bc_df <- function(hypothesis, p)
  if (hypothesis == "equi.unknown") (p + 1) * (p - 2) / 2 else p * (p - 1) / 2

# Objective function (eq-Hn) of the paper, up to constants; for beta = 0, minus
# the mean log-likelihood
bc_objective <- function(x, mu, sigma, R, beta) {
  p <- ncol(x)
  z <- sweep(sweep(x, 2, mu), 2, sigma, "/")
  q <- rowSums((z %*% solve(R)) * z)
  ld <- 2 * sum(log(sigma)) + as.numeric(determinant(R, logarithm = TRUE)$modulus)
  if (beta == 0) return(0.5 * ld + 0.5 * mean(q))
  exp(-beta / 2 * ld) * ((1 + beta)^(-p / 2) - (1 + 1 / beta) * mean(exp(-beta * q / 2)))
}

# Weights, constants kappa, weighted correlation matrix R tilde and the
# test-statistic in trace form
bc_pieces <- function(x, mu, sigma, R, beta) {
  n <- nrow(x); p <- ncol(x); Rinv <- solve(R)
  z <- sweep(sweep(x, 2, mu), 2, sigma, "/")
  w <- exp(-beta / 2 * rowSums((z %*% Rinv) * z))
  k0 <- mean(w) - beta * (1 + beta)^(-(p / 2 + 1))
  k1 <- 2 * (2 * beta + 1)^(-p / 2 - 2)
  Rt <- crossprod(z * w, z) / n / k0
  D <- Rinv %*% Rt - diag(p)
  list(w = w, k0 = k0, k1 = k1, Rt = Rt, D = D,
       statistic = n * k0^2 / k1 * sum(D * t(D)))
}

# Adjusted matrix M* and the quadratic form trace((R0^-1 M*)^2)
bc_adjust_star <- function(M, R0, equi = FALSE) {
  p <- ncol(R0); Ri <- solve(R0)
  W <- diag(p) + Ri * R0
  star1 <- function(M) {
    d <- solve(W, diag(Ri %*% M))
    M - diag(d, p) %*% R0 - R0 %*% diag(d, p)
  }
  Ms <- star1(M)
  if (!equi) return(Ms)
  E <- matrix(1, p, p) - diag(p); Es <- star1(E)
  lam <- sum(diag(Ri %*% Ms %*% Ri %*% Es)) / sum(diag(Ri %*% Es %*% Ri %*% Es))
  star1(M - lam * E)
}

bc_quad_star <- function(M, R0, equi = FALSE) {
  A <- solve(R0, bc_adjust_star(M, R0, equi))
  sum(A * t(A))
}

# Consistent starting values, classical and robust
bc_start_values <- function(x) {
  Rk <- sin(pi / 2 * stats::cor(x, method = "kendall"))
  list(classical = list(mu = colMeans(x), sigma = apply(x, 2, stats::sd),
                        R = stats::cor(x)),
       robust    = list(mu = apply(x, 2, stats::median), sigma = apply(x, 2, stats::mad),
                        R = Rk))
}

# Residuals of the estimating equations at a fit; all of them should be of the
# order of the tolerance of the optimizer
bc_residuals <- function(x, fit, beta, equi.unknown = FALSE) {
  a <- bc_pieces(x, fit$mu, fit$sigma, fit$R, beta)
  Rinv <- solve(fit$R)
  res <- c(mu = max(abs(colSums(a$w * sweep(x, 2, fit$mu)))) / nrow(x),
           sigma = max(abs(diag(Rinv %*% a$Rt) - 1)))
  if (equi.unknown) {
    M <- Rinv %*% (a$Rt - fit$R) %*% Rinv
    res <- c(res, rho = abs(sum(M) - sum(diag(M))))
  }
  res
}

# Normal sample with correlation matrix R, standard deviations sigma, means mu
bc_rmvn <- function(n, R, sigma, mu = rep(0, ncol(R))) {
  X <- matrix(stats::rnorm(n * ncol(R)), n) %*% chol(R)
  sweep(sweep(X, 2, sigma, "*"), 2, mu, "+")
}

# Gradient of bc_objective with respect to (mu, log(sigma)) and, when E is
# given, with respect to the common coefficient rho of R = (1 - rho) I + rho E1,
# with E = 1 1' - I the derivative of R with respect to rho
bc_gradient <- function(x, mu, sigma, R, beta, E = NULL) {
  p <- ncol(x); Ri <- solve(R)
  z <- sweep(sweep(x, 2, mu), 2, sigma, "/")
  v <- z %*% Ri
  q <- rowSums(v * z)
  if (beta == 0) {
    g <- c(-colMeans(v) / sigma, 1 - colMeans(z * v))
    if (!is.null(E))
      g <- c(g, 0.5 * sum(Ri * t(E)) - 0.5 * mean(rowSums((v %*% E) * v)))
    return(g)
  }
  ld <- 2 * sum(log(sigma)) + as.numeric(determinant(R, logarithm = TRUE)$modulus)
  cc <- exp(-beta / 2 * ld); b <- 1 + 1 / beta
  w <- exp(-beta * q / 2)
  h <- cc * ((1 + beta)^(-p / 2) - b * mean(w))
  g <- c(-cc * b * beta * colMeans(w * v) / sigma,
         -beta * h - cc * b * beta * colMeans(w * z * v))
  if (!is.null(E)) {
    u <- rowSums((v %*% E) * v)
    g <- c(g, -beta / 2 * sum(Ri * t(E)) * h - cc * b * beta / 2 * mean(w * u))
  }
  g
}
