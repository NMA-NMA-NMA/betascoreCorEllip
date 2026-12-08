# Closed forms of the paper against the trace form of the test-statistic.
# The closed forms use the estimating equations, so the fits are computed with
# a tight tolerance of the optimizer.

test_that("equicorrelation with a fixed coefficient, product form", {
  set.seed(10)
  p <- 4; n <- 200; beta <- 0.2; rho0 <- 0.4
  x <- bcsample(n, equimatrix(p, rho0), sigma = c(1, 2, 0.5, 3))
  tt <- bctest(x, "equi.fixed", beta = beta, rho0 = rho0, classical = FALSE,
               reltol = 1e-15, maxit = 5000)
  a <- betascoreCorEllip:::bc_pieces(x, tt$fit$mu, tt$fit$sigma, tt$fit$R, beta)
  Rt <- a$Rt; pr <- 0
  for (i in 1:(p - 1)) for (j in (i + 1):p)
    pr <- pr + (Rt[i, j] - Rt[i, i] + 1 - rho0) * (Rt[i, j] - Rt[j, j] + 1 - rho0)
  closed <- 2 * n * a$k0^2 / a$k1 / (1 - rho0)^2 * pr
  expect_equal(unname(tt$statistic), closed, tolerance = 1e-6)
})

test_that("complete uncorrelatedness, sum of squares form", {
  set.seed(11)
  p <- 4; n <- 200; beta <- 0.2
  x <- bcsample(n, diag(p), sigma = c(1, 2, 0.5, 3))
  tt <- bctest(x, "independence", beta = beta, classical = FALSE,
               reltol = 1e-15, maxit = 5000)
  a <- betascoreCorEllip:::bc_pieces(x, tt$fit$mu, tt$fit$sigma, tt$fit$R, beta)
  closed <- 2 * n * a$k0^2 / a$k1 * sum(a$Rt[lower.tri(a$Rt)]^2)
  expect_equal(unname(tt$statistic), closed, tolerance = 1e-6)
})

test_that("the restricted estimators solve the estimating equations", {
  set.seed(12)
  x <- bcsample(200, equimatrix(4, 0.5), sigma = c(1, 2, 0.5, 3))
  for (b in c(0, 0.2)) {
    f1 <- bcfit(x, "equi.fixed", beta = b, rho0 = 0.5)
    f2 <- bcfit(x, "equi.unknown", beta = b)
    expect_lt(max(f1$residuals), 1e-3)
    expect_lt(max(f2$residuals), 1e-3)
    expect_true(f1$root.ok)
    expect_true(f2$root.ok)
  }
})

test_that("Jennrich's statistic is half the quadratic form of the adjusted matrix", {
  set.seed(13)
  R0 <- matrix(c(1, .5, .2, .5, 1, -.3, .2, -.3, 1), 3)
  x <- bcsample(300, R0)
  M <- cor(x) - R0
  cl <- bcclassical(x, "specified", R0 = R0)
  expect_equal(cl$statistic[cl$test == "Jennrich"],
               300 / 2 * betascoreCorEllip:::bc_quad_star(M, R0), tolerance = 1e-10)
})

test_that("asymptotic relative efficiency, table of the paper", {
  tab <- bcare(c(0.05, 0.1, 0.2, 0.3, 0.5), p = c(2, 3, 5, 10, 20))
  expect_equal(round(tab["beta=0.1", ], 3),
               c("p=2" = 0.975, "p=3" = 0.971, "p=5" = 0.963, "p=10" = 0.944, "p=20" = 0.905))
  expect_equal(round(tab["beta=0.5", ], 3),
               c("p=2" = 0.702, "p=3" = 0.662, "p=5" = 0.589, "p=10" = 0.438, "p=20" = 0.243))
  expect_equal(round(bcare(0.1, 7)[1, 1], 3), 0.955)
  expect_equal(unname(bcare(0, 5)[1, 1]), 1)
  b95 <- bcare(p = 3, level = 0.95)
  expect_equal(unname(bcare(b95, 3)[1, 1]), 0.95, tolerance = 1e-8)
})

test_that("analytic gradient of the objective function", {
  set.seed(14)
  p <- 4
  x <- bcsample(50, equimatrix(p, 0.4), sigma = c(1, 2, 0.5, 3), mu = rep(1, p))
  mu <- c(0.9, 1.1, 1, 1.2); s <- c(1.1, 1.8, 0.6, 2.7); r <- 0.35
  E <- matrix(1, p, p) - diag(p)
  for (b in c(0, 0.2)) {
    f <- function(th) betascoreCorEllip:::bc_objective(x, th[1:p], exp(th[(p + 1):(2 * p)]),
                                                  equimatrix(p, th[2 * p + 1]), b)
    th <- c(mu, log(s), r); h <- 1e-6
    num <- sapply(seq_along(th), function(k) {
      e <- replace(numeric(length(th)), k, h)
      (f(th + e) - f(th - e)) / (2 * h)
    })
    an <- betascoreCorEllip:::bc_gradient(x, mu, s, equimatrix(p, r), b, E)
    expect_equal(an, num, tolerance = 1e-6)
  }
})
