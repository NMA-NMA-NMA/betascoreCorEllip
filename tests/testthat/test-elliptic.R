test_that("bcelliptic reproduces the normal case and the values of the paper", {
  for (b in c(0, 0.1, 0.3)) {
    v <- bcelliptic(b, 4, "normal")
    expect_equal(unname(v["tau"]), 1, tolerance = 1e-6)
    expect_equal(unname(v["c"]), 1, tolerance = 1e-6)
    expect_equal(unname(v["sigma1"]), (1 + b)^8 / (1 + 2 * b)^4, tolerance = 1e-6)
  }
  # values computed independently (numerical integration in Python)
  v5 <- bcelliptic(0.3, 3, "t", df = 5)
  expect_equal(unname(v5[c("tau", "sigma1.ratio")]), c(0.9223, 1.1863), tolerance = 1e-3)
  v8 <- bcelliptic(0.3, 3, "t", df = 8)
  expect_equal(unname(v8[c("tau", "sigma1.ratio")]), c(0.9541, 1.1140), tolerance = 1e-3)
  expect_equal(unname(bcelliptic(0.1, 7, "t", df = 5)["tau"]), 0.9812, tolerance = 1e-3)
  # beta = 0: both scalars equal 1 + kappa
  expect_equal(unname(bcelliptic(0, 3, "t", df = 5)[c("sigma1", "tau")]), c(3, 3), tolerance = 1e-4)
  pe <- bcelliptic(0, 4, "powerexp", shape = 2)
  expect_equal(unname(pe["tau"]), unname(pe["sigma1"]), tolerance = 1e-6)
  expect_equal(unname(pe["tau"]), 0.8488, tolerance = 1e-3)
  expect_error(bcelliptic(0, 3, "t", df = 4), "df > 4")
})

test_that("bctau is close to one under normality and the correction is applied", {
  set.seed(30)
  x <- bcsample(3000, equimatrix(3, 0.4))
  f <- bcfit(x, "equi.unknown", beta = 0.2)
  expect_equal(as.numeric(bctau(x, f)), 1, tolerance = 0.1)
  expect_equal(as.numeric(bctau(x, f, "radial")), 1, tolerance = 0.1)
  expect_true(attr(bctau(x, f), "n.beta") < 3000)
  set.seed(31)
  y <- bcsample(150, equimatrix(4, 0.3), scheme = "t5")
  t0 <- bctest(y, "equi.unknown", beta = 0.1, classical = FALSE)
  t1 <- bctest(y, "equi.unknown", beta = 0.1, correction = "tau", classical = FALSE)
  expect_true(is.na(t0$tau))
  expect_equal(unname(t1$statistic), t1$statistic.uncorrected / t1$tau)
  expect_equal(t1$statistic.uncorrected, unname(t0$statistic))
  pth <- bcpath(y, "equi.unknown", beta = c(0, 0.1), correction = "tau")
  expect_true(all(is.finite(pth$tau)))
  expect_output(print(pth), "corrected for elliptical")
})

test_that("bckendall and its presence in bcclassical", {
  set.seed(32)
  x <- bcsample(100, equimatrix(4, 0.5))
  k <- bckendall(x)
  expect_equal(k$df, 5)
  expect_true(k$p.value >= 0 && k$p.value <= 1)
  expect_true("Kendall" %in% bcclassical(x, "equi.unknown")$test)
  expect_error(bckendall(x[, 1:2]), "three")
})

# The estimators of tau and of the ratio of the constants of Tyler are functions
# of the data and of the fit. If the variables are shifted and rescaled and the
# fit is transformed accordingly (the restricted estimators are equivariant),
# the estimates must not change. This checks the standardization exactly; the
# fits computed from scratch for the two sets of data differ only by the
# tolerance of the optimizer (relative differences of order 1e-3).
test_that("the correction does not depend on the units of the variables", {
  set.seed(33)
  x <- bcsample(150, equimatrix(4, 0.4), scheme = "t5")
  a <- c(10, -3, 0, 100); d <- c(1, 10, 0.01, 1000)
  y <- sweep(sweep(x, 2, a, "+"), 2, d, "*")
  for (h in c("equi.unknown", "independence")) {
    fx <- bcfit(x, h, beta = 0.2)
    fy <- fx
    fy$mu <- (fx$mu + a) * d
    fy$sigma <- fx$sigma * d
    expect_equal(as.numeric(bctau(y, fy)), as.numeric(bctau(x, fx)), tolerance = 1e-10)
    expect_equal(as.numeric(bctau(y, fy, "radial")), as.numeric(bctau(x, fx, "radial")), tolerance = 1e-10)
    expect_equal(bcsigma1(y, fy), bcsigma1(x, fx), tolerance = 1e-10)
    # fit computed from scratch, up to the tolerance of the optimizer
    fz <- bcfit(y, h, beta = 0.2)
    expect_equal(as.numeric(bctau(y, fz)), as.numeric(bctau(x, fx)), tolerance = 1e-2)
  }
})

test_that("bcsigma1 is close to one under normality and is used by correction = 'sigma1'", {
  set.seed(34)
  x <- bcsample(3000, equimatrix(3, 0.4))
  f <- bcfit(x, "equi.unknown", beta = 0.2)
  expect_equal(bcsigma1(x, f), 1, tolerance = 0.1)
  t2 <- bctest(x, "equi.unknown", beta = 0.2, correction = "sigma1", classical = FALSE)
  expect_equal(unname(t2$statistic), t2$statistic.uncorrected / t2$tau)
  expect_output(print(t2), "sigma1")
})
