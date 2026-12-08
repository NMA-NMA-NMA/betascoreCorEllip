# Values of the application of the paper (table tbl-hept)

test_that("heptathlon data reproduce the paper", {
  skip_if_not_installed("HSAUR2")
  skip_on_cran()
  data("heptathlon", package = "HSAUR2", envir = environment())
  X <- as.matrix(heptathlon[, 1:7])
  run <- c("hurdles", "run200m", "run800m")
  X[, run] <- -X[, run]
  out <- which.min(heptathlon$score)
  st <- function(x, b) unname(bctest(x, "equi.unknown", beta = b, classical = FALSE)$statistic)
  expect_equal(st(X, 0), 82.40, tolerance = 1e-3)
  expect_equal(st(X[-out, ], 0), 47.51, tolerance = 1e-3)
  expect_equal(st(X, 0.1), 47.72, tolerance = 1e-3)
  expect_equal(st(X[-out, ], 0.1), 49.76, tolerance = 1e-3)
})

# Values of the elliptical paper (Martin and Marin, table of the heptathlon):
# estimates of tau based on cross moments for beta = 0, 0.1, 0.2, and the
# corrected statistic for beta = 0 (82.4 / 2.444 = 33.7)
test_that("heptathlon data reproduce the correction of the elliptical paper", {
  skip_if_not_installed("HSAUR2")
  skip_on_cran()
  data("heptathlon", package = "HSAUR2", envir = environment())
  X <- as.matrix(heptathlon[, 1:7])
  run <- c("hurdles", "run200m", "run800m")
  X[, run] <- -X[, run]
  tt <- function(b) bctest(X, "equi.unknown", beta = b, correction = "tau", classical = FALSE)
  t0 <- tt(0)
  expect_equal(t0$tau, 2.444, tolerance = 2e-3)
  expect_equal(unname(t0$statistic), 33.7, tolerance = 2e-3)
  expect_equal(tt(0.1)$tau, 0.968, tolerance = 5e-3)
  expect_equal(tt(0.2)$tau, 0.943, tolerance = 5e-3)
})
