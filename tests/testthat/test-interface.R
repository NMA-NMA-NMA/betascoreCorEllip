test_that("bctest returns an htest object with the classical tests", {
  set.seed(20)
  x <- bcsample(100, diag(3))
  tt <- bctest(x, "independence", beta = 0.2)
  expect_s3_class(tt, "htest")
  expect_s3_class(tt$fit, "bcfit")
  expect_equal(unname(tt$parameter), 3)
  expect_true(all(c("Rao (beta = 0)", "LRT", "Bartlett", "Spearman") %in% tt$classical$test))
  expect_output(print(tt), "Classical tests")
})

test_that("beta = 0 gives the classical Rao's score test", {
  set.seed(21)
  x <- bcsample(100, equimatrix(4, 0.3))
  tt <- bctest(x, "equi.unknown", beta = 0)
  expect_equal(unname(tt$statistic),
               tt$classical$statistic[tt$classical$test == "Rao (beta = 0)"])
  expect_equal(unname(tt$parameter), 5)
  expect_true("Lawley" %in% tt$classical$test)
})

test_that("degrees of freedom and argument checks", {
  set.seed(22)
  x <- bcsample(60, diag(5))
  expect_equal(unname(bctest(x, "equi.unknown", 0.1, classical = FALSE)$parameter), 9)
  expect_equal(unname(bctest(x, "equi.fixed", 0.1, rho0 = 0.2, classical = FALSE)$parameter), 10)
  expect_error(bctest(x, "specified"), "R0")
  expect_error(bctest(x, "equi.fixed"), "rho0")
  expect_error(bctest(x, "equi.fixed", rho0 = -0.5), "rho0")
  expect_error(bctest(x[, 1:2], "equi.unknown"), "three")
})

test_that("bcpath and bcsample", {
  set.seed(23)
  x <- bcsample(80, diag(3), scheme = "cont.shift", eps = 0.1, kappa = 5)
  pth <- bcpath(x, "independence", beta = c(0, 0.2))
  expect_s3_class(pth, "bcpath")
  expect_equal(nrow(pth), 2)
  expect_equal(attr(pth, "df"), 3)
  expect_output(print(pth), "degrees of freedom")
  expect_equal(dim(bcsample(10, diag(4), scheme = "t5")), c(10, 4))
})
