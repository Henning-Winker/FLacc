test_that("timing nodes", {
  ct <- flacc_timing("continuous")
  expect_equal(sum(ct$w), 1); expect_length(ct$tau, 12)
  pt <- flacc_timing(0.25)
  expect_equal(pt$tau, 0.25); expect_equal(pt$w, 1)
  wt <- flacc_timing(c(rep(0, 6), rep(1, 6)))
  expect_equal(sum(wt$w[1:6]), 0)
})

test_that("growth groups keep the total CV of Linf", {
  g <- flacc_gtg(13, 3, 0.1, grid = "equal")
  expect_equal(sum(g$w), 1)
  expect_equal(sqrt(sum(g$w * (g$cv_between * g$z)^2) + g$cv_res^2), 0.1, tolerance = 1e-10)
  expect_equal(flacc_gtg(1)$cv_res, 0.1)
})

test_that("Gauss-Hermite growth-type groups: weights sum to 1, mean 0, unit variance of the grid", {
  for (n in c(3, 5, 7)) {
    g <- flacc_gtg(n, 3, 0.1, grid = "gh")
    expect_equal(sum(g$w), 1, tolerance = 1e-10)
    expect_equal(sum(g$w * g$z), 0, tolerance = 1e-10)
    expect_equal(sum(g$w * g$z^2), 1, tolerance = 1e-8)
    expect_equal(sum(g$w * g$z^4), 3, tolerance = 1e-8)      # exact up to degree 2n - 1
  }
  expect_equal(flacc_gtg(1, 3, 0.1, grid = "gh")$n, 1L)
})

test_that("settlement shares: settings defaults", {
  st <- flacc_settings()
  expect_false(isTRUE(st$settle_est)); expect_null(st$settle_dev)
})
