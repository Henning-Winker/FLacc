test_that("timing nodes", {
  ct <- flacc_timing("continuous")
  expect_equal(sum(ct$w), 1); expect_length(ct$tau, 12)
  pt <- flacc_timing(0.25)
  expect_equal(pt$tau, 0.25); expect_equal(pt$w, 1)
  wt <- flacc_timing(c(rep(0, 6), rep(1, 6)))
  expect_equal(sum(wt$w[1:6]), 0)
})

test_that("growth groups keep the total CV of Linf", {
  g <- flacc_gtg(13, 3, 0.1)
  expect_equal(sum(g$w), 1)
  expect_equal(sqrt(sum(g$w * (g$cv_between * g$z)^2) + g$cv_res^2), 0.1, tolerance = 1e-10)
  expect_equal(flacc_gtg(1)$cv_res, 0.1)
})
