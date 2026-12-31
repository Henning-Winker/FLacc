# Outputs of a fit (slow; one small fit shared by all): reference points, spatial and fleet reference points,
# forecasts, status, FLR objects, the SS3-style report for ss3diags2, and the plots.

test_that("fit converges and reports", {
  slow()
  f <- tiny_fit()
  expect_s3_class(f, "flacc_fit")
  expect_lt(f$maxgrad, 0.01)
  expect_true(isTRUE(f$sdrep$pdHess))
})

test_that("reference points are consistent", {
  slow()
  f <- tiny_fit(); rp <- flacc_refpts(f)
  expect_true(all(is.finite(rp[c("Fmsy", "MSY", "SSBmsy", "SSB0", "F0.1")])))
  expect_equal(rp[["SSBmsy"]] / rp[["SSB0"]], rp[["SSBmsy_SSB0"]], tolerance = 1e-8)
  pb <- flacc_prbrp(f, Fseq = c(0.9, 1, 1.1) * rp[["Fmsy"]])
  Req <- FLacc:::eq_recruit(pb$SBPR, "bevholt", f$report$R0, f$report$SSB0, rp[["h"]], NA)
  expect_true(Req[2] * pb$YPR[2] >= max(Req[c(1, 3)] * pb$YPR[c(1, 3)]) - 1e-8)   # MSY is the maximum
  ra <- flacc_refpts_area(f, by = "fleet")
  expect_equal(ra$global[["MSY"]], rp[["MSY"]], tolerance = 1e-6)
  expect_gte(ra$msy[["premium"]], -1e-6)
  expect_true(all(is.finite(flacc_refpts_h(f, h = c(0.6, 0.8))$Fmsy)))
})

test_that("forecasts and status", {
  slow()
  f <- tiny_fit()
  pj <- suppressWarnings(flacc_project(f, fmsy = c(0, 1), nyears = 3, ndraws = 20))
  tb <- flacc_fwdtable(pj)
  expect_equal(nrow(tb), 2)
  expect_true(all(is.finite(unlist(tb[, sapply(tb, is.numeric)]))))
  st <- flacc_status(f)
  expect_true(is.data.frame(st) || is.list(st))
})

test_that("FLR objects and the SS3-style report", {
  slow(); skip_if_not_installed("FLCore")
  f <- tiny_fit()
  fl <- flacc_flr(f, what = c("stock", "indices", "sr"))
  expect_s4_class(fl$stock, "FLStock")
  expect_equal(as.numeric(FLCore::ssb(fl$stock)), as.numeric(f$report$SSB), tolerance = 1e-6)
  rp <- flacc2ss3rep(f)
  expect_true(all(c("timeseries", "cpue", "lendbase") %in% names(rp)))
})

test_that("plots build", {
  slow()
  f <- tiny_fit()
  for (p in list(plot(f), plot_index_flacc(f), plot_len_flacc(f), plot_sel_flacc(f), plot_kobe_flacc(f), plot_trj_flacc(f)))
    expect_silent(suppressMessages(ggplot2::ggplot_build(if (inherits(p, "ggplot")) p else p[[1]])))
})
