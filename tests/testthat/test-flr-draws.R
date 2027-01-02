# iterations of the FLR exports: the same parameter draw in every object and slot
draws_fit <- function(...) {
  ex <- readRDS(system.file("extdata", "emperor.rds", package = "FLacc"))
  suppressWarnings(fit_flacc(do.call(flacc_data, ex$inputs), settings = flacc_settings(ngtg = 1, ...), se = TRUE))
}

test_that("flacc2FLStockR(), flacc_sr() and flacc2flr() give the same draws (Beverton-Holt, M by draw)", {
  skip_on_cran()
  skip_if_not_installed("FLCore")
  fit <- draws_fit(M_lorenzen = list(est_c = TRUE, c.sd = 0.2))
  stk <- flacc2FLStockR(fit, nsim = 4, seed = 3); sr <- flacc_sr(fit, nsim = 4, seed = 3); om <- flacc2flr(fit, nsim = 4, seed = 3)
  # the draws differ from each other, also in M
  expect_gt(stats::sd(c(FLCore::refpts(stk)["R0"])), 0)
  expect_gt(stats::sd(c(FLCore::m(om$stock)[1, 1])), 0)
  # sr slot: the curve of flacc_sr() and flacc2flr(), and the B0 and R0 of refpts, by iteration
  p <- FLCore::params(stk@sr)
  expect_identical(dimnames(p)$params, c("a", "b"))
  for (x in c("a", "b")) expect_equal(c(p[x]), c(FLCore::params(om$sr)[x]), tolerance = 1e-10)
  q <- FLCore::params(sr); B0 <- c(FLCore::refpts(stk)["B0"])
  expect_equal(c(q["v"]), B0, tolerance = 1e-10)
  expect_equal(c(p["a"]) * B0 / (c(p["b"]) + B0), c(FLCore::refpts(stk)["R0"]), tolerance = 1e-10)
  expect_equal(c(p["a"]) * 0.2 * B0 / (c(p["b"]) + 0.2 * B0), c(q["s"]) * c(q["R0"]), tolerance = 1e-10)
  # reference points of the same draws (flacc2flr() finds Fmsy on a grid)
  expect_equal(c(om$refpts["Fmsy"]), c(FLCore::refpts(stk)["Fmsy_apical"]), tolerance = 0.01)
  # ssb() works by iteration and agrees with the FLSR
  expect_equal(c(FLCore::ssb(stk)), c(FLCore::ssb(sr)), tolerance = 1e-10)
  # flacc2flr(): numbers, F, M and catch of the same draws
  for (f in c("stock.n", "harvest", "m", "catch.n", "discards.n"))
    expect_equal(c(methods::slot(om$stock, f)), c(methods::slot(stk, f)), tolerance = 1e-8, info = f)
  # survival within every iteration: n(a+1, y+1) = n(a, y) exp(-harvest - m), plus group apart
  n <- FLCore::stock.n(om$stock)@.Data; z <- (FLCore::harvest(om$stock) + FLCore::m(om$stock))@.Data
  na <- dim(n)[1]; ny <- dim(n)[2]; a <- seq_len(na - 2)
  expect_equal(c(n[a + 1, -1, , , , ]), c((n * exp(-z))[a, -ny, , , , ]), tolerance = 1e-8)
})

test_that("flacc2FLStockR() and flacc2flr() have the hockey stick of each draw", {
  skip_on_cran()
  skip_if_not_installed("FLCore")
  fit <- draws_fit(sr = "hockey")
  p <- FLCore::params(flacc2FLStockR(fit, nsim = 3)@sr); q <- FLCore::params(flacc_sr(fit, nsim = 3))
  expect_identical(dimnames(p)$params, c("a", "b"))
  om <- flacc2flr(fit, nsim = 3); o <- FLCore::params(om$sr)
  expect_identical(FLCore::SRModelName(FLCore::model(om$sr)), "segreg")
  for (x in c("a", "b")) {
    expect_equal(c(p[x]), c(q[x]), tolerance = 1e-10)
    expect_equal(c(o[x]), c(q[x]), tolerance = 1e-10)
  }
})

test_that("flacc2flr() gives no FLSR, with a warning, for a curve without an FLCore model", {
  skip_on_cran()
  skip_if_not_installed("FLCore")
  fit <- draws_fit(sr = "bh_flat")
  expect_warning(om <- flacc2flr(fit), "not available as FLSR")
  expect_null(om$sr)
  expect_s4_class(om$stock, "FLStock")
})

test_that("FLBRP(stk) runs by iteration and reproduces FLacc's reference points (one growth group)", {
  skip_on_cran()
  skip_if_not_installed("FLCore"); skip_if_not_installed("FLBRP")
  fit <- draws_fit()
  stk <- flacc2FLStockR(fit, nsim = 3)
  rp <- FLCore::refpts(FLBRP::brp(FLBRP::FLBRP(stk)))
  expect_equal(c(rp["virgin", "ssb"]), c(FLCore::refpts(stk)["B0"]), tolerance = 1e-3)
  expect_equal(c(rp["msy", "harvest"]), c(FLCore::refpts(stk)["Ftgt"]), tolerance = 0.02)
})

test_that("Ricker curves (rickerSV and SS3's form) go to FLR as FLCore ricker", {
  skip_on_cran()
  skip_if_not_installed("FLCore")
  fit <- draws_fit(sr = "rickerSV")
  om <- flacc2flr(fit)
  expect_identical(FLCore::SRModelName(FLCore::model(om$sr)), "ricker")
  p <- FLCore::params(om$sr); S0 <- fit$report$SSB0; R0 <- fit$report$R0; h <- fit$report$h
  # R(SSB0) = R0 and R(0.2 SSB0) = h R0
  rk <- function(S) c(p["a"]) * S * exp(-c(p["b"]) * S)
  expect_equal(rk(S0)[1], R0, tolerance = 1e-8)
  expect_equal(rk(0.2 * S0)[1] / R0, h, tolerance = 1e-8)
  expect_identical(FLCore::SRModelName(FLCore::model(flacc_sr(fit))), "rickerSV")
})
