test_that("FLSR, recruitment deviations, bias ramp and FLIndices are consistent with the fit", {
  skip_on_cran()
  skip_if_not_installed("FLCore")
  ex <- readRDS(system.file("extdata", "emperor.rds", package = "FLacc"))
  d <- do.call(flacc_data, ex$inputs)
  fit <- suppressWarnings(fit_flacc(d, settings = flacc_settings(ngtg = 1, bias_adj = c(1999, 2008, 2022, 2025, 1)), se = TRUE))
  sr <- flacc_sr(fit); stk <- flacc2FLStockR(fit); rd <- flacc_rdevs(fit)
  expect_s4_class(sr, "FLSR")
  expect_equal(c(FLCore::ssb(sr)), c(FLCore::ssb(stk)), tolerance = 1e-10)
  expect_equal(c(FLCore::rec(sr)), c(FLCore::stock.n(stk)[1, ]), tolerance = 1e-10)
  expect_equal(c(FLCore::fitted(sr) * exp(FLCore::residuals(sr))), c(FLCore::rec(sr)), tolerance = 1e-10)
  # the curve's recruitment is predict() of the FLSR (after the first year, which starts from equilibrium)
  expect_equal(c(FLCore::predict(sr, ssb = FLCore::ssb(sr)))[-1], c(FLCore::fitted(sr))[-1], tolerance = 1e-8)
  # SS3 recruitment-table identities: dev = log(pred_rec / bias_adjusted); residual = dev - b sigmaR^2 / 2
  m <- rd[rd$era == "main", ]
  expect_equal(log(m$pred_rec / m$bias_adjusted), m$dev, tolerance = 1e-10)
  sig <- attr(rd, "sigmaR")
  expect_equal(c(FLCore::residuals(sr)), rd$dev - 0.5 * rd$biasadjuster * sig^2, tolerance = 1e-10)
  expect_equal(c(attr(sr, "rdev")), rd$dev, tolerance = 1e-12)
  # bias ramp from the precision of the deviations
  br <- flacc_biasramp(fit)
  expect_length(br$ramp, 5)
  expect_true(all(diff(br$ramp[1:4]) >= 0) && br$ramp[5] > 0 && br$ramp[5] <= 1)
  expect_true(all(br$table$b_est >= 0 & br$table$b_est <= 1))
  # indices
  ix <- flacc2FLIndices(fit)
  expect_s4_class(ix, "FLIndices")
  for (x in ix) {
    expect_true(methods::validObject(x))
    expect_equal(unname(apply(FLCore::sel.pattern(x), 2, max)), rep(1, dim(FLCore::index(x))[2]), tolerance = 1e-12)
    expect_equal(c(attr(x, "index.res")), c(log(FLCore::index(x)) - log(FLCore::index(flacc_index(fit, "exp")[[x@name]])[, dimnames(FLCore::index(x))$year])),
                 tolerance = 1e-8)
  }
})
