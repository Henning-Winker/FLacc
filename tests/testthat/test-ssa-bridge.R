# The retired seasonal-spatial engine (flacc_ssa.R) as a test of the core model: northern shrimp pra.27.3a4a
# (ss3diags2; 4 seasons, 2 areas, protandry, retention and discards). At SS3's estimates the core model must give the
# engine's (and SS3's) unfished SSB and SSB trajectory.

test_that("core model reproduces the seasonal-spatial engine for pra.27.3a4a", {
  skip_on_cran()
  skip_if_not_installed("ss3diags2")
  fl <- system.file("extdata", "pra.27.3a4a", "pra.27.3a4a.rds", package = "ss3diags2")
  skip_if(!nzchar(fl) || !file.exists(fl), "pra.27.3a4a not in ss3diags2")
  d <- ss3rep_to_flacc_ssa(readRDS(fl), verbose = FALSE)
  b <- ssa_to_flacc(d)
  f0 <- suppressWarnings(fit_flacc(b$data, settings = b$settings, sel_init = b$sel_init, start = b$start,
                                   control = list(iter.max = 0, eval.max = 1), newton = 0, se = FALSE))
  r <- f0$obj$report(f0$obj$par)
  pr <- FLacc:::ssa_start(d); o <- FLacc:::ssa_run(d, pr)
  expect_equal(r$SSB0, o$SSB0, tolerance = 1e-6)
  expect_lt(max(abs(r$SSB / o$SSB - 1)), 1e-4)
  expect_lt(max(abs(r$R / o$R - 1)), 1e-4)
  expect_lt(abs(r$SSB0 / d$ss3$SSB0 - 1), 1e-3)
})
