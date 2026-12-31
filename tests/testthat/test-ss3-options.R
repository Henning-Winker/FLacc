test_that("stock-recruitment curves: R0 at SSB0 and equilibrium recruitment on the curve", {
  R0 <- 1000; S0 <- 5000; spr0 <- S0 / R0
  cases <- list(bevholt = list(h = 0.7), bh_flat = list(h = 0.7), ricker = list(h = 1.5), none = list(h = 0.7),
                shepherd = list(h = 0.7, pars = list(c = 1.5)), ricker_power = list(h = 0.7, pars = list(gamma = 1.3)))
  for (sr in names(cases)) {
    cs <- cases[[sr]]; pr <- cs$pars %||% list()
    expect_equal(FLacc:::sr_curve(S0, R0, S0, sr, cs$h, pr), R0, tolerance = if (sr == "ricker_power") 2e-3 else 1e-6, info = sr)   # SS3 floors 1 - x at 0.001
    for (r in c(0.3, 0.6, 0.9)) {                      # SPR: R = f(R x sbpr)
      sbpr <- r * spr0; R <- FLacc:::eq_recruit(sbpr, sr, R0, S0, cs$h, NA, pars = pr)
      expect_equal(FLacc:::sr_curve(R * sbpr, R0, S0, sr, cs$h, pr), R, tolerance = 1e-5, info = paste(sr, r))
    }
  }
  # Shepherd with c = 1 is the Beverton-Holt
  expect_equal(FLacc:::sr_curve(1500, R0, S0, "shepherd", 0.7, list(c = 1)), FLacc:::sr_curve(1500, R0, S0, "bevholt", 0.7), tolerance = 1e-8)
})

test_that("SS3 selectivity patterns 25/26, 9/19, 22, 11 and 14", {
  L <- seq(10, 80, 2); a <- 0:15
  s25 <- sel_flacc(L, "ss3_explogistic", list(asc_rate = 0.2, peak_frac = 0.4, desc_rate = 0.05))
  expect_equal(max(s25), 1, tolerance = 1e-3); expect_true(s25[1] < 0.2)
  s19 <- sel_flacc(a, "ss3_dlogistic_age", list(asc_infl = 3, asc_slope = 2, desc_infl = 9, desc_slope = 1, first = 1, offset = 0))
  expect_equal(max(s19), 1, tolerance = 1e-3); expect_lt(s19[1], 1e-4)
  s22 <- sel_flacc(L, "ss3_dnormal_plateau", list(peak1 = 35, peak2 = -1, ascend_se = 4, descend_se = 5))
  expect_equal(s22[L == 40], 1, tolerance = 1e-3); expect_lt(s22[1], 0.01)
  s11 <- sel_flacc(a, "ss3_range_age", list(first = 2, last = 6))
  expect_equal(s11[a %in% 2:6], rep(1, 5), tolerance = 1e-6); expect_lt(max(s11[!a %in% 2:6]), 1e-6)
  s14 <- sel_flacc(a, "ss3_revise_age", as.list(stats::setNames(c(-5, 0, rep(5, 14)), paste0("P", 1:16))))
  expect_equal(max(s14), 1 / (1 + exp(-9)), tolerance = 1e-3)
})
