test_that("packed selectivity (AD path) equals FLicc's length-scale formulas", {
  L <- seq(5, 90, by = 2) + 1; Linf <- 71.4
  pp <- list(logistic = list(SL50 = 40, SL95 = 55), dsnormal = list(mode = 30, lsd = 6, rsd = 25),
             normal = list(mode = 37, sd = 11),
             binormal = list(mode1 = 20, sd1 = 4, mode2 = 50, sd2 = 8, h = 0.7),
             bidsnormal = list(mode1 = 20, sd1 = 4, mode2 = 50, lsd2 = 6, rsd2 = 1000, h = 0.7))
  for (f in names(pp)) {
    a <- sel_packed(L, f, sel_pack(f, pp[[f]], Linf), Linf)
    b <- sel_flacc(L, f, pp[[f]])
    tol <- if (f %in% c("binormal", "bidsnormal")) 0.01 else 1e-6   # soft maximum of the two-mode curves
    expect_lt(max(abs(a - b)), tol, label = f)
  }
})

test_that("pack and unpack are inverse", {
  p <- list(mode1 = 20, sd1 = 4, mode2 = 50, lsd2 = 6, rsd2 = 30, h = 0.7)
  u <- sel_unpack("bidsnormal", sel_pack("bidsnormal", p, 70), 70)
  expect_equal(unlist(u), unlist(p), tolerance = 1e-10)
})
