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

test_that("time-varying selectivity of FLicc forms: blocks hold steps, additive deviations last one year", {
  em <- readRDS(system.file("extdata", "emperor.rds", package = "FLacc")); d <- do.call(flacc_data, em$inputs)
  j <- match("gillnet", d$gears)
  mode_y <- function(r) sapply(r$sel_y[[j]], which.max)   # length bin of the mode
  b <- fit_flacc(d, settings = list(ngtg = 1, sel_tv = list(gillnet = list(mode = tv_block(c(2010, 2018), se = 10)))), build_only = TRUE)
  p <- b$p0; i <- which(names(p) == "sel_dev"); expect_length(i, 2); p[i] <- c(0.5, -0.3)
  m <- stats::setNames(mode_y(b$obj$report(p)), d$years)
  expect_true(m["2009"] < m["2010"] && m["2010"] == m["2017"] && m["2018"] < m["2017"] && m["2018"] == m["2025"])
  b2 <- fit_flacc(d, settings = list(ngtg = 1, sel_tv = list(gillnet = list(mode = tv_rw(2015:2020, se = 1, additive = TRUE, after = "base")))),
                  build_only = TRUE)
  p2 <- b2$p0; i2 <- which(names(p2) == "sel_dev"); p2[i2] <- c(0, 0, 4, 0, 0, 0)
  m2 <- stats::setNames(mode_y(b2$obj$report(p2)), d$years)
  expect_true(m2["2017"] > m2["2016"] && m2["2018"] == m2["2016"] && m2["2021"] == m2["2014"])
})
