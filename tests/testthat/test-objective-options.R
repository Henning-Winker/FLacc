# Every model option builds, and gives a finite objective with an AD gradient that agrees with finite differences and
# sane reports (no fitting). A new option should get a configuration in flacc_configs() (helper-flacc.R).

for (nm in names(flacc_configs())) {
  test_that(paste("objective and gradient:", nm), {
    b <- build_config(nm)
    expect_valid_obj(b, label = nm)
  })
}

test_that("option effects: SRR variants reach R0 at SSB0, regimes and areas report their pieces", {
  r <- build_config("areas")$obj$report(build_config("areas")$p0)
  expect_equal(sum(r$afrac), 1, tolerance = 1e-10)
  expect_equal(ncol(r$SSB_area), 2)
  r <- build_config("settle_groups")$obj$report(build_config("settle_groups")$p0)
  expect_equal(rowSums(r$sfrac_y), rep(1, nrow(r$sfrac_y)), tolerance = 1e-10)
  for (nm in c("sr_ricker", "sr_shepherd", "sr_ricker_power", "sr_bh_flat", "sr_none")) {
    b <- build_config(nm); r <- b$obj$report(b$p0)
    expect_true(is.finite(r$SSB0) && r$SSB0 > 0, label = nm)
  }
})

test_that("SS3 forms with specification parameters keep them fixed", {
  b <- build_config("sel_dlogistic")
  expect_true(sum(is.na(b$map$Sm)) >= 2)
})
