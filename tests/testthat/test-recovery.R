# Self-consistency (slow): data made from the model's own expectations at its start values are fitted back from those
# values. The truth must be the optimum (the objective cannot fall below it by more than rounding) and the fit must
# stay there. A failure means the model and its likelihood disagree (e.g. the expectations reported differ from those
# fitted) or the optimiser leaves the optimum. The F method is fixed by fleet as in the first build ("auto" chooses
# the parameter fleets from the catches, which change slightly with the perfect data).

# (perfect_data() covers catches, unsexed compositions and indices; sexed compositions and age-length samples are
# covered by the objective and golden tests)
for (nm in c("base", "F_parameter", "seasons", "areas")) {
  test_that(paste("perfect data are fitted back:", nm), {
    slow()
    cf <- flacc_configs()[[nm]]; d <- cf$data()
    st <- utils::modifyList(list(ngtg = 1, sdi.est = FALSE), cf$settings)   # extra index SD fixed: perfect indices would shrink it
    b <- build(d, st); d2 <- perfect_data(b, d)
    st$F_method <- stats::setNames(ifelse(b$setup$hybrid, "hybrid", "parameter"), d$fleets)
    pl <- b$obj$env$parList(b$p0); r0 <- b$obj$report(b$p0)
    b2 <- build(d2, st, start = pl); f_true <- b2$obj$fn(b2$p0)
    f <- suppressWarnings(suppressMessages(fit_flacc(d2, settings = st, start = pl, se = FALSE)))
    expect_gt(f$opt$objective, f_true - 0.5)
    expect_equal(f$report$SSB0, r0$SSB0, tolerance = 0.01)
    expect_equal(as.numeric(f$report$SSB / r0$SSB), rep(1, length(r0$SSB)), tolerance = 0.01)
  })
}
