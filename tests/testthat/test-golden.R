# Golden values: the likelihood components at the start values of every configuration (helper-flacc.R). A change in
# any number shows here; if it is intended, accept it with testthat::snapshot_accept("golden") and say why in the PR.

test_that("likelihood components at the start values are unchanged", {
  vals <- lapply(stats::setNames(nm = names(flacc_configs())), function(nm) nll_components(build_config(nm)))
  expect_snapshot_value(vals, style = "json2", tolerance = 1e-6)
})
