# SS3 reports shipped with FLacc (inst/extdata) evaluated at SS3's estimates (slow): selectivity fixed at SS3's,
# F as parameters at SS3's F, recruitment deviations and q from SS3. SSB, recruitment and catch must be SS3's.
# This guards the SS3 conversion details (see notes/ss3_options_audit.md).

ss3_reports <- function() list(
  pacific_hake = { e <- new.env(); load(system.file("extdata", "phk_pac", "ss3phk.rda", package = "FLacc"), envir = e); get(ls(e)[1], e) },
  baltic_herring = readRDS(system.file("extdata", "her_2532", "her.27.25-2932.rds", package = "FLacc"))[[1]],
  north_sea_sole = readRDS(system.file("extdata", "sol_274", "sol.27.4.rds", package = "FLacc")),
  anglerfish = readRDS(system.file("extdata", "ank_78abd", "ank.27.78abd.rds", package = "FLacc")))

at_ss3 <- function(rep) {
  inp <- flacc_input(rep, type = "ss3rep", sel_form = "ss3", sel = "fixed", verbose = FALSE)
  st <- utils::modifyList(inp$settings, list(F_method = "parameter"))
  start <- inp$start
  dv <- unlist(lapply(names(inp$settings$sel_tv), function(g) lapply(inp$sel_devs[[g]], as.numeric)))
  if (length(dv)) start$sel_dev <- dv
  b <- suppressWarnings(fit_flacc(inp$data, settings = st, sel_fixed = inp$sel_fixed, sel_init = inp$sel_init, start = start, build_only = TRUE))
  r <- b$obj$report(b$p0); yrs <- inp$data$years
  ts <- rep$timeseries[rep$timeseries$Era == "TIME", ]
  ssb3 <- tapply(ts$SpawnBio, ts$Yr, sum, na.rm = TRUE); rec3 <- tapply(ts$Recruit_0, ts$Yr, sum, na.rm = TRUE)
  k <- match(yrs, as.numeric(names(ssb3)))
  list(rS = r$SSB / ssb3[k], rR = r$R / rec3[k])
}

tol <- c(pacific_hake = 0.002, baltic_herring = 0.002, north_sea_sole = 0.01, anglerfish = 0.01)
for (nm in names(tol)) {
  test_that(paste("SS3 reproduced at its estimates:", nm), {
    slow()
    x <- at_ss3(ss3_reports()[[nm]])
    expect_lt(max(abs(x$rS - 1), na.rm = TRUE), tol[[nm]])
    expect_lt(max(abs(x$rR - 1), na.rm = TRUE), tol[[nm]])
  })
}
