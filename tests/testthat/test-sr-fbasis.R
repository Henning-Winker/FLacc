# FLSRTMB stock-recruitment options and the F reporting basis (SS3 F_report_units)

em_data <- function() { ex <- readRDS(system.file("extdata", "emperor.rds", package = "FLacc")); do.call(flacc_data, ex$inputs) }

test_that("FLSRTMB curve names, and steepness bounds by curve unless given", {
  expect_identical(flacc_settings(sr = "bevholtSV")$sr, "bevholt")
  expect_identical(flacc_settings(sr = "segreg")$sr, "hockey")
  expect_equal(flacc_settings()$h.bounds, c(0.2, 1))
  expect_equal(flacc_settings(sr = "rickerSV")$h.bounds, c(0.2, 20))
  expect_equal(flacc_settings(sr = "ricker")$h.bounds, c(0, log(100) / 0.8))   # SS3's parameter for steepness 0.2-20
  expect_equal(flacc_settings(sr = "rickerSV", h.bounds = c(0.2, 5))$h.bounds, c(0.2, 5))
})

test_that("rickerSV is SS3's Ricker with steepness h = R(0.2 SSB0)/R0 = 0.2 exp(0.8 x parameter)", {
  S0 <- 1000; R0 <- 50; h <- 1.3; S <- c(50, 200, 1000, 2500)
  expect_equal(FLacc:::sr_curve(S, R0, S0, "rickerSV", h), FLacc:::sr_curve(S, R0, S0, "ricker", log(5 * h) / 0.8))
  expect_equal(FLacc:::sr_curve(0.2 * S0, R0, S0, "rickerSV", h) / R0, h)
  # equilibrium recruitment: R = S / SBPR on the curve
  sb <- c(5, 12, 19); Req <- FLacc:::eq_recruit(sb, "rickerSV", R0, S0, h, NA)
  expect_equal(FLacc:::sr_curve(Req * sb, R0, S0, "rickerSV", h), Req, tolerance = 1e-10)
  skip_on_cran()
  d <- em_data(); d1 <- d; d1$biol$h <- h; d2 <- d; d2$biol$h <- log(5 * h) / 0.8
  a <- suppressWarnings(fit_flacc(d1, settings = flacc_settings(ngtg = 1, sr = "rickerSV"), se = FALSE))
  b <- suppressWarnings(fit_flacc(d2, settings = flacc_settings(ngtg = 1, sr = "ricker"), se = FALSE))
  expect_equal(a$opt$objective, b$opt$objective, tolerance = 1e-6)
  expect_equal(a$refpts[["Fmsy"]], b$refpts[["Fmsy"]], tolerance = 1e-5)
  expect_equal(unname(b$refpts[["h_eq"]]), h, tolerance = 1e-8)
})

test_that("SS3 full beta prior: its density peak differs from its mean", {
  expect_equal(FLacc:::ss3_beta_mode(0.6, 0.113, 0.2, 1), 0.6)          # middle of the bounds: no shift
  expect_gt(FLacc:::ss3_beta_mode(0.777, 0.113, 0.2, 1), 0.82)         # hake: mean 0.777, peak 0.827
  expect_lt(FLacc:::ss3_beta_mode(0.5, 0.113, 0.2, 1), 0.5)
  expect_equal(FLacc:::ss3_beta_mode(0.9, 0.15, 0.2, 1), 1)            # J-shaped: peak at the bound
})

test_that("F reporting bases: definitions, equilibrium Fmsy and SS3 basis strings", {
  skip_on_cran()
  fit <- suppressWarnings(fit_flacc(em_data(), settings = flacc_settings(ngtg = 1), se = FALSE))
  ny <- length(fit$data$years); r <- fit$report
  fb <- flacc_F(fit); expect_identical(attr(fb, "basis"), "fbar")
  expect_equal(flacc_fbar(fit)$Fbar, fb$F, tolerance = 1e-10)                         # option 5 = flacc_fbar()
  expect_equal(flacc_F(fit, "apical_sum")$F, r$Ftot)                                    # option 3 = internal F
  expect_equal(flacc_F(fit, 3)$F, r$Ftot)                                               # SS3 code accepted
  ex <- flacc_F(fit, "exploitation_bio"); en <- flacc_F(fit, "exploitation_num")
  expect_true(all(ex$F > 0 & ex$F < 1) && all(en$F > 0 & en$F < 1))
  # Fmsy in each basis = that basis at the equilibrium of the apical Fmsy; fbar matches the refpts table
  tab <- attr(fit$refpts, "table")
  expect_equal(flacc_F_eq(fit, fit$refpts[["Fmsy"]], "fbar"), tab$Fbar[tab$quantity == "Fmsy"], tolerance = 1e-8)
  expect_equal(tab$F_report[tab$quantity == "Fmsy"], tab$Fbar[tab$quantity == "Fmsy"], tolerance = 1e-8)
  # status and print use the basis
  st <- flacc_status(list(a = fit))
  expect_equal(st$`F/Fmsy`, signif(fb$F[ny] / attr(fb, "Fmsy"), 3))
  # SS3 F_report_basis strings
  p <- function(x) FLacc:::ss3_F_report(list(F_report_basis = x))
  expect_identical(p("_abs_F;_with_F=Z-M;_for_ages_unweighted_2_6")[c("F_report", "fbar_range")], list(F_report = "fbar", fbar_range = c(2, 6)))
  expect_identical(p("(F)/(Fmsy);_with_F=Z-M;_for_ages_0_28")$F_report, "fbar_num")
  expect_identical(p("_abs_F;_with_F=Exploit(bio)")$F_report, "exploitation_bio")
  expect_identical(p("_abs_F;_with_F=Exploit(num)")$F_report, "exploitation_num")
  expect_identical(p("_abs_F;_with_F=sum(full_Fs)")$F_report, "apical_sum")
})

test_that("ss3rep_to_flacc() takes SS3's F basis (Pacific hake: exploitation rate, ages 2+) and reproduces it", {
  skip_on_cran()
  e <- new.env(); load(system.file("extdata", "phk_pac/ss3phk.rda", package = "FLacc"), envir = e); rep <- e$ss3phk
  inp <- flacc_input(rep, type = "ss3rep", sel_form = "ss3", comp_error = "dm", verbose = FALSE)
  expect_identical(inp$settings$F_report, "exploitation_bio"); expect_equal(inp$settings$F_report_age, 2)
  fit <- fit_flacc_input(inp)
  ts <- rep$timeseries; ts <- ts[ts$Era == "TIME", ]
  expect_equal(flacc_F(fit)$F, ts[["dead(B):_1"]] / ts$Bio_smry, tolerance = 1e-3)   # SS3: dead catch / summary biomass
})

test_that("rickerSV default prior centre: the Ricker steepness with the life-history reproductive rate", {
  d <- list(biol = list(h = 0.7)); a <- 4 * 0.7 / 0.3
  expect_equal(FLacc:::h_centre(flacc_settings(sr = "rickerSV"), d), 0.2 * a^0.8)               # 1.19
  expect_equal(FLacc:::h_centre(flacc_settings(sr = "ricker"), d), log(a))                       # SS3's parameter, same steepness
  expect_equal(0.2 * exp(0.8 * FLacc:::h_centre(flacc_settings(sr = "ricker"), d)), FLacc:::h_centre(flacc_settings(sr = "rickerSV"), d))
  expect_equal(FLacc:::h_centre(flacc_settings(), d), 0.7)                                       # Beverton-Holt unchanged
  expect_equal(FLacc:::h_centre(flacc_settings(sr = "rickerSV", h.prior = c(1.5, 0.3)), d), 1.5) # a given prior wins
  skip_on_cran()
  ex <- readRDS(system.file("extdata", "emperor.rds", package = "FLacc"))
  f <- suppressWarnings(fit_flacc(do.call(flacc_data, ex$inputs), settings = flacc_settings(ngtg = 1, sr = "rickerSV", est_h = TRUE)))
  expect_lt(f$maxgrad, 1e-2)                                    # converges off the steepness-R0 ridge (unscaled restart)
  expect_gt(f$report$h, 0.2); expect_lt(f$report$h, 20)
})

test_that("a cut that leaves an index or a fleet without data fits (catchability held, message, no error)", {
  skip_on_cran()
  ex <- readRDS(system.file("extdata", "emperor.rds", package = "FLacc")); d <- do.call(flacc_data, ex$inputs)
  cut <- flacc_cut_years(d, first = min(d$years), last = 2018)      # cpue_traps and the traps lengths start after 2018
  expect_false(any(is.finite(cut$indices$cpue_traps$obs)))
  expect_message(f <- fit_flacc(cut, flacc_settings(ngtg = 1)), "no observations in the fitted years for index cpue_traps")
  expect_equal(f$opt$convergence, 0)
  expect_equal(sum(names(f$opt$par) == "log_q"), length(cut$indices) - 1)   # its catchability is not estimated
  expect_true(all(is.finite(f$opt$par)))
})
