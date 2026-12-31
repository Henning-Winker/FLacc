# Shared fixtures and expectations for the FLacc tests (testthat loads helper-*.R before the test files).
#
# Layers of the suite (fast to slow):
#   1. unit tests of plain functions (selectivity forms, growth, stock-recruitment, set-ups): test-sel.R, test-timing.R, ...
#   2. objective tests: each model option is built (no fitting) on small shipped data sets and checked for a finite
#      objective, a finite gradient that agrees with finite differences, and sane reports (test-objective-options.R)
#   3. golden values: the likelihood components at the start values of every configuration, stored as snapshots, so
#      that any change to the numbers is seen (test-golden.R; update with testthat::snapshot_accept() when intended)
#   4. fits (NOT_CRAN): self-consistency on data simulated from the model, SS3 reports reproduced at SS3's estimates,
#      and the outputs of a fit (test-recovery.R, test-ss3-reproduce.R, test-outputs.R)

# the slow layers run with NOT_CRAN = "true" (as devtools::test() sets it)
slow <- function() testthat::skip_if_not(identical(Sys.getenv("NOT_CRAN"), "true"), "slow test (set NOT_CRAN=true)")

# shipped example data sets (FLOSS reef fishery): emperor (annual, one sex), rabbitfish, snapper (two sexes, keys)
ex_inputs <- function(sp) readRDS(system.file("extdata", paste0(sp, ".rds"), package = "FLacc"))$inputs
ex_data <- local({
  cache <- list()
  function(sp = "emperor", last = 12) {
    key <- paste(sp, last)
    if (is.null(cache[[key]])) {
      d <- do.call(flacc_data, ex_inputs(sp))
      if (!is.null(last)) d <- flacc_cut_years(d, max(d$years) - last + 1)
      cache[[key]] <<- d
    }
    cache[[key]]
  }
})

# build the model without fitting (quietly)
build <- function(data, settings = list(), ...) {
  suppressWarnings(suppressMessages(fit_flacc(data, settings = utils::modifyList(list(ngtg = 1), settings), build_only = TRUE, ...)))
}

# objective, gradient and reports are finite and sane; the AD gradient matches central finite differences on a few
# free parameters (k of them, the largest-gradient ones and some at random)
expect_valid_obj <- function(b, k = 4, rel = 2e-3, label = "") {
  p <- b$p0
  f0 <- b$obj$fn(p); g <- as.numeric(b$obj$gr(p))
  testthat::expect_true(is.finite(f0), label = paste(label, "objective finite"))
  testthat::expect_true(all(is.finite(g)), label = paste(label, "gradient finite"))
  set.seed(1)
  ii <- unique(c(order(-abs(g))[1:min(2, length(p))], sample(seq_along(p), min(k, length(p)))))
  for (i in ii) {
    h <- 1e-5 * max(1, abs(p[i])); pp <- p; pm <- p; pp[i] <- p[i] + h; pm[i] <- p[i] - h
    fd <- (b$obj$fn(pp) - b$obj$fn(pm)) / (2 * h)
    testthat::expect_lt(abs(fd - g[i]), rel * max(1, abs(g[i])), label = paste(label, "gradient of", names(p)[i]))
  }
  b$obj$fn(p); r <- b$obj$report(b$obj$env$last.par)      # full parameter vector (random effects at their mode)
  testthat::expect_true(all(is.finite(r$SSB)) && all(r$SSB > 0), label = paste(label, "SSB positive"))
  testthat::expect_true(is.finite(r$SSB0) && r$SSB0 > 0, label = paste(label, "SSB0 positive"))
  testthat::expect_true(all(is.finite(r$Cpred)), label = paste(label, "catch finite"))
  for (L in r$Lpred) if (!is.null(L)) {
    s <- rowSums(L); s <- s[s > 0]
    testthat::expect_true(all(abs(s - 1) < 1e-6), label = paste(label, "length compositions sum to 1"))
  }
  invisible(r)
}

# likelihood components at the start values, rounded (golden values)
nll_components <- function(b, digits = 4) {
  f <- b$obj$fn(b$p0); r <- b$obj$report(b$obj$env$last.par)
  v <- unlist(r[grep("^nll_[a-z]+$", names(r))])
  c(total = round(f, digits), round(v[order(names(v))], digits))
}

# data whose observations are the model's expectations at its start values (catch, length compositions, indices):
# a fit to them should return the start values
perfect_data <- function(b, data) {
  r <- b$obj$report(b$p0)
  data$C[] <- ifelse(data$C > 0, r$Cpred, 0)            # the same catch years (zero catches stay zero)
  for (j in seq_along(data$comps)) {
    obs <- data$comps[[j]]$obs; L <- r$Lpred[[j]]
    if (is.null(L) || is.null(obs)) next
    n <- rowSums(obs); obs[] <- L * n; data$comps[[j]]$obs <- obs
    if (!is.null(data$comps[[j]]$obsU) && !isTRUE(data$comps[[j]]$sexed)) data$comps[[j]]$obsU <- obs
  }
  for (i in seq_along(data$indices)) {
    ok <- !is.na(data$indices[[i]]$obs); data$indices[[i]]$obs[ok] <- exp(r$Ilog[[i]][ok])
  }
  data
}

# one small fit, made once per test run, for the output tests
tiny_fit <- local({
  fit <- NULL
  function() {
    if (is.null(fit)) fit <<- suppressWarnings(suppressMessages(fit_flacc(ex_data("emperor"), settings = list(ngtg = 1), se = TRUE)))
    fit
  }
})

# two-sex snapper with sexed lengths and age-length samples (as the user guide), last `last` years
snapper_data <- local({
  d <- NULL
  function() {
    if (is.null(d)) {
      sn <- readRDS(system.file("extdata", "snapper.rds", package = "FLacc"))
      lhF <- c(as.list(sn$lh$F), s = sn$lh$s, sigR = sn$lh$sigR, tmax = sn$lh$tmax)
      lhM <- c(as.list(sn$lh$M), s = sn$lh$s, sigR = sn$lh$sigR, tmax = sn$lh$tmax)
      d0 <- flacc_data(catch = sn$catch, lfd = sn$lfd, lhpar = list(F = lhF, M = lhM), alk = sn$alk,
                       sel_fun = c(traps = "dsnormal", gillnet = "normal", linefish = "logistic", survey = "logistic"),
                       surveys = "survey", timing = list(traps = "continuous", gillnet = "continuous", linefish = "continuous", survey = 0),
                       indices = list(survey = sn$index), index.sel = c(survey = "survey"), index.time = c(survey = 0))
      d <<- flacc_cut_years(d0, 2014)
    }
    d
  }
})

# emperor with an extra depletion index (two points, SS3 special survey 34)
emperor_dep <- function() {
  x <- ex_inputs("emperor"); d0 <- do.call(flacc_data, x); yrs <- d0$years
  x$indices <- c(x$indices, list(dep = data.frame(year = c(min(yrs), max(yrs)), value = c(1, 0.3), se = c(0.05, 0.1))))
  x$index.sel <- c(x$index.sel, dep = "dep")
  flacc_cut_years(do.call(flacc_data, x), max(yrs) - 11)
}
# emperor with other selectivity forms for the fleets
emperor_sel <- function(forms) { x <- ex_inputs("emperor"); for (g in names(forms)) x$sel_fun[[g]] <- forms[[g]]
  d0 <- do.call(flacc_data, x); flacc_cut_years(d0, max(d0$years) - 11) }

# model configurations covered by the objective and golden tests: data (a function) and settings
flacc_configs <- function() {
  em <- function() ex_data("emperor"); rb <- function() ex_data("rabbitfish")
  rbs <- readRDS(system.file("extdata", "rabbitfish.rds", package = "FLacc"))$settings
  list(
    base             = list(data = em, settings = list()),
    F_parameter      = list(data = em, settings = list(F_method = "parameter")),
    gtg_gh5          = list(data = em, settings = list(ngtg = 5, gtg_grid = "gh")),
    rec_random       = list(data = em, settings = list(rec_devs = "random", est_sigR = TRUE)),
    rec_rho          = list(data = em, settings = list(rho_R = 0.4)),
    regimes          = list(data = em, settings = list(rec_regimes = 2020)),
    est_h_beta       = list(data = em, settings = list(est_h = TRUE, h.prior = c(0.7, 0.1), h.prior_type = "beta")),
    sr_hockey        = list(data = em, settings = list(sr = "hockey", est_h = TRUE)),
    sr_survival      = list(data = em, settings = list(sr = "survival", sr.zfrac = 0.5, sr.beta = 1)),
    sr_ricker        = list(data = em, settings = list(sr = "ricker", h.bounds = c(0.2, 5), est_h = TRUE)),
    sr_shepherd      = list(data = em, settings = list(sr = "shepherd", sr.c = 1.5)),
    sr_ricker_power  = list(data = em, settings = list(sr = "ricker_power", sr.gamma = 1.3)),
    sr_bh_flat       = list(data = em, settings = list(sr = "bh_flat")),
    sr_none          = list(data = em, settings = list(sr = "none")),
    dm               = list(data = em, settings = list(obs_model = "dm")),
    init_F           = list(data = em, settings = list(init = "F")),
    spinup           = list(data = em, settings = list(spinup = list(years = 5))),
    lorenzen_estM    = list(data = em, settings = list(M_lorenzen = list(age_ref = 3), est_M = TRUE, M.prior = list(mean = log(0.3), sd = 0.3))),
    sel_tv           = list(data = em, settings = list(sel_tv = list(traps = list(par = 1, years = c(2018, 2025), se = 2)))),
    sel_tv_flicc     = list(data = em, settings = list(sel_tv = list(gillnet = list(mode = tv_block(c(2010, 2018), se = 10)),
                                                                     traps = list(rsd = tv_rw(2015:2020, se = 0.2, additive = TRUE, after = "base"))))),
    sel_ss3_forms    = list(data = function() emperor_sel(list(traps = "ss3_dnormal", gillnet = "ss3_dnormal_plateau",
                                                                linefish = "ss3_logistic", survey = "ss3_explogistic")), settings = list()),
    sel_dlogistic    = list(data = function() emperor_sel(list(traps = "ss3_dlogistic")), settings = list()),
    index_power_t    = list(data = em, settings = list(q_power = "survey", index_dist = list(cpue_traps = 4))),
    index_dep        = list(data = emperor_dep, settings = list()),
    catch_mult       = list(data = em, settings = list(F_method = "parameter", catch_mult = c(traps = 1.2), catch_mult_est = "traps")),
    areas            = list(data = em, settings = list(areas = list(names = c("N", "S"), fleets = c(traps = "N", gillnet = "S", linefish = "S"),
                                                                    gears = c(survey = "N"), rec_frac = c(0.6, 0.4), dev = list(sd = 0.5)))),
    settle_groups    = list(data = em, settings = list(settle = c(0, 0.5), settle_frac = c(0.7, 0.3), settle_est = TRUE,
                                                       settle_dev = list(sd = 0.5, type = "iid"))),
    retention        = list(data = em, settings = list(retention = list(traps = list(infl = 25, width = 3, dmort = 0.5)))),
    seasons          = list(data = rb, settings = rbs),
    two_sex_alk      = list(data = snapper_data, settings = list(F_method = "parameter", est_growth = c("linf", "k"))),
    two_sex_change   = list(data = snapper_data, settings = list(F_method = "parameter", sex_change = list(from = "F", a50 = 8, sd = 2, asym = 0.5)))
  )
}

# built configurations, made once per test run
build_config <- local({
  cache <- list()
  function(name) {
    if (is.null(cache[[name]])) { cf <- flacc_configs()[[name]]; cache[[name]] <<- build(cf$data(), cf$settings) }
    cache[[name]]
  }
})
