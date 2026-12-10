# Recruitment and weighting options on the sexed FLOSS OM: penalised vs random-effect deviations
# (estimated sigR), restricted deviation years, bias-adjustment ramp, Francis tuning.
rec_scenarios <- function(om, iters = 1:5) {
  out <- list()
  for (i in iters) {
    dd <- sex_data(om, i); tr <- sex_truth(om, i)
    dat <- sex_flacc_data(dd, 2, alk = TRUE)
    runs <- list(
      penalised = list(ngtg = 1),
      random_sigR = list(ngtg = 1, rec_devs = "random", est_sigR = TRUE, sigR = 0.8),
      random_sigR_1995 = list(ngtg = 1, rec_devs = "random", est_sigR = TRUE, sigR = 0.8, rec_years = c(1995, 2024)),
      penalised_1995 = list(ngtg = 1, rec_years = c(1995, 2024)))
    for (nm in names(runs)) {
      f <- tryCatch(fit_flacc(dat, settings = runs[[nm]]), error = function(e) { message(nm, ": ", conditionMessage(e)); NULL })
      if (is.null(f)) next
      ny <- length(dat$years); r <- f$report
      out[[length(out) + 1]] <- data.frame(iter = i, run = nm, t_s = round(f$time[["total"]], 1), maxgrad = signif(f$maxgrad, 2),
        pdHess = isTRUE(f$sdrep$pdHess), sigR = round(r$sigR, 3),
        err_dep = r$SSB[ny] / r$SSB0 / tr$ssb_B0 - 1, err_bmsy = r$SSB[ny] / f$refpts[["SSBmsy"]] / tr$ssb_Bmsy - 1,
        err_ffmsy = r$Ftot[ny] / f$refpts[["Fmsy"]] / tr$F_Fmsy - 1)
    }
    # bias ramp from the random-effects fit with restricted years, then a penalised fit with that ramp
    fr <- tryCatch(fit_flacc(dat, settings = runs$random_sigR_1995), error = function(e) NULL)
    if (!is.null(fr)) {
      br <- flacc_biasramp(fr)
      f <- fit_flacc(dat, settings = list(ngtg = 1, rec_years = c(1995, 2024), sigR = fr$report$sigR, bias_adj = br$ramp))
      ny <- length(dat$years); r <- f$report
      out[[length(out) + 1]] <- data.frame(iter = i, run = "penalised_1995_ramp", t_s = round(f$time[["total"]], 1),
        maxgrad = signif(f$maxgrad, 2), pdHess = isTRUE(f$sdrep$pdHess), sigR = round(r$sigR, 3),
        err_dep = r$SSB[ny] / r$SSB0 / tr$ssb_B0 - 1, err_bmsy = r$SSB[ny] / f$refpts[["SSBmsy"]] / tr$ssb_Bmsy - 1,
        err_ffmsy = r$Ftot[ny] / f$refpts[["Fmsy"]] / tr$F_Fmsy - 1)
    }
  }
  do.call(rbind, out)
}
