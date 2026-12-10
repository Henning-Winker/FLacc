# FLacc on the sexed FLOSS OM (dev/floss_sex.R): one-sex vs two-sex, with and without age-length samples and
# estimated growth. Returns a table of status and growth estimates against the truth.
suppressPackageStartupMessages({library(FLCore); library(FLacc)})

sex_flacc_data <- function(dd, sexes = 2, alk = TRUE, lh_mult = c(linf = 1, k = 1)) {
  lhF <- dd$lhpar$F; lhM <- dd$lhpar$M
  for (p in names(lh_mult)) { lhF[[p]] <- lhF[[p]] * lh_mult[[p]]; lhM[[p]] <- lhM[[p]] * lh_mult[[p]] }
  lhF <- c(lhF, s = 0.75, sigR = 0.5, tmax = 20)
  lhp <- if (sexes == 2) list(F = lhF, M = lhM) else lhF
  flacc_data(catch = dd$catch, lfd = dd$lfd, indices = dd$indices, lhpar = lhp,
             sel_fun = c(trawl = "logistic", survey = "logistic"), surveys = "survey",
             timing = list(trawl = 0.5, survey = dd$tau_s), index.sel = c(survey = "survey"),
             index.time = c(survey = dd$tau_s), ess = 200, alk = if (alk) dd$alk else NULL)
}

run_sex_fits <- function(om, iters = 1, scen = c("one_sex", "two_sex", "two_sex_alk", "two_sex_alk_growth"),
                         ngtg = 1, lh_mult = c(linf = 1.15, k = 0.85)) {
  out <- list()
  for (i in iters) {
    dd <- sex_data(om, i)
    tr <- sex_truth(om, i)
    for (sc in scen) {
      dat <- switch(sc,
        one_sex = sex_flacc_data(dd, sexes = 1, alk = FALSE),
        two_sex = sex_flacc_data(dd, sexes = 2, alk = FALSE),
        two_sex_alk = sex_flacc_data(dd, sexes = 2, alk = TRUE),
        two_sex_alk_growth = sex_flacc_data(dd, sexes = 2, alk = TRUE, lh_mult = lh_mult))
      st <- list(ngtg = ngtg)
      if (sc == "two_sex_alk_growth") st$est_growth <- c("linf", "k")
      f <- tryCatch(fit_flacc(dat, settings = st), error = function(e) { message(sc, ": ", conditionMessage(e)); NULL })
      if (is.null(f)) next
      ny <- length(dat$years); r <- f$report
      out[[length(out) + 1]] <- data.frame(
        iter = i, scenario = sc, t_s = round(f$time[["total"]], 1), conv = f$opt$convergence, maxgrad = signif(f$maxgrad, 2),
        SSB_SSB0 = round(r$SSB[ny] / r$SSB0, 3), SSB_SSB0_true = round(tr$ssb_B0, 3),
        SSB_SSBmsy = round(r$SSB[ny] / f$refpts[["SSBmsy"]], 3), SSB_SSBmsy_true = round(tr$ssb_Bmsy, 3),
        F_Fmsy = round(r$Ftot[ny] / f$refpts[["Fmsy"]], 3), F_Fmsy_true = round(tr$F_Fmsy, 3),
        linf_F = round(r$linf[1], 1), linf_M = round(r$linf[length(r$linf)], 1),
        k_F = round(r$k[1], 3), k_M = round(r$k[length(r$k)], 3))
    }
  }
  do.call(rbind, out)
}
