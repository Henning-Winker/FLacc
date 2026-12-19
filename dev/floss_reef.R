# FLacc on FLOSS operating models: adapter from FLOSS simulated data to flacc_data(), and truth.
`%||%` <- function(a, b) if (is.null(a)) b else a
# FLOSS reef example: Lutjanus bohar, reef_3fleets (traps dome, gillnet normal, linefish logistic),
# reef_oem() sampling; with or without growth-type groups (build_om(gtg = gtg_settings())).
# FLOSS samples fleet lengths by season (pooled -> "continuous"), the survey at its timing (0),
# CPUE = vulnerable biomass at mid-year, survey index = biomass (numbers x stock weight) at the survey timing.

floss_flacc_data <- function(sim, i = 1, ess = NULL, at_age = FALSE, surveys = TRUE) {
  d <- sim$data; om <- sim$oms[[1]]; sp <- om$species; lh <- sp$lh
  fl <- d$settings$fishery$fleets
  ct <- d$catch[d$catch$iter == i, ]
  catch <- lapply(stats::setNames(fl, fl), function(f) { x <- ct[ct$fleet == f, ]; stats::setNames(x$catch_t, x$year) })
  la <- FLOSS:::lfd_annual(d$lfd); la <- la[la$iter == i, ]
  if (!surveys) la <- la[la$source != "survey", ]
  lens <- sort(unique(la$len_mm)) / 10
  lfd <- lapply(split(la, la$source), function(x) {
    yrs <- sort(unique(x$year)); m <- matrix(0, length(lens), length(yrs), dimnames = list(lens, yrs))
    m[cbind(match(x$len_mm / 10, lens), match(x$year, yrs))] <- x$n; m })
  lfd <- lfd[intersect(c(fl, "survey"), names(lfd))]
  oem <- d$settings$oem
  cv2sd <- function(cv) sqrt(log(1 + cv^2))
  cp <- d$cpue[d$cpue$iter == i, ]
  idx <- lapply(stats::setNames(unique(cp$source), paste0("cpue_", unique(cp$source))), function(f) {
    x <- cp[cp$source == f, ]; cv <- oem$cpue$cv[[f]] %||% oem$cpue$cv
    data.frame(year = x$year, value = x$index, se = cv2sd(cv)) })
  sv <- d$survey[d$survey$iter == i, ]
  idx$survey <- data.frame(year = sv$year, value = sv$index, se = cv2sd(oem$survey$cv))
  sel_fun <- vapply(names(lfd), function(g) {
    if (g == "survey") return("logistic")
    switch(sp$sel[[g]]$type, logistic = "logistic", normal = "normal", dnormal = "dsnormal")
  }, "")
  ess <- ess %||% c(unlist(oem$lfd$ess_age), survey = oem$survey$ess_age)
  index.sel <- c(stats::setNames(sub("cpue_", "", names(idx)[names(idx) != "survey"]), names(idx)[names(idx) != "survey"]),
                 survey = if ("survey" %in% names(lfd)) "survey" else "B")
  lhpar <- list(linf = lh$linf, k = lh$k, t0 = lh$t0, M = lh$M, s = lh$s, sigR = lh$sigR, tmax = lh$tmax,
                L50 = sp$L50 %||% lh$l50, L95 = sp$L95 %||% lh$l95, a = lh$a / 1000, b = lh$b)
  lhf <- tryCatch(FLOSS:::lh_table(sp), error = function(e) NULL)
  if (!is.null(lhf)) { lhpar$L50 <- lhf$l50_cm %||% lhpar$L50; lhpar$L95 <- lhf$l95_cm %||% lhpar$L95 }
  aa <- if (at_age) flacc_biol_stock(FLCore::iter(om$stock, i)) else NULL
  flacc_data(catch = catch, lfd = lfd, indices = idx, lhpar = lhpar, at_age = aa,
             sel_fun = sel_fun, surveys = intersect("survey", names(lfd)),
             timing = c(stats::setNames(rep(list("continuous"), length(fl)), fl), survey = oem$survey$timing %||% 0),
             index.sel = index.sel,
             index.units = c(stats::setNames(rep("biomass", length(idx) - 1), names(idx)[names(idx) != "survey"]), survey = "biomass"),   # FLOSS sample_survey(): numbers at the survey timing x stock weight
             index.time = c(stats::setNames(rep(0.5, length(idx) - 1), names(idx)[names(idx) != "survey"]), survey = oem$survey$timing %||% 0),
             ess = ess)
}

floss_truth <- function(sim, i, y = 2025) {
  tr <- sim$data$truth; rp <- sim$data$refpts
  x <- tr[tr$iter == i & tr$year == y, ]
  c(SSB_SSB0 = x$ssb / rp$B0, SSB_SSBmsy = x$B_Bmsy)
}

run_floss_fits <- function(sim, label, iters = 1:5, ngtgs = c(1, 13), ...) {
  out <- list()
  for (i in iters) {
    dat <- floss_flacc_data(sim, i, ...)
    for (ng in ngtgs) {
      f <- tryCatch(fit_flacc(dat, settings = list(ngtg = ng)), error = function(e) { message(label, " iter ", i, " ngtg ", ng, ": ", conditionMessage(e)); NULL })
      if (is.null(f)) next
      tr <- floss_truth(sim, i); ny <- length(dat$years)
      out[[length(out) + 1]] <- data.frame(
        om = label, iter = i, ngtg = ng, t_total_s = round(f$time[["total"]], 2), t_optim_s = round(f$time[["optim"]], 2),
        conv = f$opt$convergence, maxgrad = signif(f$maxgrad, 2),
        SSB_SSB0_est = round(f$report$SSB[ny] / f$report$SSB0, 3), SSB_SSB0_true = round(tr[["SSB_SSB0"]], 3),
        SSB_SSBmsy_est = round(f$report$SSB[ny] / f$refpts[["SSBmsy"]], 3), SSB_SSBmsy_true = round(tr[["SSB_SSBmsy"]], 3))
    }
  }
  do.call(rbind, out)
}
