# FLacc catch + length only on FLOSS reef growth-type-group OMs (snapper, emperor), true life history.
# Annual FLacc, fleet length samples only (no indices, no survey), ngtg 1 and 13.
.libPaths(c("/root/claude-science-work/claude-042486f3/.cache/Rlib", .libPaths()))
suppressPackageStartupMessages({library(FLCore); library(FLOSS); library(data.table)})
suppressMessages(pkgload::load_all("/home/claude/flacc", quiet = TRUE, export_all = FALSE))
source("/home/claude/flacc/dev/floss_reef.R")

floss_flacc_cl <- function(sim, i = 1) {
  d <- sim$data; om <- sim$oms[[1]]; sp <- om$species; lh <- sp$lh
  fl <- d$settings$fishery$fleets
  ct <- d$catch[d$catch$iter == i, ]
  catch <- lapply(setNames(fl, fl), function(f) { x <- ct[ct$fleet == f, ]; setNames(x$catch_t, x$year) })
  la <- FLOSS:::lfd_annual(d$lfd); la <- la[la$iter == i & la$source %in% fl, ]
  lens <- sort(unique(la$len_mm)) / 10
  lfd <- lapply(split(la, la$source), function(x) {
    yrs <- sort(unique(x$year)); m <- matrix(0, length(lens), length(yrs), dimnames = list(lens, yrs))
    m[cbind(match(x$len_mm / 10, lens), match(x$year, yrs))] <- x$n; m })
  lfd <- lfd[intersect(fl, names(lfd))]
  sel_fun <- vapply(names(lfd), function(g) switch(sp$sel[[g]]$type, logistic = "logistic", normal = "normal", dnormal = "dsnormal"), "")
  ess <- unlist(d$settings$oem$lfd$ess_age)[names(lfd)]
  lhpar <- list(linf = lh$linf, k = lh$k, t0 = lh$t0, M = lh$M, s = lh$s, sigR = lh$sigR, tmax = lh$tmax,
                L50 = sp$L50 %||% lh$l50, L95 = sp$L95 %||% lh$l95, a = lh$a / 1000, b = lh$b)
  lhf <- tryCatch(FLOSS:::lh_table(sp), error = function(e) NULL)
  if (!is.null(lhf)) { lhpar$L50 <- lhf$l50_cm %||% lhpar$L50; lhpar$L95 <- lhf$l95_cm %||% lhpar$L95 }
  flacc_data(catch = catch, lfd = lfd, lhpar = lhpar, sel_fun = sel_fun,
             timing = setNames(rep(list("continuous"), length(lfd)), names(lfd)), ess = ess)
}

out <- list(); trj <- list()
for (spn in c("lutjanus_bohar", "lethrinus_mahsena")) {
  sim <- simulate_fishery(spn, load_fishery("reef_3fleets"), oem = reef_oem(), nsim = 5, iters = 1:5, seed = 123,
                          gtg = gtg_settings())
  saveRDS(sim, sprintf("/root/claude-science-work/claude-042486f3/.cache/reef_gtg_%s.rds", spn))
  rp <- sim$data$refpts; tr <- as.data.table(sim$data$truth)
  for (i in 1:5) {
    dat <- floss_flacc_cl(sim, i)
    for (ng in c(1, 13)) {
      f <- tryCatch(fit_flacc(dat, settings = list(ngtg = ng)), error = function(e) { message(spn, " ", i, " ", ng, ": ", conditionMessage(e)); NULL })
      if (is.null(f)) next
      ny <- length(dat$years); ti <- tr[iter == i]
      out[[length(out) + 1]] <- data.table(species = spn, iter = i, ngtg = ng, secs = round(f$time[["total"]], 1),
        conv = f$opt$convergence, maxgrad = signif(f$maxgrad, 2),
        BB0_est = f$report$SSB[ny] / f$report$SSB0, BB0_true = ti[year == max(dat$years), ssb] / rp$B0,
        BBmsy_est = f$report$SSB[ny] / f$refpts[["SSBmsy"]], BBmsy_true = ti[year == max(dat$years), B_Bmsy])
      trj[[length(trj) + 1]] <- data.table(species = spn, iter = i, ngtg = ng, year = dat$years,
        est = f$report$SSB / f$refpts[["SSBmsy"]], true = ti[match(dat$years, year), B_Bmsy])
      print(tail(out, 1)[[1]]); flush.console()
    }
  }
}
res <- rbindlist(out)
res[, `:=`(err_BB0 = BB0_est / BB0_true - 1, err_BBmsy = BBmsy_est / BBmsy_true - 1)]
fwrite(res, "/home/claude/results/flacc_reef_gtg_catch_length.csv")
fwrite(rbindlist(trj), "/home/claude/results/flacc_reef_gtg_catch_length_trj.csv")
print(res[, .(median_err_BB0 = round(median(err_BB0), 3), median_err_BBmsy = round(median(err_BBmsy), 3),
              median_abs_BBmsy = round(median(abs(err_BBmsy)), 3), median_secs = median(secs), n = .N), by = .(species, ngtg)])
