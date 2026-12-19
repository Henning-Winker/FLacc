# FLacc catch + length only on the FLOSS reef growth-type-group OM for rabbitfish (Siganus sutor, fast growth),
# true life history: annual model (lengths pooled over the year, continuous timing) against a seasonal model
# (nseason = 4, lengths by quarter at the quarter's mid point; annual catch split equally by season).
.libPaths(c("/root/claude-science-work/claude-042486f3/.cache/Rlib", .libPaths()))
suppressPackageStartupMessages({library(FLCore); library(FLOSS); library(data.table)})
suppressMessages(pkgload::load_all("/home/claude/flacc", quiet = TRUE, export_all = FALSE))
source("/home/claude/flacc/dev/floss_reef.R")
args <- commandArgs(TRUE); NG <- c(1, 13); ITERS <- 1:5
if (exists("RUN_NG")) NG <- RUN_NG
if (exists("RUN_ITERS")) ITERS <- RUN_ITERS

floss_lh <- function(sp) {
  lh <- sp$lh
  lhpar <- list(linf = lh$linf, k = lh$k, t0 = lh$t0, M = lh$M, s = lh$s, sigR = lh$sigR, tmax = lh$tmax,
                L50 = sp$L50 %||% lh$l50, L95 = sp$L95 %||% lh$l95, a = lh$a / 1000, b = lh$b)
  lhf <- tryCatch(FLOSS:::lh_table(sp), error = function(e) NULL)
  if (!is.null(lhf)) { lhpar$L50 <- lhf$l50_cm %||% lhpar$L50; lhpar$L95 <- lhf$l95_cm %||% lhpar$L95 }
  lhpar
}
lmat <- function(x, lens) {
  yrs <- sort(unique(x$year)); m <- matrix(0, length(lens), length(yrs), dimnames = list(lens, yrs))
  a <- aggregate(n ~ len_mm + year, x, sum)
  m[cbind(match(a$len_mm / 10, lens), match(a$year, yrs))] <- a$n; m
}

# annual: fleet lengths pooled over the year, continuous timing
floss_cl_annual <- function(sim, i) {
  d <- sim$data; sp <- sim$oms[[1]]$species; fl <- d$settings$fishery$fleets
  ct <- d$catch[d$catch$iter == i, ]
  catch <- lapply(setNames(fl, fl), function(f) { x <- ct[ct$fleet == f, ]; setNames(x$catch_t, x$year) })
  la <- d$lfd[d$lfd$iter == i & d$lfd$source %in% fl, ]
  lens <- sort(unique(la$len_mm)) / 10
  lfd <- lapply(setNames(fl, fl), function(f) lmat(la[la$source == f, ], lens))
  sel_fun <- vapply(fl, function(g) switch(sp$sel[[g]]$type, logistic = "logistic", normal = "normal", dnormal = "dsnormal"), "")
  ess <- unlist(d$settings$oem$lfd$ess_age)[fl]
  list(data = flacc_data(catch = catch, lfd = lfd, lhpar = floss_lh(sp), sel_fun = sel_fun,
                         timing = setNames(rep(list("continuous"), length(fl)), fl), ess = ess),
       settings = list())
}

# seasonal: one gear per fleet and quarter; quarter 1 samples on the fleet's own gear, quarters 2-4 on gears
# linked to the fleet (comp_fleet), each at its quarter's mid point; the effective sample size of a year is
# split over its quarters
floss_cl_season <- function(sim, i, nq = 4) {
  d <- sim$data; sp <- sim$oms[[1]]$species; fl <- d$settings$fishery$fleets
  ct <- d$catch[d$catch$iter == i, ]
  catch <- lapply(setNames(fl, fl), function(f) { x <- ct[ct$fleet == f, ]; setNames(x$catch_t, x$year) })
  la <- d$lfd[d$lfd$iter == i & d$lfd$source %in% fl, ]
  ns_om <- max(la$season); la$q <- ceiling(la$season * nq / ns_om)
  lens <- sort(unique(la$len_mm)) / 10
  lfd <- list(); timing <- list(); sel_fun <- c(); ess <- c(); cf <- list()
  e_age <- unlist(d$settings$oem$lfd$ess_age)
  for (f in fl) for (q in seq_len(nq)) {
    g <- if (q == 1) f else paste0(f, "_q", q)
    lfd[[g]] <- lmat(la[la$source == f & la$q == q, ], lens)
    timing[[g]] <- (q - 0.5) / nq
    sel_fun[g] <- switch(sp$sel[[f]]$type, logistic = "logistic", normal = "normal", dnormal = "dsnormal")
    ess[g] <- e_age[[f]] / nq
    if (q > 1) cf[[g]] <- f
  }
  list(data = flacc_data(catch = catch, lfd = lfd, lhpar = floss_lh(sp), sel_fun = sel_fun, surveys = names(cf),   # linked to their fleet by comp_fleet
                         timing = timing, ess = ess),
       settings = list(nseason = nq, comp_fleet = cf))
}

cache <- "/root/claude-science-work/claude-042486f3/.cache/reef_gtg_siganus_sutor.rds"
sim <- if (file.exists(cache)) readRDS(cache) else {
  s <- simulate_fishery("siganus_sutor", load_fishery("reef_3fleets"), oem = reef_oem(), nsim = 5, iters = 1:5, seed = 123,
                        gtg = gtg_settings()); saveRDS(s, cache); s }
cat("OM length samples by season:", sort(unique(sim$data$lfd$season)), "\n")
rp <- sim$data$refpts; tr <- as.data.table(sim$data$truth)
out <- list(); trj <- list()
for (i in ITERS) for (mod in c("annual", "seasonal")) {
  b <- if (mod == "annual") floss_cl_annual(sim, i) else floss_cl_season(sim, i)
  for (ng in NG) {
    f <- tryCatch(fit_flacc(b$data, settings = c(b$settings, list(ngtg = ng))),
                  error = function(e) { message(mod, " ", i, " ", ng, ": ", conditionMessage(e)); NULL })
    if (is.null(f)) next
    yrs <- b$data$years; ny <- length(yrs); ti <- tr[iter == i]
    out[[length(out) + 1]] <- data.table(species = "siganus_sutor", model = mod, iter = i, ngtg = ng, secs = round(f$time[["total"]], 1),
      conv = f$opt$convergence, maxgrad = signif(f$maxgrad, 2),
      BB0_est = f$report$SSB[ny] / f$report$SSB0, BB0_true = ti[year == max(yrs), ssb] / rp$B0,
      BBmsy_est = f$report$SSB[ny] / f$refpts[["SSBmsy"]], BBmsy_true = ti[year == max(yrs), B_Bmsy])
    trj[[length(trj) + 1]] <- data.table(species = "siganus_sutor", model = mod, iter = i, ngtg = ng, year = yrs,
      est = f$report$SSB / f$refpts[["SSBmsy"]], true = ti[match(yrs, year), B_Bmsy])
    print(tail(out, 1)[[1]]); flush.console()
  }
}
res <- rbindlist(out)
res[, `:=`(err_BB0 = BB0_est / BB0_true - 1, err_BBmsy = BBmsy_est / BBmsy_true - 1)]
fwrite(res, "/home/claude/results/flacc_reef_rabbit_seasonal.csv")
fwrite(rbindlist(trj), "/home/claude/results/flacc_reef_rabbit_seasonal_trj.csv")
print(res[, .(median_err_BB0 = round(median(err_BB0), 3), median_err_BBmsy = round(median(err_BBmsy), 3),
              median_abs_BBmsy = round(median(abs(err_BBmsy)), 3), median_secs = median(secs), n = .N), by = .(model, ngtg)])
