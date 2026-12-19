# FLacc paper Part A design, 50 iterations (HW 18 Dec): one structure per species, true life history,
# catch + length and catch + length + index, on the FLOSS reef growth-morph OMs.
#   emperor     annual, one sex
#   rabbitfish  4 seasons (fleet lengths by quarter at the quarter's mid point)
#   snapper     annual, one sex (placeholder until the two-sex OM with ALKs is set up)
# One growth group (fast); a runaway fit (F near zero, large stock) is refitted from a 13-group fit.
.libPaths(c("/root/claude-science-work/claude-042486f3/.cache/Rlib", .libPaths()))
suppressPackageStartupMessages({library(FLCore); library(FLOSS); library(data.table)})
suppressMessages(pkgload::load_all("/home/claude/flacc", quiet = TRUE, export_all = FALSE))
source("/home/claude/flacc/dev/floss_reef.R")
NSIM <- if (exists("RUN_NSIM")) RUN_NSIM else 50
SPP <- if (exists("RUN_SPP")) RUN_SPP else c("lethrinus_mahsena", "siganus_sutor", "lutjanus_bohar")
NG <- if (exists("RUN_NG")) RUN_NG else 1
CACHE <- "/root/claude-science-work/claude-042486f3/.cache"
structure_of <- c(lethrinus_mahsena = "annual", siganus_sutor = "seasonal", lutjanus_bohar = "annual")

lmat <- function(x, lens) {
  yrs <- sort(unique(x$year)); m <- matrix(0, length(lens), length(yrs), dimnames = list(lens, yrs))
  a <- aggregate(n ~ len_mm + year, x, sum)
  m[cbind(match(a$len_mm / 10, lens), match(a$year, yrs))] <- a$n; m
}
floss_lh <- function(sp) {
  lh <- sp$lh
  lhpar <- list(linf = lh$linf, k = lh$k, t0 = lh$t0, M = lh$M, s = lh$s, sigR = lh$sigR, tmax = lh$tmax,
                L50 = sp$L50 %||% lh$l50, L95 = sp$L95 %||% lh$l95, a = lh$a / 1000, b = lh$b)
  lhf <- tryCatch(FLOSS:::lh_table(sp), error = function(e) NULL)
  if (!is.null(lhf)) { lhpar$L50 <- lhf$l50_cm %||% lhpar$L50; lhpar$L95 <- lhf$l95_cm %||% lhpar$L95 }
  lhpar
}
self <- function(sp, g) if (g == "survey") "logistic" else switch(sp$sel[[g]]$type, logistic = "logistic", normal = "normal", dnormal = "dsnormal")
cv2sd <- function(cv) sqrt(log(1 + cv^2))

# data for one iteration: structure "annual" or "seasonal", with or without indices (and survey lengths)
build <- function(sim, i, structure, index) {
  d <- sim$data; sp <- sim$oms[[1]]$species; fl <- d$settings$fishery$fleets; oem <- d$settings$oem
  ct <- d$catch[d$catch$iter == i, ]
  catch <- lapply(setNames(fl, fl), function(f) { x <- ct[ct$fleet == f, ]; setNames(x$catch_t, x$year) })
  la <- d$lfd[d$lfd$iter == i, ]; lens <- sort(unique(la$len_mm)) / 10
  e_age <- c(unlist(oem$lfd$ess_age), survey = oem$survey$ess_age)
  lfd <- list(); timing <- list(); sel_fun <- c(); ess <- c(); cf <- list()
  nq <- if (structure == "seasonal") 4 else 1
  la$q <- ceiling(la$season * nq / max(la$season))
  for (f in fl) for (q in seq_len(nq)) {
    g <- if (q == 1) f else paste0(f, "_q", q)
    lfd[[g]] <- lmat(la[la$source == f & la$q == q, ], lens)
    timing[[g]] <- if (nq == 1) "continuous" else (q - 0.5) / nq
    sel_fun[g] <- self(sp, f); ess[g] <- e_age[[f]] / nq
    if (q > 1) cf[[g]] <- f
  }
  idx <- NULL; isel <- NULL; iunits <- NULL; itime <- NULL; surveys <- names(cf)
  if (index) {
    if (any(la$source == "survey")) {
      lfd$survey <- lmat(la[la$source == "survey", ], lens); timing$survey <- oem$survey$timing %||% 0
      sel_fun["survey"] <- "logistic"; ess["survey"] <- e_age[["survey"]]; surveys <- c(surveys, "survey")
    }
    cp <- d$cpue[d$cpue$iter == i, ]
    idx <- lapply(setNames(unique(cp$source), paste0("cpue_", unique(cp$source))), function(f) {
      x <- cp[cp$source == f, ]; data.frame(year = x$year, value = x$index, se = cv2sd(oem$cpue$cv[[f]] %||% oem$cpue$cv)) })
    sv <- d$survey[d$survey$iter == i, ]
    idx$survey <- data.frame(year = sv$year, value = sv$index, se = cv2sd(oem$survey$cv))
    ci <- names(idx)[names(idx) != "survey"]
    isel <- c(setNames(sub("cpue_", "", ci), ci), survey = if ("survey" %in% names(lfd)) "survey" else "B")
    iunits <- c(setNames(rep("biomass", length(ci)), ci), survey = "biomass")   # FLOSS survey index: numbers x stock weight
    itime <- c(setNames(rep(0.5, length(ci)), ci), survey = oem$survey$timing %||% 0)
  }
  args <- list(catch = catch, lfd = lfd, lhpar = floss_lh(sp), sel_fun = sel_fun, surveys = surveys, timing = timing, ess = ess)
  if (index) args <- c(args, list(indices = idx, index.sel = isel, index.units = iunits, index.time = itime))
  list(data = do.call(flacc_data, args), settings = if (nq > 1) list(nseason = nq, comp_fleet = cf) else list())
}

lastF <- function(Ft, ny) { dm <- dim(Ft); if (is.null(dm)) Ft[ny] else if (length(dm) == 2) max(Ft[ny, ]) else max(apply(Ft, 1, sum)[ny]) }
fit1 <- function(b, ng, start = NULL)
  tryCatch(suppressWarnings(fit_flacc(b$data, settings = c(b$settings, list(ngtg = ng)), start = start)),
           error = function(e) { message(conditionMessage(e)); NULL })

for (spn in SPP) {
  cf <- file.path(CACHE, sprintf("reef_gtg_%s_n%d.rds", spn, NSIM))
  sim <- if (file.exists(cf)) readRDS(cf) else {
    s <- simulate_fishery(spn, load_fishery("reef_3fleets"), oem = reef_oem(), nsim = NSIM, iters = 1:NSIM, seed = 123,
                          gtg = gtg_settings()); saveRDS(s, cf); s }
  rp <- sim$data$refpts; tr <- as.data.table(sim$data$truth); st <- structure_of[[spn]]
  out <- list(); trj <- list()
  for (i in seq_len(NSIM)) for (ix in c(FALSE, TRUE)) {
    b <- tryCatch(build(sim, i, st, ix), error = function(e) { message(spn, " ", i, ": ", conditionMessage(e)); NULL })
    if (is.null(b)) next
    f <- fit1(b, NG); refit <- FALSE
    if (!is.null(f) && isTRUE(f$runaway)) {
      g <- fit1(b, 13)
      if (!is.null(g) && !isTRUE(g$runaway)) { f <- if (NG == 13) g else fit1(b, NG, start = g$par); refit <- TRUE }
    }
    if (is.null(f)) next
    yrs <- b$data$years; ny <- length(yrs); ti <- tr[iter == i]
    dm <- if (ix) "catch + length + index" else "catch + length"
    out[[length(out) + 1]] <- data.table(species = spn, structure = st, data = dm, iter = i, ngtg = NG,
      secs = round(f$time[["total"]], 1), conv = f$opt$convergence, maxgrad = signif(f$maxgrad, 2),
      runaway = isTRUE(f$runaway), refit = refit, pdHess = isTRUE(f$sdrep$pdHess),
      BB0_est = f$report$SSB[ny] / f$report$SSB0, BB0_true = ti[year == max(yrs), ssb] / rp$B0,
      BBmsy_est = f$report$SSB[ny] / f$refpts[["SSBmsy"]], BBmsy_true = ti[year == max(yrs), B_Bmsy],
      FFmsy_est = lastF(f$report$Ftot, ny) / f$refpts[["Fmsy"]], FFmsy_true = ti[year == max(yrs), F_Fmsy])
    trj[[length(trj) + 1]] <- data.table(species = spn, structure = st, data = dm, iter = i, year = yrs,
      est = f$report$SSB / f$refpts[["SSBmsy"]], true = ti[match(yrs, year), B_Bmsy])
    if (i %% 10 == 0 && ix) { cat(spn, "iteration", i, "done\n"); flush.console() }
  }
  res <- rbindlist(out); res[, `:=`(err_BB0 = BB0_est / BB0_true - 1, err_BBmsy = BBmsy_est / BBmsy_true - 1)]
  fwrite(res, sprintf("/home/claude/results/flacc_design50_%s.csv", spn))
  fwrite(rbindlist(trj), sprintf("/home/claude/results/flacc_design50_%s_trj.csv", spn))
  print(res[, .(median_err_BBmsy = round(median(err_BBmsy), 3), MARE_BBmsy = round(median(abs(err_BBmsy)), 3),
                q10 = round(quantile(err_BBmsy, 0.1), 3), q90 = round(quantile(err_BBmsy, 0.9), 3),
                runaway_refits = sum(refit), not_conv = sum(maxgrad > 0.1), median_secs = median(secs), n = .N), by = .(species, structure, data)])
}
