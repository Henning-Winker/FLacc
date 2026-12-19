# Short catch series: FLacc on the FLOSS reef growth-morph OMs with the catch (and all data) starting in FIRST,
# against the full series, with different initial states:
#   unfished      equilibrium unfished in the first year (default)
#   initF         equilibrium at an estimated initial F (settings init = "F")
#   initF_early   as initF, plus deviations of the initial numbers at age (early_devs, SS3 early deviations)
# catch + length + index, true life history, one growth group, annual.
.libPaths(c("/root/claude-science-work/claude-042486f3/.cache/Rlib", .libPaths()))
suppressPackageStartupMessages({library(FLCore); library(FLOSS); library(data.table)})
suppressMessages(pkgload::load_all("/home/claude/flacc", quiet = TRUE))
source("/home/claude/flacc/dev/floss_reef.R")
FIRST <- if (exists("RUN_FIRST")) RUN_FIRST else 2001
SPP <- if (exists("RUN_SPP")) RUN_SPP else "lutjanus_bohar"
cut_sim <- function(sim, first) {
  if (length(first) == 1) first <- c(catch = first, cpue = first, survey = first, lfd = first)
  for (n in c("catch", "cpue", "survey", "lfd")) sim$data[[n]] <- sim$data[[n]][sim$data[[n]]$year >= first[[n]], ]
  sim
}
# lagged data (Med pattern): catch and indices from LAG_FIRST[1], lengths from LAG_FIRST[2]
LAG <- if (exists("LAG_FIRST")) LAG_FIRST else c(1991, 2005)
lag_cut <- c(catch = LAG[1], cpue = LAG[1], survey = LAG[1], lfd = LAG[2])
cfg <- list(full = list(cut = FALSE, set = list()),
            unfished = list(cut = TRUE, set = list(init = "unfished")),
            initF = list(cut = TRUE, set = list(init = "F")),
            initF_early = list(cut = TRUE, set = list(init = "F", early_devs = 8)),
            initF_early_all = list(cut = TRUE, set = list(init = "F", early_devs = 99)),
            spinup = list(cut = TRUE, set = list(spinup = list(years = "auto", start = "unfished"))),
            spinup_F = list(cut = TRUE, set = list(spinup = list(years = "auto", start = "F"))),
            lag_unfished = list(cut = "lag", set = list(init = "unfished")),
            lag_initF = list(cut = "lag", set = list(init = "F")),
            lag_initF_early = list(cut = "lag", set = list(init = "F", early_devs = 8)),
            lag_spinup = list(cut = "lag", set = list(spinup = TRUE)),
            # SS-DL-style set-ups (flacc_ssdl_settings)
            ssdl = list(cut = TRUE, set = list(preset = "ssdl")),
            ssdl_eq = list(cut = TRUE, eq = TRUE, set = list(preset = "ssdl")),
            ssdl_eq_rec = list(cut = TRUE, eq = TRUE, set = list(preset = "ssdl", rec_devs = "penalised")),
            catch_free = list(cut = TRUE, nocatch = TRUE, set = list(catch_free = TRUE, sigmaF = 0.3)),
            catch_free_spinup = list(cut = TRUE, nocatch = TRUE, set = list(catch_free = TRUE, sigmaF = 0.3, spinup = TRUE)))
if (exists("RUN_CFG")) cfg <- cfg[RUN_CFG]
out <- list(); trj <- list()
for (spn in SPP) {
  sim <- readRDS(sprintf("/root/claude-science-work/claude-042486f3/.cache/reef_gtg_%s%s.rds", spn, if (exists("SIM_SUFFIX")) SIM_SUFFIX else "_n50"))
  simc <- cut_sim(sim, FIRST); siml <- cut_sim(sim, lag_cut); rp <- sim$data$refpts; tr <- as.data.table(sim$data$truth)
  for (i in (if (exists("ITERS")) ITERS else 1:50)) for (k in names(cfg)) {
    dat <- floss_flacc_data(if (identical(cfg[[k]]$cut, "lag")) siml else if (isTRUE(cfg[[k]]$cut)) simc else sim, i)
    if (isTRUE(cfg[[k]]$eq)) dat$C_eq <- matrix(dat$C[1, ], 1)          # SS-DL: equilibrium catch = first year's catch by fleet
    if (isTRUE(cfg[[k]]$nocatch)) dat$C[] <- 0
    st <- cfg[[k]]$set; if (identical(st$early_devs, 99)) st$early_devs <- max(dat$biol$ages) - 1
    f <- tryCatch(suppressWarnings(fit_flacc(dat, settings = c(list(ngtg = 1), st), se = FALSE)),
                  error = function(e) { message(spn, " ", i, " ", k, ": ", conditionMessage(e)); NULL })
    if (is.null(f)) next
    dy <- flacc_data_years(f); SSBd <- f$report$SSB[dy]
    yrs <- dat$years; ny <- length(yrs); ti <- tr[iter == i]
    out[[length(out) + 1]] <- data.table(species = spn, config = k, iter = i, first = min(yrs), conv = f$opt$convergence,
      maxgrad = signif(f$maxgrad, 2), runaway = isTRUE(f$runaway), secs = round(f$time[["total"]], 1),
      BBmsy_first_est = SSBd[1] / f$refpts[["SSBmsy"]], BBmsy_first_true = ti[year == min(yrs), B_Bmsy],
      BBmsy_est = SSBd[ny] / f$refpts[["SSBmsy"]], spin_n = f$data$spin_n %||% 0, BBmsy_true = ti[year == max(yrs), B_Bmsy])
    trj[[length(trj) + 1]] <- data.table(species = spn, config = k, iter = i, year = yrs,
      est = SSBd / f$refpts[["SSBmsy"]], true = ti[match(yrs, year), B_Bmsy])
  }
}
res <- rbindlist(out); res[, err_BBmsy := BBmsy_est / BBmsy_true - 1][, err_first := BBmsy_first_est / BBmsy_first_true - 1]
TAG <- if (exists("OUT_TAG")) paste0("_", OUT_TAG) else ""
fwrite(res, sprintf("/home/claude/results/flacc_reef_short_series%s.csv", TAG))
fwrite(rbindlist(trj), sprintf("/home/claude/results/flacc_reef_short_series%s_trj.csv", TAG))
print(res[, .(median_err_last = round(median(err_BBmsy), 3), median_abs_last = round(median(abs(err_BBmsy)), 3),
              median_err_first = round(median(err_first), 3), runaways = sum(runaway), n = .N), by = .(species, config)])
