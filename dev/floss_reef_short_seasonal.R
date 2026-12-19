# Short catch series for the seasonal rabbitfish (4 seasons, fleet lengths by quarter): data from FIRST, catch +
# length + index, true life history, one growth group; equilibrium starts against the spin-up (settings$spinup).
.libPaths(c("/root/claude-science-work/claude-042486f3/.cache/Rlib", .libPaths()))
suppressPackageStartupMessages({library(FLCore); library(FLOSS); library(data.table)})
suppressMessages(pkgload::load_all("/home/claude/flacc", quiet = TRUE))
source("/home/claude/flacc/dev/floss_reef.R")
RUN_NSIM <- 0; RUN_SPP <- character(0)      # design50 helpers (build) without its loop
src <- readLines("/home/claude/flacc/dev/floss_reef_design50.R"); k <- grep("^for \\(spn in SPP\\)", src)[1]
eval(parse(text = src[1:(k - 1)]))
FIRST <- if (exists("RUN_FIRST")) RUN_FIRST else 2001
ITERS <- if (exists("RUN_ITERS")) RUN_ITERS else 1:50
spn <- "siganus_sutor"
cut_sim <- function(sim, first) { for (n in c("catch", "cpue", "survey", "lfd")) sim$data[[n]] <- sim$data[[n]][sim$data[[n]]$year >= first, ]; sim }
cfg <- list(full = list(cut = FALSE, set = list()), unfished = list(cut = TRUE, set = list(init = "unfished")),
            initF = list(cut = TRUE, set = list(init = "F")), initF_early = list(cut = TRUE, set = list(init = "F", early_devs = 8)),
            spinup = list(cut = TRUE, set = list(spinup = TRUE)))
if (exists("RUN_CFG")) cfg <- cfg[RUN_CFG]
sim <- readRDS(file.path(CACHE, sprintf("reef_gtg_%s_n50.rds", spn))); simc <- cut_sim(sim, FIRST); tr <- as.data.table(sim$data$truth)
out <- list(); trj <- list()
for (i in ITERS) for (kc in names(cfg)) {
  b <- build(if (cfg[[kc]]$cut) simc else sim, i, "seasonal", TRUE)
  f <- tryCatch(suppressWarnings(fit_flacc(b$data, settings = c(b$settings, list(ngtg = 1), cfg[[kc]]$set), se = FALSE)),
                error = function(e) { message(i, " ", kc, ": ", conditionMessage(e)); NULL })
  if (is.null(f)) next
  dy <- flacc_data_years(f); SSBd <- f$report$SSB[dy]; yrs <- b$data$years; ny <- length(yrs); ti <- tr[iter == i]
  out[[length(out) + 1]] <- data.table(species = spn, config = kc, iter = i, conv = f$opt$convergence, maxgrad = signif(f$maxgrad, 2),
    runaway = isTRUE(f$runaway), secs = round(f$time[["total"]], 1), spin_n = f$data$spin_n %||% 0,
    BBmsy_first_est = SSBd[1] / f$refpts[["SSBmsy"]], BBmsy_first_true = ti[year == min(yrs), B_Bmsy],
    BBmsy_est = SSBd[ny] / f$refpts[["SSBmsy"]], BBmsy_true = ti[year == max(yrs), B_Bmsy])
  trj[[length(trj) + 1]] <- data.table(species = spn, config = kc, iter = i, year = yrs, est = SSBd / f$refpts[["SSBmsy"]], true = ti[match(yrs, year), B_Bmsy])
}
res <- rbindlist(out); res[, err_BBmsy := BBmsy_est / BBmsy_true - 1][, err_first := BBmsy_first_est / BBmsy_first_true - 1]
TAG <- if (exists("OUT_TAG")) paste0("_", OUT_TAG) else ""
fwrite(res, sprintf("/home/claude/results/flacc_reef_short_seasonal%s.csv", TAG))
fwrite(rbindlist(trj), sprintf("/home/claude/results/flacc_reef_short_seasonal%s_trj.csv", TAG))
print(res[, .(median_err_last = round(median(err_BBmsy), 3), median_abs_last = round(median(abs(err_BBmsy)), 3),
              median_err_first = round(median(err_first), 3), runaways = sum(runaway), maxgrad_gt01 = sum(maxgrad > 0.1), n = .N), by = .(species, config)])
