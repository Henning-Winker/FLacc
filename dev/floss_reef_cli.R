# FLacc catch + length + index on the FLOSS reef growth-type-group OMs (same simulations as floss_reef_cl.R),
# true life history, annual model: fleet lengths (pooled, continuous), survey lengths (at its timing), CPUE by
# fleet (biomass, mid-year) and the survey index (numbers). ngtg 1 and 13.
.libPaths(c("/root/claude-science-work/claude-042486f3/.cache/Rlib", .libPaths()))
suppressPackageStartupMessages({library(FLCore); library(FLOSS); library(data.table)})
suppressMessages(pkgload::load_all("/home/claude/flacc", quiet = TRUE, export_all = FALSE))
source("/home/claude/flacc/dev/floss_reef.R")
SPP <- if (exists("RUN_SPP")) RUN_SPP else c("lutjanus_bohar", "lethrinus_mahsena", "siganus_sutor")
out <- list(); trj <- list()
for (spn in SPP) {
  sim <- readRDS(sprintf("/root/claude-science-work/claude-042486f3/.cache/reef_gtg_%s.rds", spn))
  rp <- sim$data$refpts; tr <- as.data.table(sim$data$truth)
  for (i in 1:5) {
    dat <- floss_flacc_data(sim, i)
    fits <- list()
    for (ng in c(13, 1)) fits[[as.character(ng)]] <- tryCatch(fit_flacc(dat, settings = list(ngtg = ng)),
      error = function(e) { message(spn, " ", i, " ", ng, ": ", conditionMessage(e)); NULL })
    # a large-stock (runaway) solution: refit from the other fit's estimates
    for (ng in c("1", "13")) { o <- setdiff(c("1", "13"), ng)
      if (isTRUE(fits[[ng]]$runaway) && !is.null(fits[[o]]) && !isTRUE(fits[[o]]$runaway)) {
        message(spn, " iter ", i, " ngtg ", ng, ": runaway, refit from the ngtg ", o, " estimates")
        fits[[ng]] <- fit_flacc(dat, settings = list(ngtg = as.numeric(ng)), start = fits[[o]]$par); fits[[ng]]$refit <- TRUE } }
    for (ng in c(1, 13)) {
      f <- fits[[as.character(ng)]]
      if (is.null(f)) next
      ny <- length(dat$years); ti <- tr[iter == i]
      out[[length(out) + 1]] <- data.table(species = spn, data = "catch + length + index", iter = i, ngtg = ng, secs = round(f$time[["total"]], 1),
        conv = f$opt$convergence, maxgrad = signif(f$maxgrad, 2), runaway = isTRUE(f$runaway), refit = isTRUE(f$refit),
        BB0_est = f$report$SSB[ny] / f$report$SSB0, BB0_true = ti[year == max(dat$years), ssb] / rp$B0,
        BBmsy_est = f$report$SSB[ny] / f$refpts[["SSBmsy"]], BBmsy_true = ti[year == max(dat$years), B_Bmsy])
      trj[[length(trj) + 1]] <- data.table(species = spn, data = "catch + length + index", iter = i, ngtg = ng, year = dat$years,
        est = f$report$SSB / f$refpts[["SSBmsy"]], true = ti[match(dat$years, year), B_Bmsy])
      print(tail(out, 1)[[1]][, .(species, iter, ngtg, secs, conv, BBmsy_est, BBmsy_true)]); flush.console()
    }
  }
}
res <- rbindlist(out)
res[, `:=`(err_BB0 = BB0_est / BB0_true - 1, err_BBmsy = BBmsy_est / BBmsy_true - 1)]
fwrite(res, "/home/claude/results/flacc_reef_gtg_catch_length_index.csv")
fwrite(rbindlist(trj), "/home/claude/results/flacc_reef_gtg_catch_length_index_trj.csv")
print(res[, .(median_err_BBmsy = round(median(err_BBmsy), 3), median_abs_BBmsy = round(median(abs(err_BBmsy)), 3),
              median_secs = median(secs), n = .N), by = .(species, ngtg)])
