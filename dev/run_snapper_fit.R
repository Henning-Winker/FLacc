# Fit FLacc to BioProcDyn snapper iterations with ngtg 1 and 13; time and compare with truth.
# Needs the saved data list `snap` (see snapper_bioprocdyn.R) at Sys.getenv("SNAP_RDS").
suppressPackageStartupMessages({library(FLCore); library(FLacc)})
snap <- readRDS(Sys.getenv("SNAP_RDS"))
src <- readLines(Sys.getenv("SNAP_FUNS", "dev/snapper_bioprocdyn.R")); i0 <- grep("^snapper_data <- function", src)
eval(parse(text = src[i0:length(src)]))

run_fits <- function(iters = 1:5, ngtgs = c(1, 13), ...) {
  out <- list()
  for (i in iters) for (ng in ngtgs) {
    dat <- snapper_data(snap, i)
    f <- fit_flacc(dat, settings = list(ngtg = ng, ...))
    tr <- truth_snapper(snap, i); ny <- length(dat$years)
    out[[length(out) + 1]] <- data.frame(
      iter = i, ngtg = ng, t_total_s = round(f$time[["total"]], 2), t_optim_s = round(f$time[["optim"]], 2),
      conv = f$opt$convergence, maxgrad = signif(f$maxgrad, 2),
      SSB_SSB0_est = round(f$report$SSB[ny] / f$report$SSB0, 3), SSB_SSB0_true = round(tr[["SSB_SSB0"]], 3),
      SSB_SSBmsy_est = round(f$report$SSB[ny] / f$refpts[["SSBmsy"]], 3), SSB_SSBmsy_true = round(tr[["SSB_SSBmsy"]], 3))
  }
  do.call(rbind, out)
}
