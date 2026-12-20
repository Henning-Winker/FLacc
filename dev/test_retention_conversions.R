# ss3rep_to_flacc(retention = TRUE), the new default: which SS3 runs have retention, and how conversion and fit change.
# Stocks without SS3 retention must convert to the identical model (objective at the start values equal).
suppressPackageStartupMessages(library(FLCore)); suppressMessages(pkgload::load_all("/home/claude/flacc", quiet = TRUE))
fw <- "/home/claude/flaccworld"
reps <- list(
  sol_274 = readRDS(file.path(fw, "sol_274/data/sol.27.4.rds")),
  her_2532 = readRDS(file.path(fw, "her_2532/data/her.27.25-2932.rds")),
  phk_pac = { e <- new.env(); load(file.path(fw, "phk_pac/data/ss3phk.rda"), envir = e); get(ls(e)[1], e) },
  ank_78abd = readRDS("/home/claude/flacc/inst/extdata/ank_78abd/ank.27.78abd.rds"))
for (k in c("bsh_natl", "sma_natl", "hke_1718", "ss3simple")) {
  f <- list.files(file.path(fw, k, "data"), pattern = "\\.(rds|rda)$", full.names = TRUE)[1]
  if (is.na(f)) next
  reps[[k]] <- if (grepl("rda$", f)) { e <- new.env(); load(f, envir = e); get(ls(e)[1], e) } else readRDS(f)
}
out <- do.call(rbind, lapply(names(reps), function(k) {
  rep <- reps[[k]]
  has_ret <- any(grepl("^Retain_L_infl_", rep$parameters$Label))
  obj <- function(ret) tryCatch({
    x <- ss3rep_to_flacc(rep, sel_form = "ss3", retention = ret, verbose = FALSE)
    b <- fit_flacc(x$data, x$settings, sel_fixed = x$sel_fixed, sel_init = x$sel_init, start = x$start, build_only = TRUE)
    c(obj = b$obj$fn(b$p0), npar = length(b$p0), ngears = length(x$data$gears))
  }, error = function(e) { message(k, " retention=", ret, ": ", conditionMessage(e)); c(obj = NA, npar = NA, ngears = NA) })
  a <- obj(FALSE); b <- obj(TRUE)
  data.frame(stock = k, ss3_retention = has_ret, obj_old = a[["obj"]], obj_new = b[["obj"]], same = isTRUE(all.equal(a[["obj"]], b[["obj"]])),
             gears_old = a[["ngears"]], gears_new = b[["ngears"]])
}))
print(out, row.names = FALSE)
write.csv(out, "/home/claude/results/flacc_retention_conversions.csv", row.names = FALSE)
