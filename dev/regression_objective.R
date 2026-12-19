# Regression of the settings redesign: rebuild each saved FLaccWorld fit with the current FLacc code (no fitting) and
# evaluate the objective at the fit's estimates; it must equal the saved objective.
.libPaths(c("/root/claude-science-work/claude-042486f3/.cache/Rlib", .libPaths()))
suppressPackageStartupMessages({library(FLCore); library(data.table)})
suppressMessages(pkgload::load_all("/home/claude/flacc", quiet = TRUE))
W <- "/home/claude/flaccworld"
files <- c(Sys.glob(file.path(W, "*/output/fits/guide/f[012].rds")), Sys.glob(file.path(W, "*/output/fits/guide/fit.rds")),
           Sys.glob(file.path(W, "sol_274/output/fits/fit_*.rds")))
out <- rbindlist(lapply(files, function(f) {
  fit <- readRDS(f); if (!inherits(fit, "flacc_fit")) return(NULL)
  t0 <- Sys.time()
  r <- tryCatch({
    b <- suppressMessages(fit_flacc(fit$data, fit$settings, sel_fixed = fit$args$sel_fixed, sel_init = fit$args$sel_init,
                                    map = fit$args$map, start = fit$par, build_only = TRUE))
    as.numeric(b$obj$fn(b$obj$par))
  }, error = function(e) { message(basename(dirname(dirname(dirname(f)))), "/", basename(f), ": ", conditionMessage(e)); NA_real_ })
  data.table(stock = basename(dirname(dirname(dirname(dirname(f))))) , fit = basename(f), saved = fit$opt$objective, rebuilt = r,
             diff = r - fit$opt$objective, secs = round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1))
}))
out[stock == "", stock := basename(dirname(dirname(dirname(files[1]))))]
print(out, digits = 10)
fwrite(out, "/home/claude/results/flacc_regression_objective.csv")
