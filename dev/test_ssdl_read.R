# read_ssdl()/write_ssdl(): emperor round trip (same model as the direct inputs) and SS-DL's own example files.
suppressPackageStartupMessages(library(FLCore)); suppressMessages(pkgload::load_all("/home/claude/flacc", quiet = TRUE))
em <- readRDS("/home/claude/flacc/inst/extdata/emperor.rds"); inp <- em$inputs
tmp <- file.path(tempdir(), "em_ssdl"); f <- write_ssdl(inp, tmp); print(basename(f))
x <- read_ssdl(file.path(tmp, "Catches.csv"), file.path(tmp, "Lengths.csv"), index = file.path(tmp, "Index.csv"),
               lh = file.path(tmp, "Life history file.csv"), h = inp$lhpar$s, sigR = inp$lhpar$sigR, tmax = inp$lhpar$tmax,
               sel_fun = inp$sel_fun, ess = inp$ess)
print(x)
b1 <- fit_flacc(do.call(flacc_data, inp), list(ngtg = 1), build_only = TRUE); b2 <- fit_flacc(x$data, x$settings, build_only = TRUE)
cat("same parameters:", identical(names(b1$p0), names(b2$p0)), " objective difference at start:", b1$obj$fn(b1$p0) - b2$obj$fn(b1$p0), "\n")
f2 <- suppressWarnings(fit_flacc(x$data, x$settings, se = FALSE)); r <- f2$report
cat("emperor via SS-DL files: SSB/SSB0", round(tail(r$SSB, 1) / r$SSB0, 3), " truth", round(tail(em$truth$B_B0, 1), 3), " maxgrad", signif(f2$maxgrad, 2), "\n")
d <- "/tmp/ssdl/SS-DL-tool/Example data files"
y <- read_ssdl(file.path(d, "Catches.csv"), file.path(d, "Lengths.csv"), index = file.path(d, "Index.csv"), lh = file.path(d, "Life history file.csv"))
print(y)
f3 <- suppressWarnings(fit_flacc(y$data, y$settings, se = FALSE)); r <- f3$report
cat("SS-DL example: SSB/SSB0 last year", round(tail(r$SSB, 1) / r$SSB0, 3), " maxgrad", signif(f3$maxgrad, 2), " secs", round(f3$time, 1), "\n")
