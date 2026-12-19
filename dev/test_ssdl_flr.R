# ssdl_to_flr() / flr_to_ssdl(): both routes give the same model (objective at the start values).
suppressPackageStartupMessages(library(FLCore)); suppressMessages(pkgload::load_all("/home/claude/flacc", quiet = TRUE))
same_model <- function(d1, d2, st = list(ngtg = 1)) {
  b1 <- fit_flacc(d1, st, build_only = TRUE); b2 <- fit_flacc(d2, st, build_only = TRUE)
  c(same_pars = identical(names(b1$p0), names(b2$p0)), diff = b1$obj$fn(b1$p0) - b2$obj$fn(b1$p0))
}
tpl <- "/home/claude/flaccapp/inst/app/templates/emperor"
x <- read_ssdl(file.path(tpl, "Catches.csv"), file.path(tpl, "Lengths.csv"), index = file.path(tpl, "Index.csv"),
               lh = file.path(tpl, "Life history file.csv"), h = 0.647, sigR = 0.466, tmax = 23)
fl <- ssdl_to_flr(x); cat("FLR classes:", class(fl$catch), class(fl$lfd), class(fl$indices), class(fl$lhpar), "\n")
d_flr <- do.call(flacc_data, unclass(fl))
print(same_model(x$data, d_flr))
out <- file.path(tempdir(), "em_back"); flr_to_ssdl(fl, out)
y <- read_ssdl(file.path(out, "Catches.csv"), file.path(out, "Lengths.csv"), index = file.path(out, "Index.csv"),
               lh = file.path(out, "Life history file.csv"), h = 0.647, sigR = 0.466, tmax = 23)
print(same_model(x$data, y$data))
d <- "/tmp/ssdl/SS-DL-tool/Example data files"
z <- read_ssdl(file.path(d, "Catches.csv"), file.path(d, "Lengths.csv"), index = file.path(d, "Index.csv"), lh = file.path(d, "Life history file.csv"))
fz <- ssdl_to_flr(z); cat("two sexes: lhpar", class(fz$lhpar), names(fz$lhpar), "| lfd units", dimnames(fz$lfd[[1]])$unit, "\n")
print(same_model(z$data, do.call(flacc_data, unclass(fz))))
