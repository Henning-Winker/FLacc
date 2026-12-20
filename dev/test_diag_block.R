# Dry run of the guide's shared diagnostics / plots / forecast block on one fit: what works, how long it takes.
suppressPackageStartupMessages({library(FLCore); library(ggplot2); library(ss3diags2)})
suppressMessages(pkgload::load_all("/home/claude/flacc", quiet = TRUE))
fit <- readRDS(get0("DIAG_FIT", ifnotfound = "/home/claude/flacc/guide/fits/emperor_full.rds"))
if (is.null(fit$obj)) fit <- update_flacc(fit, start = "fit", se = TRUE)   # rebuild the TMB object if it was stripped
out <- list()
tm <- function(lab, expr) {
  t0 <- Sys.time(); r <- tryCatch(expr, error = function(e) e); s <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  ok <- !inherits(r, "error")
  if (ok && inherits(r, "ggplot")) ok <- !inherits(tryCatch(ggplot_build(r), error = function(e) e), "error")
  cat(sprintf("%-34s %-5s %6.1f s  %s\n", lab, if (ok) "ok" else "FAIL", s, if (!ok) substr(conditionMessage(r), 1, 110) else ""))
  out[[lab]] <<- r; invisible(r)
}
tm("flacc_check", capture.output(flacc_check(fit)))
tm("flacc_recdev_check", flacc_recdev_check(fit))
tm("plot_index_flacc", plot_index_flacc(fit)); tm("plot_runs index", plot_runs_flacc(fit, "index"))
tm("plot_mlen_flacc", plot_mlen_flacc(fit)); tm("plot_runs mlen", plot_runs_flacc(fit, "mlen"))
tm("plot_comps_flacc", plot_comps_flacc(fit)); tm("plot_resid_flacc", plot_resid_flacc(fit))
tm("plot_ridges_flacc", plot_ridges_flacc(fit)); tm("plot_bubble_flacc", plot_bubble_flacc(fit))
tm("plot_trj_flacc", plot_trj_flacc(fit)); tm("plot_kobe_flacc", plot_kobe_flacc(fit)); tm("plot_sel_flacc", plot_sel_flacc(fit))
tm("plot_eqcurves_flacc", plot_eqcurves_flacc(fit)); tm("plot_dynB0_flacc", plot_dynB0_flacc(fit)); tm("plot_cohort_flacc", plot_cohort_flacc(fit))
tm("plot_fapic_flacc", plot_fapic_flacc(fit)); tm("plot_catch_flacc", plot_catch_flacc(fit)); tm("plot_vb_flacc", plot_vb_flacc(fit))
tm("plot_partial_impact", plot_partial_impact(fit)); tm("plot_waterfall_flacc", plot_waterfall_flacc(fit))
tm("plot_sexratio_flacc", plot_sexratio_flacc(fit))
ro <- tm("flacc_retro", flacc_retro(fit, peels = 0:5, fast = TRUE, cores = 2))
if (!inherits(ro, "error")) {
  rr <- tm("flacc2ss3rep", lapply(Filter(Negate(is.null), ro), flacc2ss3rep))
  tm("ss3_mohn", ss3_mohn(rr)); tm("ss3plot_retro", ss3plot_retro(ss3_retro(rr)))
  tm("hindcast index", ss3plot_hcxval(ss3_hindcast(rr))); tm("hindcast len", ss3plot_hcxval(ss3_hindcast(rr, "len")))
  tm("ss3_hcxval MASE", ss3_mase(ss3_hindcast(rr)))
}
tm("flacc_jitter n6", flacc_jitter(fit, n = 6, fast = TRUE, cores = 2))
lr0 <- fit$opt$par[["log_R0"]] %||% log(fit$report$R0)
tm("flacc_profile R0", flacc_profile(fit, "R0", values = exp(lr0 + seq(-0.4, 0.4, by = 0.1)), fast = TRUE, cores = 2))
pj <- tm("flacc_project", flacc_project(fit, fmsy = c(0, 0.5, 0.75, 1, 1.25), nyears = 10))
if (!inherits(pj, "error")) {
  tm("plot_flacc_projection", plot_flacc_projection(pj)); tm("flacc_fwdtable", flacc_fwdtable(pj))
  km <- tm("flacc_kobematrix", flacc_kobematrix(pj)); if (!inherits(km, "error")) tm("plot_flacc_kobematrix", plot_flacc_kobematrix(km))
}
saveRDS(out[c("ss3_mohn", "flacc_fwdtable", "flacc_jitter n6")], "/root/claude-science-work/claude-042486f3/.cache/diag_block_check.rds")
