# Real-data check of the spin-up: hake GSA 17-18 (SS3 2024 assessment, 1970-2024) cut to start in CUT, FLacc's SS3
# approximation (selectivity fixed at SS3's) with different starts, against the full-series FLacc fit and SS3.
.libPaths(c("/root/claude-science-work/claude-042486f3/.cache/Rlib", .libPaths()))
suppressPackageStartupMessages({library(FLCore); library(data.table)})
suppressMessages(pkgload::load_all("/home/claude/flacc", quiet = TRUE))
W <- "/home/claude/flaccworld/hke_1718"; CUT <- if (exists("RUN_CUT")) RUN_CUT else 2005
rep <- readRDS(file.path(W, "data/hke.37.17-18.rds"))
inp1 <- flacc_input(rep, type = "ss3rep", sel_form = "ss3", sel = "fixed", verbose = FALSE)
dq <- function(l) rep$derived_quants[l, "Value"]
ts3 <- rep$timeseries[rep$timeseries$Era == "TIME", ]; ts3 <- aggregate(SpawnBio ~ Yr, ts3, sum)
ss3 <- setNames(ts3$SpawnBio / dq("SSB_Virgin"), ts3$Yr)
cutinp <- function(inp, first) {
  cu <- flacc_cut_years(inp$data, first, settings = inp$settings)
  inp$data <- cu$data; inp$settings <- cu$settings
  for (g in names(inp$sel_devs)) inp$sel_devs[[g]] <- lapply(inp$sel_devs[[g]], function(v) {
    nm <- suppressWarnings(as.numeric(names(v))); if (all(is.finite(nm))) v[nm >= first] else v })
  inp$start <- NULL                     # SS3's R0 and deviations by year do not fit the cut years
  inp
}
ic <- cutinp(inp1, CUT); ny <- length(ic$data$years)
base <- list(Finit = NULL, early_devs = 0, bias_adj_init = NULL, catch_eq_sd = NULL)
ceq <- matrix(ic$data$C[1, ], 1)             # equilibrium catch = first-year catch by fleet (SS-DL / SS3 style)
cfgs <- list(
  "unfished"                     = list(data = list(C_eq = NULL), set = c(base, list(init = "unfished"))),
  "init F by fleet (eq catch)"   = list(data = list(C_eq = ceq), set = c(base, list(init = "eqcatch"))),
  "init F + early devs (SS3)"    = list(data = list(C_eq = ceq), set = c(base[-2], list(init = "eqcatch", early_devs = max(ic$data$biol$ages) - 1))),
  "spin-up"                      = list(data = list(C_eq = NULL), set = c(base, list(init = "unfished", spinup = TRUE))))
f_full <- tryCatch(readRDS(file.path(W, "output/fits/guide/f1.rds")), error = function(e) NULL)
if (is.null(f_full)) f_full <- fit_flacc_input(inp1, sel_devs = "fixed", se = FALSE)
yy <- c(CUT, 2010, 2024)
rows <- list(data.table(model = "SS3 (1970-2024)", t(round(ss3[as.character(yy)], 3))),
             data.table(model = "FLacc full (1970-2024)", t(round(setNames(f_full$report$SSB[match(yy, f_full$data$years)] / f_full$report$SSB0, yy), 3))))
for (k in names(cfgs)) {
  i2 <- ic; i2$data$C_eq <- cfgs[[k]]$data$C_eq
  st <- modifyList(i2$settings, cfgs[[k]]$set, keep.null = TRUE)
  i2$settings <- st
  t0 <- Sys.time()
  f <- tryCatch(suppressWarnings(fit_flacc_input(i2, sel_devs = "fixed", se = FALSE)), error = function(e) { message(k, ": ", conditionMessage(e)); NULL })
  if (is.null(f)) next
  r <- f$report$SSB[match(yy, f$data$years)] / f$report$SSB0
  rows[[length(rows) + 1]] <- data.table(model = paste0("FLacc from ", CUT, ": ", k), t(round(setNames(r, yy), 3)),
    conv = f$opt$convergence, maxgrad = signif(f$maxgrad, 2), spin_n = f$data$spin_n %||% 0, secs = round(as.numeric(difftime(Sys.time(), t0, units = "secs"))))
}
res <- rbindlist(rows, fill = TRUE); setnames(res, as.character(yy), paste0("SSB/SSB0 ", yy))
fwrite(res, sprintf("/home/claude/results/flacc_hke1718_cut%d_spinup.csv", CUT)); print(res)
