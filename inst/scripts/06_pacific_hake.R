# ==================================================================================================================
# FLacc case study: Pacific hake: age-based FLacc from the SS3 assessment
# Time-varying selectivity at age, an acoustic survey and recruitment variability
#
# Step-by-step script of the FLacc user guide page https://henning-winker.github.io/FLacc/age-based/pacific-hake.html
# The data ship with FLacc: system.file("extdata", ..., package = "FLacc"). Run the steps in order; the
# longer ones (fits, retrospectives, forecasts) take seconds to a few minutes.
# Made from guide/age-based/pacific-hake.qmd by dev/make_case_scripts.py; edit the page, not this file.
# ==================================================================================================================

# The 2019 Pacific hake assessment (US-Canada, SS3 3.30.14) as stored in ss3diags2 (data(ss3phk)): 1966-2019, one
# sex, ages 0-20, a fishery and an acoustic survey with age compositions only, empirical weight at age, fishery
# selectivity varying by year (SS3 age pattern 17 with additive deviations 1991-2019), Dirichlet-multinomial
# weighting, steepness estimated with a beta prior and recruitment deviations with sigmaR 1.4. New in FLacc for it:
#
#  - ageing error by observation: SS3 uses 45 ageing error definitions, one per year of age data, to follow the
# strong cohorts; FLacc takes a named list of ageing error matrices (flacc_data(ageing_error = list(...))) and each
# age composition names its own;
#  - additive selectivity deviations (SS3 _DEVadd_, dev_link 2): P(y) = P + dev(y) x se in the deviation years
# (FLacc had the random walk only);
#  - SS3 age pattern 17 with -1000 at any age (zero selectivity there; the survey selects from age 2);
#  - initial-age deviations without bias adjustment and with their own plus-group deviation, as SS3;
#  - SS3's addtocomp (a constant added to the observed and expected proportions), the full beta prior on
# steepness, SS3's bounds on ln(theta), and the DM parameters and effective sample sizes of this older SS3 report;
#  - weight at age rebuilt from the report (the wtatage table is not in this r4ss output): catch and stock weight
# from SS3's body weight at age by year, and fecundity as maturity x weight with maturity solved from SS3's SSB
# (exact to 3e-6).
suppressPackageStartupMessages({
  library(FLCore); library(ggplotFL); library(FLRef); library(FLacc); library(ss3diags2)
  library(ggplot2); library(data.table); library(patchwork)
})
th <- theme_bw(base_size = 10) + theme(panel.grid.minor = element_blank())

# ------------------------------------------------------------------------------------------------------------------
# Step 1: SS3
# ------------------------------------------------------------------------------------------------------------------
# The SS3 report (r4ss::SS_output()) as stored in ss3diags2 (copied to FLacc, extdata/phk_pac/):
e <- new.env(); load(system.file("extdata", "phk_pac/ss3phk.rda", package = "FLacc"), envir = e); rep <- e$ss3phk
dq <- rep$derived_quants[, "Value", drop = FALSE]   # SS3 derived quantities
ey <- rep$endyr
c(SS3 = rep$SS_versionshort %||% substr(rep$SS_version, 1, 12), years = paste(rep$startyr, ey, sep = "-"), sexes = rep$nsexes,
  ages = paste0("0-", rep$accuage), fleets = sum(rep$fleet_type <= 2), surveys = sum(rep$fleet_type == 3))

# SS3's status in the last year:
knitr::kable(data.table(quantity = c("SSB0", paste("SSB", ey), "SSB/SSB0", "SSB/SSBmsy", "SSBmsy/SSB0"),
                        SS3 = signif(c(dq["SSB_Virgin", 1], dq[paste0("SSB_", ey), 1], dq[paste0("SSB_", ey), 1] / dq["SSB_Virgin", 1],
                                       dq[paste0("SSB_", ey), 1] / dq["SSB_MSY", 1], dq["SSB_MSY", 1] / dq["SSB_Virgin", 1]), 4)))

# Index fits and runs tests of SS3 (ss3diags2):
ss3plot_indices(ss3_indices(rep), fit = ss3_indices(rep, what = "exp"))

ss3plot_runs(rep)

# ------------------------------------------------------------------------------------------------------------------
# Step 2: FLacc
# ------------------------------------------------------------------------------------------------------------------

# ------------------------------------------------------------------------------------------------------------------
# Step 3: Convert the SS3 report
# ------------------------------------------------------------------------------------------------------------------
# flacc_input() reads the SS3 report: data as SS3 used them (with SS3's sample sizes, SEs and ageing error), biology
# at SS3's estimates, SS3's selectivity forms and parameters (sel_form = "ss3"), and SS3's estimates of R0 and the
# recruitment deviations as start values. The notes list what it took from SS3:
inp <- flacc_input(rep, type = "ss3rep", sel_form = "ss3", comp_error = "dm")

# ------------------------------------------------------------------------------------------------------------------
# Step 4: The data
# ------------------------------------------------------------------------------------------------------------------
# The converted data are a flacc_data object: catch by fleet, indices, compositions by gear, biology. Always look at
# them before fitting: which years each source covers, and whether anything looks odd.
inp$data

plot(inp$data)

# ------------------------------------------------------------------------------------------------------------------
# Step 5: The settings
# ------------------------------------------------------------------------------------------------------------------
# The converter chose the model-wide settings from the SS3 run. flacc_spec() lists the parameter blocks that will be
# estimated, and the fleet table shows the choices per fleet, gear and index:
flacc_spec(inp$data, inp$settings)
flacc_fleets(inp$data, inp$settings)

# ------------------------------------------------------------------------------------------------------------------
# Step 6: Step 1: the SS3 approximation
# ------------------------------------------------------------------------------------------------------------------
# Selectivity (and its deviations by year) fixed at SS3's estimates; FLacc estimates R0, the recruitment deviations,
# F and the catchabilities:
inp1 <- flacc_input(rep, type = "ss3rep", sel_form = "ss3", sel = "fixed", comp_error = "dm", verbose = FALSE)
f1 <- fit_flacc_input(inp1, sel_devs = "fixed")
f1

# ------------------------------------------------------------------------------------------------------------------
# Step 7: Step 2: selectivity estimated
# ------------------------------------------------------------------------------------------------------------------
# The selectivity parameters (and deviations) that SS3 estimates are estimated as well: update_flacc() refits step 1
# with the changes: SS3's fixed values only (sel_fixed), SS3's estimates as start values (sel_init) and no map, so
# the selectivity parameters and deviations are estimated:
f2 <- update_flacc(f1, sel_fixed = inp$sel_fixed, sel_init = inp$sel_init, map = NULL)
f2

# ------------------------------------------------------------------------------------------------------------------
# Step 8: FLacc against SS3
# ------------------------------------------------------------------------------------------------------------------
# Unfished SSB, SSB in the last year and status:
d <- inp$data; ny <- length(d$years)
fits <- list("SS3 approximation" = f1, "selectivity estimated" = f2)
tab <- rbindlist(lapply(names(fits), function(m) {
  f <- fits[[m]]
  data.table(model = m, objective = round(f$opt$objective, 1), SSB0 = signif(f$report$SSB0, 5), SSB_last = signif(f$report$SSB[ny], 5),
             SSB_SSB0 = round(f$report$SSB[ny] / f$report$SSB0, 3), SSB_SSBmsy = round(f$report$SSB[ny] / f$refpts[["SSBmsy"]], 3),
             seconds = round(f$time[["total"]]))
}))
tab <- rbind(data.table(model = "SS3", SSB0 = signif(dq["SSB_Virgin", 1], 5), SSB_last = signif(dq[paste0("SSB_", ey), 1], 5),
                        SSB_SSB0 = round(dq[paste0("SSB_", ey), 1] / dq["SSB_Virgin", 1], 3),
                        SSB_SSBmsy = round(dq[paste0("SSB_", ey), 1] / dq["SSB_MSY", 1], 3)), tab, fill = TRUE)
knitr::kable(tab)

ts3 <- rep$timeseries[rep$timeseries$Era == "TIME", ]
ts3 <- ts3[, c("Yr", "SpawnBio", "Recruit_0")]; ts3 <- aggregate(cbind(SpawnBio, Recruit_0) ~ Yr, ts3, sum)
trj <- rbind(data.table(model = "SS3", year = ts3$Yr, SSB = ts3$SpawnBio, R = ts3$Recruit_0),
             rbindlist(lapply(names(fits), function(m)
               data.table(model = paste("FLacc", m), year = d$years, SSB = fits[[m]]$report$SSB, R = fits[[m]]$report$R))))
ggplot(melt(trj, id.vars = c("model", "year")), aes(year, value, colour = model, linetype = model)) + geom_line() +
  facet_wrap(~variable, ncol = 1, scales = "free_y") + scale_linetype_manual(values = c(1, 1, 2)) +
  labs(x = NULL, y = NULL, colour = NULL, linetype = NULL) + th + theme(legend.position = "top")

# SSB of FLacc relative to SS3 by year:
ratio <- trj[model != "SS3"][ts3, on = .(year = Yr), nomatch = 0][, .(model, year, ratio = SSB / SpawnBio)]
ratio[, .(min = round(min(ratio), 3), max = round(max(ratio), 3), last = round(ratio[.N], 3)), by = model]

# FLacc reproduces SS3's SSB within a few percent across the series and to 1% in the last year, and its steepness
# (0.856 against 0.854). SSBmsy differs: FLacc's reference points use the mean weight at age of the last three years
# (settings$bio.years), SS3's its benchmark years.

# ------------------------------------------------------------------------------------------------------------------
# Step 9: Diagnostics of FLacc (selectivity estimated)
# ------------------------------------------------------------------------------------------------------------------
rp <- flacc2ss3rep(f2)

ss3plot_indices(ss3_indices(rp), fit = ss3_indices(rp, what = "exp"))

ss3plot_runs(rp)

# Fits to the age compositions (FLacc, selectivity estimated):
ss3plot_comps(ss3_agecomp(rp), fit = ss3_agecomp(rp, what = "exp"), type = "mean")

# ------------------------------------------------------------------------------------------------------------------
# Step 10: Results and forecasts
# ------------------------------------------------------------------------------------------------------------------

# --- Results ---
plot(f2)                           # stock status: SSB, F, recruitment, catch, SSB/SSBmsy, F/Fmsy
plot_kobe_flacc(f2)
plot_sel_flacc(f2, at = "age")
plot_fapic_flacc(f2)
plot_eqcurves_flacc(f2)

# Dynamic B0 (the stock without fishing, with the same recruitment), the SSB lost to each fleet:
plot_dynB0_flacc(flacc_dynB0(f2))
plot_partial_impact(flacc_partial_impact(f2))

# --- Forecasts ---
# Ten years at constant F as fractions of Fmsy, recruitment from the stock-recruitment relationship with
# autocorrelated deviations, 500 draws from the estimates and their covariance:
pj <- flacc_project(f2, fmsy = c(0, 0.5, 0.75, 1, 1.25), nyears = 10)

plot_flacc_projection(pj)
flacc_fwdtable(pj)
plot_flacc_kobematrix(flacc_kobematrix(pj))

# ------------------------------------------------------------------------------------------------------------------
# Step 11: FLStockR and the advice plot
# ------------------------------------------------------------------------------------------------------------------
# flacc2FLStockR() of the fit with selectivity estimated, with 100 parameter draws; the FLR slots reproduce the
# model:
stk <- flacc2FLStockR(f2, nsim = 100, name = "phk")
flacc_flr_check(stk, f2)

plotAdvice(stk, rpts = iterMedians(stk@refpts)[intersect(c("Ftgt", "Btgt", "MSY", "B0", "R0", "Blim", "Bthr"), dimnames(stk@refpts)$params)])

# ------------------------------------------------------------------------------------------------------------------
# Step 12: Run time
# ------------------------------------------------------------------------------------------------------------------
# The base model with the Hessian (as SS3 runs by default). FLacc: building, fitting and the Hessian on this machine
# (2-core cloud machine). SS3: its own run time from the report header (RunTime), on the machine that ran it (with
# the Hessian: check the report has standard deviations); the SS3 input files are not in ss3diags2, so it cannot be
# rerun here.
rt <- data.table(stock = "phk_pac", model = c("SS3 (with Hessian)", "FLacc (with Hessian)"),
                 seconds = round(c(ss3_runtime(rep), f2$time[["total"]]), 1), machine = c(paste("machine that wrote the report,", format(as.Date(as.POSIXct(rep$repfiletime, format = "%a %b %d %H:%M:%S %Y")))), "this machine"))
rt[, ratio := round(seconds[1] / seconds, 1)][]

# ------------------------------------------------------------------------------------------------------------------
# Step 13: Session
# ------------------------------------------------------------------------------------------------------------------
sessionInfo()
