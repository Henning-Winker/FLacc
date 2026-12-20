# ==================================================================================================================
# FLacc case study: North Sea sole: age-based FLacc from the SS3 base run
# Catch, fishery and discard age compositions, two surveys, empirical weight at age
#
# Step-by-step script of the FLacc user guide page https://henning-winker.github.io/FLacc/age-based/sole.html
# The data ship with FLacc: system.file("extdata", ..., package = "FLacc"). Run the steps in order; the
# longer ones (fits, retrospectives, forecasts) take seconds to a few minutes.
# Made from guide/age-based/sole.qmd by dev/make_case_scripts.py; edit the page, not this file.
# ==================================================================================================================

# This guide reproduces the FLacc assessment of North Sea sole from the SS3 base run (SS3 3.30.24), in plain R. It
# is the first age-based FLacc assessment: there are no length data, the model fits catch, age compositions of the
# fishery, the discards and two surveys (BTS, COAST), and uses SS3's empirical weight at age by year. Each step is a
# few lines; all fits take seconds.
#
# Packages: FLacc (the model), FLCore and ggplotFL (FLR objects), FLRef (reference points and the advice plot),
# ss3diags2 (SS3-style diagnostics, which also read FLacc fits converted with flacc2ss3rep()), ggplot2. r4ss is only
# needed to read an SS3 run that has not been read before.
suppressPackageStartupMessages({
  library(FLCore); library(ggplotFL); library(FLRef); library(FLacc); library(ss3diags2)
  library(ggplot2); library(data.table); library(patchwork)
})
th <- theme_bw(base_size = 10) + theme(panel.grid.minor = element_blank())

# ------------------------------------------------------------------------------------------------------------------
# Step 1: Read the SS3 base run
# ------------------------------------------------------------------------------------------------------------------
# The SS3 output was read once with r4ss and stored as an .rds (the input files are in FLaccWorld
# (sol_274/data/ss3/)):
# (example, not run)
# rep <- r4ss::SS_output("path/to/ss3run", covar = TRUE, verbose = FALSE, printstats = FALSE)
# saveRDS(rep, system.file("extdata", "sol_274/sol.27.4.rds", package = "FLacc"))

# flacc_input() converts the report: catch, age compositions with their sample sizes, indices, weight at age by
# year, maturity x fecundity, M, the stock-recruitment settings and SS3's selectivity at age with its random walk.
# comp_error = "dm" fits the age compositions with the Dirichlet-multinomial as SS3 does: SS3's input sample sizes
# and its ln(theta) by fleet, fixed where SS3 fixes them (fishery and discards) and estimated for the two surveys.
rep <- readRDS(system.file("extdata", "sol_274/sol.27.4.rds", package = "FLacc"))
inp <- flacc_input(rep, type = "ss3rep", comp_error = "dm")

# What the converter took from SS3:
d <- inp$data
d$years[c(1, length(d$years))]
d$gears
unlist(d$sel_fun)
str(inp$settings[c("sigR", "catch.sd", "obs_model", "dm_theta", "dm_lntheta", "dm_fixed", "fbar_range")])

# SS3's selectivity: the fishery logistic at age (pattern 12) with a random walk on both parameters from 2009 to
# 2021, and the age pattern 20 (double normal) for the surveys and discards.
inp$sel_ss3
str(inp$settings$sel_tv)

# Reference points use the biology of SS3's benchmark years (1970-1980, forecast.ss):
bio <- list(bio.years = c(1970, 1980))

# ------------------------------------------------------------------------------------------------------------------
# Step 2: The data
# ------------------------------------------------------------------------------------------------------------------
# flacc_obs_flr() turns the observations into FLR objects: catch by fleet (FLQuants), indices (FLIndices) and age
# compositions (FLQuants).
obs <- flacc_obs_flr(d)
names(obs)

plot_catch_flr(obs$catch) + th

plot_indices_flacc(d) + th

# Weight at age by year from SS3's wtatage.ss (stock weight):
wt <- as.data.table(as.table(d$wtatage$stock))
setnames(wt, c("year", "age", "wt")); wt[, year := as.numeric(as.character(year))]
ggplot(wt[age != "0"], aes(year, wt, colour = age, group = age)) + geom_line() + scale_colour_viridis_d() +
  labs(x = NULL, y = "Stock weight (kg)", colour = "Age") + th

# ------------------------------------------------------------------------------------------------------------------
# Step 3: Fit FLacc, one step at a time
# ------------------------------------------------------------------------------------------------------------------

# ------------------------------------------------------------------------------------------------------------------
# Step 4: Step 1: the SS3 approximation
# ------------------------------------------------------------------------------------------------------------------
# Selectivity and its random walk fixed at SS3's estimates. FLacc estimates R0, F, the recruitment deviations, the
# initial numbers and the survey thetas with SS3's data, weights and biology. This shows how close the two models
# are with the same selectivity.
inp1 <- inp
inp1$sel_fixed <- inp$sel_ss3
f1 <- fit_flacc_input(inp1, settings = bio, sel_devs = "fixed")
f1

# ------------------------------------------------------------------------------------------------------------------
# Step 5: Step 2: the base
# ------------------------------------------------------------------------------------------------------------------
# The selectivity parameters that SS3 estimates are estimated (SS3's fixed ones stay fixed, with SS3's bounds), and
# so are the random-walk deviations of the fishery logistic.
f2 <- fit_flacc_input(inp, settings = bio)
f2

# Check the optimum with a jitter: six refits from random starts around the estimates (SD 0.1 on the parameter
# scale). The double normal of the BTS survey has a flat ridge in its top width (SS3's parameter 2, the width of the
# plateau), along which the optimiser can stop early: jitter runs then end lower. flacc_jitter() keeps the estimates
# of the best run and update_flacc() refits from them; repeat until a jitter finds nothing lower:
for (r in 1:5) {
  jt <- flacc_jitter(f2, n = 6, sd = 0.1, seed = r)
  print(jt)
  if (is.null(attr(jt, "best"))) break
  f2 <- update_flacc(f2, start = attr(jt, "best"))
}
f2

# The BTS top width moves along the ridge, the rest hardly changes (SSB in 2025 by well under 1%):
round(f2$par$Sm[f2$setup$sel_start[2] + 1:6], 3)

# ------------------------------------------------------------------------------------------------------------------
# Step 6: Step 3: FLicc selectivity forms at age
# ------------------------------------------------------------------------------------------------------------------
# update_flacc() refits a model with changes, here the selectivity forms: the FLicc logistic at age for the fishery
# (random walk on the age at 50%) and the FLicc double-sided normal at age for the surveys and discards. The SS3
# values, fixed parameters and bounds of the changed gears are dropped.
f3 <- update_flacc(f2, sel_fun = list(Fleet = "logistic_age", BTS = "dsnormal_age", COAST = "dsnormal_age",
                                      Discards = "dsnormal_age"),
                   settings = list(sel_tv = list(Fleet = list(par = 1, years = c(2009, 2021), se = 0.5, link = 23))))
f3

# The printed maximum gradient includes parameters held at their bounds (here the survey thetas of the Dirichlet-
# multinomial, at their upper bound); the gradient of the free parameters shows convergence:
f3$at_bound
f3$maxgrad_free

# ------------------------------------------------------------------------------------------------------------------
# Step 7: The steps against SS3
# ------------------------------------------------------------------------------------------------------------------
fits <- list("SS3 approximation" = f1, "base" = f2, "FLicc forms at age" = f3)
dq <- rep$derived_quants[, "Value", drop = FALSE]   # SS3 derived quantities
ny <- length(d$years)

tab <- rbindlist(lapply(names(fits), function(m) {
  f <- fits[[m]]
  data.table(model = m, npar = length(f$opt$par), objective = round(f$opt$objective, 1),
             SSB0 = round(f$report$SSB0), SSB2025 = round(f$report$SSB[ny]), F2025 = round(flacc_fbar(f)$Fbar[ny], 4),
             Fmsy = round(attr(f$refpts, "table")$Fbar[1], 3), seconds = round(f$time[["total"]], 1))
}))
tab <- rbind(data.table(model = "SS3", SSB0 = round(dq["SSB_Virgin", 1]), SSB2025 = round(dq["SSB_2025", 1]),
                        F2025 = round(dq["F_2025", 1], 4), Fmsy = round(dq["annF_MSY", 1], 3), seconds = 32), tab, fill = TRUE)
knitr::kable(tab)

# One SS3 fit with the Hessian takes 32 seconds on the same 2-core machine; FLacc fits with standard errors in 3-7
# seconds. FLacc's MSY quantities differ from SS3's mainly because SS3 holds the discards (a bycatch fleet) at their
# mean F in the MSY search, while FLacc scales all fleets.
#
# SSB, F (ages 2-6) and recruitment:
ts3 <- rep$timeseries[rep$timeseries$Era == "TIME", ]
f3s <- rep$derived_quants[paste0("F_", d$years), "Value"]
trj <- rbind(data.table(model = "SS3", year = ts3$Yr, SSB = ts3$SpawnBio, F = f3s[match(ts3$Yr, d$years)], R = ts3$Recruit_0),
             rbindlist(lapply(names(fits), function(m) {
               f <- fits[[m]]
               data.table(model = paste("FLacc", m), year = d$years, SSB = f$report$SSB, F = flacc_fbar(f)$Fbar, R = f$report$R)
             })))
trj <- melt(trj, id.vars = c("model", "year"))
ggplot(trj, aes(year, value, colour = model)) + geom_line(linewidth = 0.6) +
  facet_wrap(~variable, ncol = 1, scales = "free_y") + labs(x = NULL, y = NULL, colour = NULL) + th +
  theme(legend.position = "top")

# The base (step 2) keeps SS3's structure and is used below. The FLicc forms at age fit better (lower objective with
# fewer parameters) and are an alternative to explore.
fb <- f2

# ------------------------------------------------------------------------------------------------------------------
# Step 8: Diagnostics of the base
# ------------------------------------------------------------------------------------------------------------------
# flacc2ss3rep() writes a FLacc fit as an SS3-style report, so ss3diags2 works on it as on SS3.
rp <- flacc2ss3rep(fb)

# ------------------------------------------------------------------------------------------------------------------
# Step 9: Selectivity at age
# ------------------------------------------------------------------------------------------------------------------
# SS3 and FLacc in the last year, and the fishery's random walk over time:
ss3plot_sel(ss3_sel(rep, what = "age")) + labs(title = "SS3") +
  ss3plot_sel(ss3_sel(rp, what = "age")) + labs(title = "FLacc base") + plot_layout(ncol = 1)

plot_sel_tv_flacc(fb, gears = "Fleet", type = "lines") + th

# ------------------------------------------------------------------------------------------------------------------
# Step 10: Fits to the indices and age compositions
# ------------------------------------------------------------------------------------------------------------------
ss3plot_indices(ss3_indices(rp), fit = ss3_indices(rp, what = "exp"))

# Mean age by fleet with Francis's intervals:
ss3plot_francis(ss3_francis(rp, "age"))

# Age compositions and their residuals:
ss3plot_comps(ss3_agecomp(rp), type = "bubble")

ss3plot_resid(ss3_resid(rp, "age"), type = "bubble")

# ------------------------------------------------------------------------------------------------------------------
# Step 11: Runs tests
# ------------------------------------------------------------------------------------------------------------------
# Indices and mean age:
ss3plot_runs(ss3_iresid(rp, "cpue"))
ss3plot_runs(ss3_iresid(rp, "age"))

knitr::kable(rbind(cbind(data = "index", as.data.table(ss3_runs(ss3_iresid(rp, "cpue")))),
                   cbind(data = "mean age", as.data.table(ss3_runs(ss3_iresid(rp, "age")))), fill = TRUE), digits = 3)

# ------------------------------------------------------------------------------------------------------------------
# Step 12: Retrospective analysis and hindcasts
# ------------------------------------------------------------------------------------------------------------------
# Five peels, each refitted from the full fit's estimates. The age compositions of the peeled years are kept as
# ghost data, so the hindcasts of mean age can be computed:
ro <- flacc_retro(fb, peels = 0:5)
ro <- lapply(Filter(Negate(is.null), ro), flacc2ss3rep)
ss3_mohn(ro)[peel == "Combined"]

ss3plot_retro(ss3_retro(ro))

ss3plot_hcxval(ss3_hindcast(ro)) + labs(title = "Indices")
ss3plot_hcxval(ss3_hindcast(ro, "age")) + labs(title = "Mean age")

# ------------------------------------------------------------------------------------------------------------------
# Step 13: Reference points
# ------------------------------------------------------------------------------------------------------------------
# MSY reference points with the biology of 1970-1980 and the selectivity and fleet mix of the last three years. F as
# the sum of the fleets' apical F (FLacc's internal F) and as Fbar (ages 2-6):
rpt <- fb$refpts
round(rpt[c("Fmsy", "MSY", "SSBmsy", "SSB0", "SSBmsy_SSB0", "F0.1", "F_SPR35")], 3)
knitr::kable(attr(rpt, "table")[attr(rpt, "table")$quantity %in% c("Fmsy", "F0.1", "F_SPR35", "F_SPR40"), ], digits = 3)

# ------------------------------------------------------------------------------------------------------------------
# Step 14: FLR outputs
# ------------------------------------------------------------------------------------------------------------------

# ------------------------------------------------------------------------------------------------------------------
# Step 15: Results and forecasts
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
# Step 16: FLStockR with iterations
# ------------------------------------------------------------------------------------------------------------------
# flacc2FLStockR() gives an FLStockR (FLStock with reference points). Iterations are parameter draws from the fit's
# covariance, each run through the model, so numbers and F at age carry the estimation uncertainty. Weights at age
# by year come from SS3's wtatage.ss.
stk <- flacc2FLStockR(fb, nsim = 200, name = "sol.27.4")
dim(stk)
range(stk)

# The FLR slots reproduce the model exactly:
flacc_flr_check(stk, fb)

# Reference points (FLRef names; Blim and Bthr are 0.3 and 0.5 of Btgt, change them with flacc2FLStockR(blim = ,
# bthr = )):
iterMedians(stk@refpts)

plot(stk) + th

# ------------------------------------------------------------------------------------------------------------------
# Step 17: The advice plot
# ------------------------------------------------------------------------------------------------------------------
# FLRef::plotAdvice() with the reference points in FLR's F (Fbar); FLacc's apical Fmsy (Fmsy_apical) is left out:
rps <- iterMedians(stk@refpts)[c("Ftgt", "Btgt", "MSY", "B0", "R0", "Blim", "Bthr")]
plotAdvice(stk, rpts = rps)

# ------------------------------------------------------------------------------------------------------------------
# Step 18: Run time
# ------------------------------------------------------------------------------------------------------------------
# The base model with the Hessian (as SS3 runs by default). FLacc: building, fitting and the Hessian on this machine
# (2-core cloud machine). SS3 3.30.24 run here from the input files in FLaccWorld (sol_274/data/ss3/). FLacc: the
# base fit before the jitter checks.
rt <- data.table(stock = "sol_274", model = c("SS3 (with Hessian)", "FLacc (with Hessian)"),
                 seconds = round(c(fread(system.file("extdata", "sol_274/ss3_runtimes.csv", package = "FLacc"))[run == "fit_hess", seconds], f2$time[["total"]]), 1), machine = c("this machine", "this machine"))
rt[, ratio := round(seconds[1] / seconds, 1)][]

# ------------------------------------------------------------------------------------------------------------------
# Step 19: Session
# ------------------------------------------------------------------------------------------------------------------
sessionInfo()
