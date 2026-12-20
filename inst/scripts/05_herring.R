# ==================================================================================================================
# FLacc case study: Central Baltic herring: age-based FLacc
# Catch at age and surveys, compared with the assessment of record
#
# Step-by-step script of the FLacc user guide page https://henning-winker.github.io/FLacc/age-based/herring.html
# The data ship with FLacc: system.file("extdata", ..., package = "FLacc"). Run the steps in order; the
# longer ones (fits, retrospectives, forecasts) take seconds to a few minutes.
# Made from guide/age-based/herring.qmd by dev/make_case_scripts.py; edit the page, not this file.
# ==================================================================================================================

# This guide reproduces the SS3 assessment of central Baltic herring in FLacc, in plain R. The SS3 example in
# ss3diags2 holds three runs that differ only in natural mortality, which SS3 replaces year by year. Two things are
# new for FLacc compared with the sole guide:
#
#  - M at age by year, passed like the empirical weight at age (flacc_data(wtatage = list(..., M = ))): the
# dynamics use each year's M; reference points and forecasts use the mean over the benchmark years (bio.years).
#  - SS3 age selectivity pattern 17 (ss3_rw_age): a random walk over ages, one parameter per age.
#
# The age compositions are fitted with the Dirichlet-multinomial as in SS3. All fits take a few seconds.
suppressPackageStartupMessages({
  library(FLCore); library(ggplotFL); library(FLRef); library(FLacc); library(ss3diags2)
  library(ggplot2); library(data.table); library(patchwork)
})
th <- theme_bw(base_size = 10) + theme(panel.grid.minor = element_blank())

# ------------------------------------------------------------------------------------------------------------------
# Step 1: Read the SS3 runs
# ------------------------------------------------------------------------------------------------------------------
# The three runs, each read with r4ss::SS_output(), are stored together in one .rds (copied from ss3diags2's
# inst/extdata):
runs <- readRDS(system.file("extdata", "her_2532/her.27.25-2932.rds", package = "FLacc"))
names(runs)

# Natural mortality at age 3 by year in the three runs (SS3's M_at_age):
mdt <- rbindlist(lapply(names(runs), function(k) {
  m <- runs[[k]]$M_at_age
  data.table(run = k, year = m$Yr, M = m[["3"]])
}))
ggplot(mdt[year <= 2024], aes(year, M, colour = run)) + geom_line() + labs(x = NULL, y = "M at age 3", colour = NULL) + th

# SS3's status in 2024 by run (SSB relative to SSBmsy, F in Fbar ages 3-6):
knitr::kable(rbindlist(lapply(names(runs), function(k) {
  dq <- runs[[k]]$derived_quants
  data.table(run = k, SSB2024 = round(dq["SSB_2024", "Value"]), SSB_SSBmsy = round(dq["Bratio_2024", "Value"], 3),
             F2024 = round(dq["F_2024", "Value"], 3), Fmsy = round(dq["annF_MSY", "Value"], 3))
})))

# ------------------------------------------------------------------------------------------------------------------
# Step 2: Convert the first run
# ------------------------------------------------------------------------------------------------------------------
# flacc_input() converts a run. With comp_error = "dm" the age compositions are fitted with the Dirichlet-
# multinomial as in SS3 (input sample sizes, SS3's ln(theta) as start values). The converter's notes list what it
# took from SS3:
rep <- runs$Run1
inp <- flacc_input(rep, type = "ss3rep", comp_error = "dm")

# The SS3 settings that matter here: recruitment deviations 1966-2024 (SS3's early, main and late deviations inside
# the model years), autocorrelation 0.18, steepness estimated with SS3's prior, Fbar ages 3-6:
d <- inp$data
str(inp$settings[c("sigR", "rho_R", "rec_years", "est_h", "h.prior", "h.bounds", "dm_lntheta", "fbar_range", "Finit")])

# Weight at age and M at age by year (from SS3's wtatage.ss and M_at_age):
names(d$wtatage)
d$wtatage$M[c("1903", "1990", "2024"), ]

# SS3's age selectivity pattern 17, one parameter per age: the change in log selectivity from the previous age
# (-1000 at age 0 sets it to zero). FLacc's ss3_rw_age against SS3's selectivity in 2024:
inp$sel_ss3
a24 <- rep$ageselex[rep$ageselex$Factor == "Asel" & rep$ageselex$Yr == 2024, ]
rbind(SS3 = unlist(a24[a24$Fleet == 1, as.character(0:8)]),
      FLacc = round(sel_flacc(0:8, "ss3_rw_age", inp$sel_ss3$Fleet), 4))

# Benchmark biology (reference points and forecasts): SS3's, the mean over 2015-2024.
bio <- list(bio.years = c(2015, 2024))

# ------------------------------------------------------------------------------------------------------------------
# Step 3: The data
# ------------------------------------------------------------------------------------------------------------------
obs <- flacc_obs_flr(d)

plot_catch_flr(obs$catch) + th

plot_indices_flacc(d) + th

# Stock weight at age by year:
wt <- as.data.table(as.table(d$wtatage$stock))
setnames(wt, c("year", "age", "wt")); wt[, year := as.numeric(as.character(year))]
ggplot(wt[age != "0"], aes(year, wt, colour = age, group = age)) + geom_line() + scale_colour_viridis_d() +
  labs(x = NULL, y = "Stock weight (kg)", colour = "Age") + th

# ------------------------------------------------------------------------------------------------------------------
# Step 4: Fit FLacc to Run1, one step at a time
# ------------------------------------------------------------------------------------------------------------------

# ------------------------------------------------------------------------------------------------------------------
# Step 5: Step 1: the SS3 approximation
# ------------------------------------------------------------------------------------------------------------------
# Selectivity fixed at SS3's estimates; FLacc estimates R0, steepness, F, the recruitment deviations and the two
# thetas.
inp1 <- inp
inp1$sel_fixed <- inp$sel_ss3
f1 <- fit_flacc_input(inp1, settings = bio)
f1

# ------------------------------------------------------------------------------------------------------------------
# Step 6: Step 2: the base
# ------------------------------------------------------------------------------------------------------------------
# The selectivity parameters that SS3 estimates (ages 2-5 of both gears) are estimated as well:
f2 <- fit_flacc_input(inp, settings = bio)
f2

# Check the optimum with a jitter (six refits from random starts around the estimates); if a run ends lower, refit
# from it and repeat:
for (r in 1:5) {
  jt <- flacc_jitter(f2, n = 6, sd = 0.1, seed = r)
  print(jt)
  if (is.null(attr(jt, "best"))) break
  f2 <- update_flacc(f2, start = attr(jt, "best"))
}

# ------------------------------------------------------------------------------------------------------------------
# Step 7: Step 3: FLicc logistic at age
# ------------------------------------------------------------------------------------------------------------------
# update_flacc() refits with other selectivity forms: the FLicc logistic at age for the fishery and the survey, two
# parameters each instead of SS3's four estimated ones.
f3 <- update_flacc(f2, sel_fun = list(Fleet = "logistic_age", Acoustics = "logistic_age"))
f3

# ------------------------------------------------------------------------------------------------------------------
# Step 8: The steps against SS3
# ------------------------------------------------------------------------------------------------------------------
fits <- list("SS3 approximation" = f1, "base" = f2, "FLicc logistic at age" = f3)
dq <- rep$derived_quants[, "Value", drop = FALSE]   # SS3 derived quantities
ny <- length(d$years)

tab <- rbindlist(lapply(names(fits), function(m) {
  f <- fits[[m]]
  data.table(model = m, npar = length(f$opt$par), objective = round(f$opt$objective, 1),
             SSB0 = round(f$report$SSB0), SSB2024 = round(f$report$SSB[ny]), F2024 = round(flacc_fbar(f)$Fbar[ny], 3),
             h = round(f$report$h, 3), seconds = round(f$time[["total"]], 1))
}))
tab <- rbind(data.table(model = "SS3", SSB0 = round(dq["SSB_Virgin", 1]), SSB2024 = round(dq["SSB_2024", 1]),
                        F2024 = round(dq["F_2024", 1], 3), h = round(rep$parameters["SR_BH_steep", "Value"], 3)), tab, fill = TRUE)
knitr::kable(tab)

# SSB, F (ages 3-6) and recruitment:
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

fb <- f2

# ------------------------------------------------------------------------------------------------------------------
# Step 9: The three M runs
# ------------------------------------------------------------------------------------------------------------------
# The same base for each run (lapply over the runs): convert, fit, compare with SS3.
bases <- lapply(runs, function(x) {
  i <- flacc_input(x, type = "ss3rep", comp_error = "dm", verbose = FALSE)
  fit_flacc_input(i, settings = bio)
})

knitr::kable(rbindlist(lapply(names(runs), function(k) {
  f <- bases[[k]]
  q <- runs[[k]]$derived_quants
  data.table(run = k, SSB2024_SS3 = round(q["SSB_2024", "Value"]), SSB2024_FLacc = round(f$report$SSB[ny]),
             F2024_SS3 = round(q["F_2024", "Value"], 3), F2024_FLacc = round(flacc_fbar(f)$Fbar[ny], 3),
             h_SS3 = round(runs[[k]]$parameters["SR_BH_steep", "Value"], 3), h_FLacc = round(f$report$h, 3),
             seconds = round(f$time[["total"]], 1))
})))

rt <- rbindlist(lapply(names(runs), function(k) {
  t3 <- runs[[k]]$timeseries[runs[[k]]$timeseries$Era == "TIME", ]
  rbind(data.table(run = k, model = "SS3", year = t3$Yr, SSB = t3$SpawnBio),
        data.table(run = k, model = "FLacc", year = d$years, SSB = bases[[k]]$report$SSB))
}))
ggplot(rt, aes(year, SSB / 1e3, colour = run, linetype = model)) + geom_line() +
  labs(x = NULL, y = "SSB (thousand t)", colour = NULL, linetype = NULL) + th

# ------------------------------------------------------------------------------------------------------------------
# Step 10: Diagnostics of the Run1 base
# ------------------------------------------------------------------------------------------------------------------
# flacc2ss3rep() writes a FLacc fit as an SS3-style report, so ss3diags2 works on it as on SS3.
rp <- flacc2ss3rep(fb)

# ------------------------------------------------------------------------------------------------------------------
# Step 11: Selectivity at age
# ------------------------------------------------------------------------------------------------------------------
ss3plot_sel(ss3_sel(rep, what = "age")) + labs(title = "SS3") +
  ss3plot_sel(ss3_sel(rp, what = "age")) + labs(title = "FLacc base") + plot_layout(ncol = 1)

# ------------------------------------------------------------------------------------------------------------------
# Step 12: Fits to the index and the age compositions
# ------------------------------------------------------------------------------------------------------------------
ss3plot_indices(ss3_indices(rp), fit = ss3_indices(rp, what = "exp"))

ss3plot_francis(ss3_francis(rp, "age"))

ss3plot_comps(ss3_agecomp(rp), type = "bubble")

ss3plot_resid(ss3_resid(rp, "age"), type = "bubble")

# ------------------------------------------------------------------------------------------------------------------
# Step 13: Runs tests
# ------------------------------------------------------------------------------------------------------------------
ss3plot_runs(ss3_iresid(rp, "cpue"))
ss3plot_runs(ss3_iresid(rp, "age"))

# ------------------------------------------------------------------------------------------------------------------
# Step 14: Retrospective analysis and hindcasts
# ------------------------------------------------------------------------------------------------------------------
ro <- flacc_retro(fb, peels = 0:5)
ro <- lapply(Filter(Negate(is.null), ro), flacc2ss3rep)
ss3_mohn(ro)[peel == "Combined"]

ss3plot_retro(ss3_retro(ro))

ss3plot_hcxval(ss3_hindcast(ro)) + labs(title = "Index")
ss3plot_hcxval(ss3_hindcast(ro, "age")) + labs(title = "Mean age")

# ------------------------------------------------------------------------------------------------------------------
# Step 15: Reference points
# ------------------------------------------------------------------------------------------------------------------
# MSY reference points with the 2015-2024 biology (weight, maturity and M) and the selectivity of the last three
# years, by run, against SS3's (Fmsy as Fbar, ages 3-6):
knitr::kable(rbindlist(lapply(names(runs), function(k) {
  f <- bases[[k]]
  q <- runs[[k]]$derived_quants
  tb <- attr(f$refpts, "table")
  data.table(run = k, Fmsy_SS3 = round(q["annF_MSY", "Value"], 3), Fmsy_FLacc = round(tb$Fbar[tb$quantity == "Fmsy"], 3),
             SSBmsy_SS3 = round(q["SSB_MSY", "Value"]), SSBmsy_FLacc = round(f$refpts[["SSBmsy"]]),
             MSY_SS3 = round(q["Dead_Catch_MSY", "Value"]), MSY_FLacc = round(f$refpts[["MSY"]]))
})))

# ------------------------------------------------------------------------------------------------------------------
# Step 16: FLR outputs
# ------------------------------------------------------------------------------------------------------------------

# ------------------------------------------------------------------------------------------------------------------
# Step 17: Results and forecasts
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
# Step 18: FLStockR with iterations
# ------------------------------------------------------------------------------------------------------------------
# flacc2FLStockR() for each run: 200 parameter draws from the fit's covariance, each run through the model, with M
# and weights at age by year in the FLR slots.
stks <- FLStocks(lapply(names(bases), function(k) flacc2FLStockR(bases[[k]], nsim = 200, name = k)))
names(stks) <- names(bases)
lapply(stks, dim)

# The FLR slots reproduce the model exactly (Run1):
flacc_flr_check(stks$Run1, bases$Run1)
iterMedians(stks$Run1@refpts)

plot(stks) + th

# ------------------------------------------------------------------------------------------------------------------
# Step 19: The advice plot
# ------------------------------------------------------------------------------------------------------------------
# FLRef::plotAdvice() by run, with the reference points in Fbar (FLacc's apical Fmsy left out):
rpn <- c("Ftgt", "Btgt", "MSY", "B0", "R0", "Blim", "Bthr")
for (k in names(stks)) print(plotAdvice(stks[[k]], rpts = iterMedians(stks[[k]]@refpts)[rpn]) + labs(title = k))

# ------------------------------------------------------------------------------------------------------------------
# Step 20: Run time
# ------------------------------------------------------------------------------------------------------------------
# The base model with the Hessian (as SS3 runs by default). FLacc: building, fitting and the Hessian on this machine
# (2-core cloud machine). SS3: its own run time from the report header (RunTime), on the machine that ran it (with
# the Hessian: check the report has standard deviations); the SS3 input files are not in ss3diags2, so it cannot be
# rerun here. FLacc: the Run1 base fit before the jitter checks.
rt <- data.table(stock = "her_2532", model = c("SS3 (with Hessian)", "FLacc (with Hessian)"),
                 seconds = round(c(ss3_runtime(rep), f2$time[["total"]]), 1), machine = c(paste("machine that wrote the report,", format(as.Date(as.POSIXct(rep$repfiletime, format = "%a %b %d %H:%M:%S %Y")))), "this machine"))
rt[, ratio := round(seconds[1] / seconds, 1)][]

# ------------------------------------------------------------------------------------------------------------------
# Step 21: Session
# ------------------------------------------------------------------------------------------------------------------
sessionInfo()
