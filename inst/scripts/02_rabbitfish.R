# ==================================================================================================================
# FLacc case study: Rabbitfish: seasonal dynamics
# A fast-growing species with length samples by quarter
#
# Step-by-step script of the FLacc user guide page https://henning-winker.github.io/FLacc/data-moderate/rabbitfish.html
# The data ship with FLacc: system.file("extdata", ..., package = "FLacc"). Run the steps in order; the
# longer ones (fits, retrospectives, forecasts) take seconds to a few minutes.
# Made from guide/data-moderate/rabbitfish.qmd by dev/make_case_scripts.py; edit the page, not this file.
# ==================================================================================================================

library(FLacc)
library(ggplot2)
library(ss3diags2)    # diagnostics: retrospective, hindcasts, scorecard
library(data.table)   # ss3diags2 returns data.tables

# Rabbitfish (Siganus sutor) grow fast and recruit within the year, so annual length compositions blur the modes
# that carry the growth and mortality signal. FLacc can run the dynamics by season: growth, mortality and fishing
# within the year, with the length samples of each quarter predicted at the quarter's mid point.
#
# One iteration (10 of 50) of the FLOSS reef OM with growth-type groups; fleet lengths are sampled by quarter. In
# the 50-iteration design the seasonal model with catch, index and lengths was unbiased (median error −3% with a
# spin-up from 2001).

# ------------------------------------------------------------------------------------------------------------------
# Step 1: Data by quarter
# ------------------------------------------------------------------------------------------------------------------
rb <- readRDS(system.file("extdata", "rabbitfish.rds", package = "FLacc"))
inp <- rb$inputs
names(inp$lfd)                  # one gear per fleet and quarter: traps, traps_q2, ..., survey
unlist(inp$timing)[1:4]         # quarter mid points
rb$settings$nseason
head(unlist(rb$settings$comp_fleet), 3)   # quarterly samples are predicted through their fleet

# Each fleet's lengths are split into four gears, one per quarter, each sampled at the quarter's mid point.
# comp_fleet links the quarter gears to their fleet: they share the fleet's selectivity and F, so only the timing
# differs.
dat <- do.call(flacc_data, inp)
st <- c(rb$settings, list(ngtg = 1))
fl <- flacc_fleets(dat, st)
fl[, c("name", "catch", "comps", "index", "sel", "F_method")]

plot(dat)

# ------------------------------------------------------------------------------------------------------------------
# Step 2: The seasonal model
# ------------------------------------------------------------------------------------------------------------------
fit <- fit_flacc(dat, st)
flacc_status(fit)

plot_mlen_flacc(fit)

# The mean lengths of the quarterly samples rise and fall within the year as the cohort grows and recruits enter;
# the seasonal model follows that pattern, which an annual model cannot.

# ------------------------------------------------------------------------------------------------------------------
# Step 3: Starting in 2001 with a spin-up, and catch and lengths only
# ------------------------------------------------------------------------------------------------------------------
cut <- flacc_cut_years(dat, first = 2001, settings = st)   # with settings: list(data, settings)
fit_sp <- fit_flacc(cut$data, c(cut$settings, list(spinup = TRUE)))

inp_cl <- inp[setdiff(names(inp), c("indices", "index.sel", "index.units", "index.time"))]
g <- setdiff(names(inp_cl$lfd), "survey")
inp_cl$lfd <- inp_cl$lfd[g]; inp_cl$sel_fun <- inp_cl$sel_fun[g]; inp_cl$timing <- inp_cl$timing[g]
inp_cl$ess <- inp_cl$ess[g]; inp_cl$surveys <- setdiff(inp_cl$surveys, "survey")
fit_cl <- fit_flacc(do.call(flacc_data, inp_cl), st)

fits <- list(`full series` = fit, `2001 + spin-up` = fit_sp, `catch + length` = fit_cl)
truth <- data.frame(year = rb$truth$year, quant = "SSB/SSB0", value = rb$truth$B_B0)   # the simulated truth
plot_trj_flacc(fits, type = "SSB/SSB0", truth = truth)

flacc_status(fits, truth = rb$truth)

# ------------------------------------------------------------------------------------------------------------------
# Step 4: Diagnostics, results and forecasts
# ------------------------------------------------------------------------------------------------------------------
# The full set of diagnostics, results and forecasts for the model with the survey (catch + length + index) and
# without it (catch + length), in two tabs. The retrospective, jitter, profile and forecast chunks are cached, so
# they rerun only when their code changes.

# --- Catch + length + index ---

# --- Convergence ---
# flacc_check() looks at the gradient, the Hessian, parameters at bounds and large standard errors:
flacc_check(fit)

# --- Fits and residuals ---
plot_index_flacc(fit)
plot_runs_flacc(fit, "index")

# Runs tests: green panels pass (no pattern in the residuals), red ones fail; shading marks 3 SD.
plot_mlen_flacc(fit)
plot_runs_flacc(fit, "mlen")
plot_comps_flacc(fit)
plot_resid_flacc(fit)

# --- Retrospective analysis and hindcasts ---
# Five peels: the last 1-5 years of index and length data are removed (catch kept) and the model refitted.
# flacc2ss3rep() turns the peels into SS3-like reports for ss3diags2. Mohn's rho measures the drift of SSB and F;
# the hindcasts predict the removed observations, and MASE below 1 means they beat a naive (last-value) prediction.
ro <- flacc_retro(fit, peels = 0:5, fast = TRUE, cores = 2)

rr <- flacc2ss3rep(ro)
ss3_mohn(rr)[peel == "Combined"]
ss3plot_retro(ss3_retro(rr))
ss3plot_hcxval(ss3_hindcast(rr))           # indices
ss3plot_hcxval(ss3_hindcast(rr, "len"))    # mean length

# --- Diagnostic scorecard ---
ss3_scorecard(list(`C+L+I` = flacc2ss3rep(fit)), retro = list(`C+L+I` = rr), quant = "len")

# --- Jitter and likelihood profile ---
# Six refits from jittered start values (if one ends lower, the fit was not at the minimum), and the objective by
# data source over unfished recruitment R0:
jt <- flacc_jitter(fit, n = 6, fast = TRUE, cores = 2)
pr <- flacc_profile(fit, "R0", values = fit$report$R0 * exp(seq(-0.4, 0.4, by = 0.1)), fast = TRUE, cores = 2)

jt
plot(pr)

# --- Results ---
plot(fit)                           # stock status: SSB, F, recruitment, catch, SSB/SSBmsy, F/Fmsy
plot_kobe_flacc(fit)
plot_sel_flacc(fit)
plot_eqcurves_flacc(fit)

# Dynamic B0 (the stock without fishing, with the same recruitment) and the cohort check (do cohorts fade in the
# survey as the model says?). F at age by fleet and the SSB lost to each fleet are not yet available for seasonal
# models.
plot_dynB0_flacc(flacc_dynB0(fit))
plot_cohort_flacc(flacc_cohort(fit))

# --- Forecasts ---
# Ten years at constant F as fractions of Fmsy, recruitment from the stock-recruitment relationship with
# autocorrelated deviations, 500 draws from the estimates and their covariance:
pj <- flacc_project(fit, fmsy = c(0, 0.5, 0.75, 1, 1.25), nyears = 10)

plot_flacc_projection(pj)
flacc_fwdtable(pj)
plot_flacc_kobematrix(flacc_kobematrix(pj))

# --- Catch + length ---
# Without an index, the index plots, the index hindcast and the cohort check (which needs a survey) do not apply.

# --- Convergence ---
flacc_check(fit_cl)

# --- Fits and residuals ---
plot_mlen_flacc(fit_cl)
plot_runs_flacc(fit_cl, "mlen")
plot_comps_flacc(fit_cl)
plot_resid_flacc(fit_cl)      # mean-length residuals when there is no index

# --- Retrospective analysis and hindcasts ---
ro_cl <- flacc_retro(fit_cl, peels = 0:5, fast = TRUE, cores = 2)

rr_cl <- flacc2ss3rep(ro_cl)
ss3_mohn(rr_cl)[peel == "Combined"]
ss3plot_retro(ss3_retro(rr_cl))
ss3plot_hcxval(ss3_hindcast(rr_cl, "len"))

# --- Diagnostic scorecard ---
ss3_scorecard(list(`C+L` = flacc2ss3rep(fit_cl)), retro = list(`C+L` = rr_cl), quant = "len")

# --- Jitter and likelihood profile ---
jt_cl <- flacc_jitter(fit_cl, n = 6, fast = TRUE, cores = 2)
pr_cl <- flacc_profile(fit_cl, "R0", values = fit_cl$report$R0 * exp(seq(-0.4, 0.4, by = 0.1)), fast = TRUE, cores = 2)

jt_cl
plot(pr_cl)

# --- Results ---
plot(fit_cl)                           # stock status: SSB, F, recruitment, catch, SSB/SSBmsy, F/Fmsy
plot_kobe_flacc(fit_cl)
plot_sel_flacc(fit_cl)
plot_eqcurves_flacc(fit_cl)
plot_dynB0_flacc(flacc_dynB0(fit_cl))

# --- Forecasts ---
pj_cl <- flacc_project(fit_cl, fmsy = c(0, 0.5, 0.75, 1, 1.25), nyears = 10)

plot_flacc_projection(pj_cl)
flacc_fwdtable(pj_cl)
plot_flacc_kobematrix(flacc_kobematrix(pj_cl))

# --- The two models side by side ---
# One scorecard for both models: without the index the model has fewer diagnostics to fail, but also less to check
# its scale against, so a clean scorecard means less.
ss3_scorecard(list(`C+L+I` = flacc2ss3rep(fit), `C+L` = flacc2ss3rep(fit_cl)),
              retro = list(`C+L+I` = rr, `C+L` = rr_cl), quant = "len")
lapply(list(`C+L+I` = rr, `C+L` = rr_cl), function(x) ss3_mohn(x)[peel == "Combined", .(quant, rho)])

# As for the emperor, the survey steadies the assessment: Mohn's rho for SSB is about −0.13 with it and +0.23
# without it.

# ------------------------------------------------------------------------------------------------------------------
# Step 5: Notes
# ------------------------------------------------------------------------------------------------------------------
#  - nseason = 4 switches on the seasonal dynamics; the catch can be given by year (split by season with season_F,
# equal shares by default) or by season (C_season).
#  - The spin-up works for seasonal models as for annual ones: F by season in the spin-up years follows the season
# shares of the first data years.
#  - Seasonal fits take a few times longer than annual ones, still seconds.
