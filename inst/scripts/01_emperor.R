# ==================================================================================================================
# FLacc case study: Emperor: catch, index and lengths, one sex, annual
# From the full series to a short series that starts with the length data
#
# Step-by-step script of the FLacc user guide page https://henning-winker.github.io/FLacc/data-moderate/emperor.html
# The data ship with FLacc: system.file("extdata", ..., package = "FLacc"). Run the steps in order; the
# longer ones (fits, retrospectives, forecasts) take seconds to a few minutes.
# Made from guide/data-moderate/emperor.qmd by dev/make_case_scripts.py; edit the page, not this file.
# ==================================================================================================================

library(FLacc)
library(ggplot2)
library(ss3diags2)    # diagnostics: retrospective, hindcasts, scorecard
library(data.table)   # ss3diags2 returns data.tables

# This page walks through a complete FLacc assessment of a simulated reef emperor (Lethrinus mahsena), from data to
# status, and then asks how much of the answer survives when the series starts only when the length samples start,
# and when there is no abundance index. Because the data are simulated, every estimate can be checked against the
# truth.
#
# The data are one iteration (26 of 50) of the FLOSS reef_3fleets operating model with growth-type groups: three
# fleets (traps, gillnet, linefish) and a fishery-independent survey. The iteration was chosen because the
# implementations tested in the 50-iteration design estimate its status close to the truth; across all 50 iterations
# the full model is unbiased (median error +3%).

# ------------------------------------------------------------------------------------------------------------------
# Step 1: Data
# ------------------------------------------------------------------------------------------------------------------
em <- readRDS(system.file("extdata", "emperor.rds", package = "FLacc"))
inp <- em$inputs
names(inp)
sapply(inp$catch, function(x) paste(range(as.numeric(names(x))), collapse = "-"))   # catch years by fleet
sapply(inp$lfd, function(x) paste(range(as.numeric(colnames(x))), collapse = "-"))   # length years by gear
sapply(inp$indices, function(x) paste(range(x$year), collapse = "-"))                # index years
str(inp$lhpar)

# The catch starts in 1971, the survey (index and lengths) in 2001, the linefish lengths in 2011, the gillnet in
# 2016 and the traps only in 2021. The life history (growth, M, maturity, steepness) is the true one; how to handle
# uncertain life history is left to the reference pages.
#
# flacc_data() collects the inputs into one object. Lengths are matrices (length × year) by gear, indices data
# frames with year, value and SE; index.sel links each index to the selectivity of a gear, index.time gives the
# fraction of the year at which it is observed, and index.units whether it is in biomass or numbers.
dat <- do.call(flacc_data, inp)
dat

plot(dat)

# ------------------------------------------------------------------------------------------------------------------
# Step 2: What will be estimated
# ------------------------------------------------------------------------------------------------------------------
# Settings are model-wide switches. Here only one: a single growth-type group (ngtg = 1). Thirteen groups, the FLicc
# default, give the same answer on these data and take 5-10 times longer.
st <- list(ngtg = 1)
flacc_spec(dat, st)

# Everything else is a default, so the first model is this one line. The defaults that matter here:
#
# | Setting | Default | Meaning |
# | ngtg | 13 (set to 1 here) | growth-type groups within each cohort |
# | init | "unfished" | the stock is unfished in the first year (see the spin-up below for series that start fished) |
# | rec_devs | "penalised" | annual recruitment deviations, penalised with sigR from the life history |
# | est_h | FALSE | steepness fixed at the life-history value |
# | obs_model | "mn" | multinomial length compositions with the sample sizes given (ess caps them) |
# | F_method | "auto" | F as parameters for fleets with precise catches, the hybrid method otherwise |
# | catch.sd | 0.05 | SD of log catch |
#
# flacc_settings() lists all settings with their defaults.
#
# Choices that are made once per fleet, gear or index are in the fleet table:
fl <- flacc_fleets(dat, st)
fl

# and every estimable parameter, by name and on its natural scale, is in the parameter table:
pp <- flacc_pars(dat, settings = st)
pp[pp$block %in% c("sr", "sel", "q"), ]

# Both tables are inputs as well as summaries: change a cell with fleet_set() or par_set() and give the table to
# fit_flacc() (see below).

# ------------------------------------------------------------------------------------------------------------------
# Step 3: The full model
# ------------------------------------------------------------------------------------------------------------------
fit <- fit_flacc(dat, st)
flacc_status(fit)

# --- Fits to the data ---
plot_index_flacc(fit)

plot_mlen_flacc(fit)

# The mean length of each gear's samples, observed and predicted: a quick check that the model reproduces the size
# structure of every gear. plot_len_flacc(fit) shows the full length compositions, plot_resid_flacc(fit) the
# residuals and plot_runs_flacc(fit) runs tests of the index residuals.

# --- Selectivity and status ---
plot_sel_flacc(fit)

truth <- data.frame(year = em$truth$year, quant = "SSB/SSB0", value = em$truth$B_B0)   # the simulated truth
plot_trj_flacc(fit, type = "SSB/SSB0", truth = truth)

flacc_status(fit, truth = em$truth)

# The full model follows the true depletion from the unfished start in 1971 to the last year.

# ------------------------------------------------------------------------------------------------------------------
# Step 4: Changing the model through the tables
# ------------------------------------------------------------------------------------------------------------------
# A few typical changes, each a line or two. Down-weight the commercial CPUE series (they tend to track abundance
# less well than a survey) and let them share one catchability:
fl2 <- fleet_set(fl, "cpue_.*", lambda_index = 0.5, q_group = "cpue")
fl2[, c("name", "lambda_index", "q_group")]

# Fix the gillnet's peak selectivity at 37 cm and put a prior on the survey's L50:
pp2 <- par_set(pp, "sel.gillnet.mode", value = 37, est = FALSE)
pp2 <- par_set(pp2, "sel.survey.SL50", prior = pr_lnorm(12, 0.3))

fit2 <- update_flacc(fit, fleets = fl2, pars = pp2, start = "fit")
p2 <- flacc_pars(fit2)
p2[p2$block %in% c("sel", "q"), c("name", "value", "est", "se", "prior", "set")]

# The fitted table marks the rows you set (*) and shows the priors, whichever way they were given. fit2$args keeps
# both tables, so update_flacc(fit2, ...) starts from them.

# ------------------------------------------------------------------------------------------------------------------
# Step 5: Starting when the length data start
# ------------------------------------------------------------------------------------------------------------------
# Often the catch series is long but the length samples start much later. FLacc can start the model in the first
# year with length data and reconstruct the history before it with a spin-up: a few years, before the first data
# year, in which F follows a random walk from the unfished state to the F of the first data year. The number of
# years is set from the life history (enough for the age structure to reach the plus group, at most 20), and the
# spin-up catches are not fitted.
#
# flacc_cut_years() cuts every data type to the years kept:
dat01 <- flacc_cut_years(dat, first = 2001)
range(dat01$years)
flacc_spinup_n(dat01)          # spin-up years for this life history

fit_sp <- fit_flacc(dat01, list(ngtg = 1, spinup = TRUE))

# Without the spin-up, the model would assume the stock was unfished in 2001:
fit_unf <- fit_flacc(dat01, list(ngtg = 1))

# --- Catch and lengths only ---
# Without any abundance index (no survey and no CPUE), the information on stock size comes only from the catch and
# the shape of the length compositions:
inp_cl <- inp[setdiff(names(inp), c("indices", "index.sel", "index.units", "index.time"))]
inp_cl$lfd <- inp_cl$lfd[c("traps", "gillnet", "linefish")]
inp_cl$sel_fun <- inp_cl$sel_fun[names(inp_cl$lfd)]; inp_cl$timing <- inp_cl$timing[names(inp_cl$lfd)]
inp_cl$ess <- inp_cl$ess[names(inp_cl$lfd)]; inp_cl$surveys <- NULL
dat_cl <- do.call(flacc_data, inp_cl)
fit_cl <- fit_flacc(dat_cl, st)
fit_cl_sp <- fit_flacc(flacc_cut_years(dat_cl, first = 2011), list(ngtg = 1, spinup = TRUE))

# The catch + length short series starts in 2011, when the first fleet lengths (linefish) start.

# --- Comparison ---
fits <- list(`full series` = fit, `2001 + spin-up` = fit_sp, `2001 unfished start` = fit_unf,
             `catch + length` = fit_cl, `catch + length, 2011 + spin-up` = fit_cl_sp)
plot_trj_flacc(fits, type = "SSB/SSB0", truth = truth)

# The spin-up years are not shown (plot_trj_flacc(..., spinup = TRUE) shows them). flacc_status() gives the last-
# year status of each fit against the truth, with the number of spin-up years before the first data year:
flacc_status(fits, truth = em$truth)

#  - With the spin-up, the short series recovers the status of the full series; an unfished start in 2001 does not.
#  - Catch and lengths alone also get close here, but less reliably: across the 50 iterations the error spread
# (q10-q90) was about −40% to +80% without an index against −13% to +42% with it.
#  - The spin-up takes seconds: the model is the same, with a few extra years.

# ------------------------------------------------------------------------------------------------------------------
# Step 6: Diagnostics, results and forecasts
# ------------------------------------------------------------------------------------------------------------------
# The full set of diagnostics, results and forecasts for the model with an index (catch + length + index, the full
# series) and without one (catch + length), in two tabs. The retrospective, jitter, profile and forecast chunks are
# cached, so they rerun only when their code changes.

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
plot_fapic_flacc(fit)
plot_eqcurves_flacc(fit)

# Dynamic B0 (the stock without fishing, with the same recruitment), the SSB lost to each fleet, and the cohort
# check (do cohorts fade in the survey as the model says?):
plot_dynB0_flacc(flacc_dynB0(fit))
plot_partial_impact(flacc_partial_impact(fit))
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
plot_fapic_flacc(fit_cl)
plot_eqcurves_flacc(fit_cl)
plot_dynB0_flacc(flacc_dynB0(fit_cl))
plot_partial_impact(flacc_partial_impact(fit_cl))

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

# The index is what keeps the emperor assessment stable as data are added. With it, the five peels give nearly the
# same SSB and F (Mohn's rho close to zero). Without it, each new year of length data moves the estimates: SSB is
# revised up and F down as years are added, and one peel overshoots F by a factor of three. The last-year status of
# the catch + length model happened to be close to the truth here (see the comparison above), but the retrospective
# shows that this was partly luck.

# ------------------------------------------------------------------------------------------------------------------
# Step 7: Summary
# ------------------------------------------------------------------------------------------------------------------
# | Data | Start | Setting |
# | catch, index, lengths | first catch year | default |
# | catch, index, lengths | first length year | spinup = TRUE |
# | catch, lengths | first length year | spinup = TRUE; precision drops without an index |
#
# Next: a two-sex stock with age-length keys (snapper) and seasonal dynamics (rabbitfish).
