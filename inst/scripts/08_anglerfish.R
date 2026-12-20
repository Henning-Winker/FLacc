# ==================================================================================================================
# FLacc case study: Black-bellied anglerfish (ank.27.78abd): from SS3 to FLacc
# Two sexes, retention and discards, two fleets and two surveys
#
# Step-by-step script of the FLacc user guide page https://henning-winker.github.io/FLacc/integrated/anglerfish.html
# The data ship with FLacc: system.file("extdata", ..., package = "FLacc"). Run the steps in order; the
# longer ones (fits, retrospectives, forecasts) take seconds to a few minutes.
# Made from guide/integrated/anglerfish.qmd by dev/make_case_scripts.py; edit the page, not this file.
# ==================================================================================================================

# The ICES Stock Synthesis assessment of black-bellied anglerfish (Lophius budegassa) in 7b-k, 8a-b and 8d: two
# sexes with different growth, two fleets (trawls, gillnets) that discard small fish, two surveys, and catch from
# 1950. This page converts the SS3 run, looks at the data, fits FLacc in two simple steps and compares it with SS3.
library(FLacc)
library(ggplot2)
library(ss3diags2)    # diagnostics: retrospective, hindcasts, scorecard
library(data.table)

# ------------------------------------------------------------------------------------------------------------------
# Step 1: Read the SS3 run
# ------------------------------------------------------------------------------------------------------------------
# The SS3 report as read by r4ss::SS_output(), saved as an .rds (r4ss is not needed here):
rep <- readRDS(system.file("extdata", "ank_78abd/ank.27.78abd.rds", package = "FLacc"))
c(years = paste(rep$startyr, rep$endyr, sep = "-"), sexes = rep$nsexes, seasons = rep$nseasons,
  fleets = paste(rep$FleetNames, collapse = ", "))

# ------------------------------------------------------------------------------------------------------------------
# Step 2: Convert it
# ------------------------------------------------------------------------------------------------------------------
# flacc_input() takes from the report the data as SS3 used them (with SS3's sample sizes and SEs), the biology at
# SS3's estimates (growth and M by sex, maturity, weight), SS3's selectivity forms and their parameters as start
# values. Both fleets have retention in SS3 (a logistic curve in length; for the trawlers its inflection follows a
# random walk from 2005). FLacc reads it: the catch is the retained catch, the retained and the discarded length
# samples are fitted separately (the discard samples as gears <fleet>_disc, predicted through their fleet), and
# SS3's discard amounts are fitted too.
inp <- flacc_input(rep, type = "ss3rep", sel_form = "ss3", verbose = FALSE)

# ------------------------------------------------------------------------------------------------------------------
# Step 3: The data
# ------------------------------------------------------------------------------------------------------------------
# Look at the data before fitting: which years each source covers, and how big the samples are.
d <- inp$data
c(years = paste(range(d$years), collapse = "-"), fleets = paste(d$fleets, collapse = ", "),
  `length gears` = paste(d$gears, collapse = ", "), indices = paste(names(d$indices), collapse = ", "),
  discards = nrow(d$discards), sexes = d$biol$nsex)

plot(inp$data)

# ------------------------------------------------------------------------------------------------------------------
# Step 4: The settings
# ------------------------------------------------------------------------------------------------------------------
# The converter set the model-wide settings from the SS3 run (sexes, recruitment, likelihoods). flacc_spec() lists
# what will be estimated, the fleet table the choices per fleet, gear and index:
flacc_spec(inp$data, inp$settings)
flacc_fleets(inp$data, inp$settings)[, c("name", "catch", "comps", "index", "sel", "comp_part", "q_group")]
str(inp$settings$retention$FL1_Trawls[c("infl", "width", "asym")])

# ------------------------------------------------------------------------------------------------------------------
# Step 5: Step 1: the SS3 approximation
# ------------------------------------------------------------------------------------------------------------------
# Selectivity fixed at SS3's estimates; FLacc estimates R0, the recruitment deviations, F and the catchabilities. If
# this step does not come close to SS3, the difference is in the data or the structure, not in selectivity:
inp1 <- flacc_input(rep, type = "ss3rep", sel_form = "ss3", sel = "fixed", verbose = FALSE)
f1 <- fit_flacc_input(inp1)
f1

# ------------------------------------------------------------------------------------------------------------------
# Step 6: Step 2: selectivity estimated
# ------------------------------------------------------------------------------------------------------------------
# update_flacc() refits step 1 with SS3's fixed values only (sel_fixed) and SS3's estimates as start values
# (sel_init), so the selectivity parameters are estimated too:
f2 <- update_flacc(f1, sel_fixed = inp$sel_fixed, sel_init = inp$sel_init, map = NULL)
f2

# ------------------------------------------------------------------------------------------------------------------
# Step 7: FLacc against SS3
# ------------------------------------------------------------------------------------------------------------------
ts3 <- rep$timeseries[rep$timeseries$Era == "TIME", ]
ts3 <- aggregate(cbind(SpawnBio, Recruit_0) ~ Yr, ts3[, c("Yr", "SpawnBio", "Recruit_0")], sum)
d <- inp$data
fits <- list("SS3 approximation" = f1, "selectivity estimated" = f2)
trj <- rbind(data.table(model = "SS3", year = ts3$Yr, SSB = ts3$SpawnBio, R = ts3$Recruit_0),
             rbindlist(lapply(names(fits), function(m)
               data.table(model = paste("FLacc", m), year = d$years, SSB = fits[[m]]$report$SSB, R = fits[[m]]$report$R))))
ggplot(melt(trj, id.vars = c("model", "year")), aes(year, value, colour = model, linetype = model)) + geom_line() +
  facet_wrap(~variable, ncol = 1, scales = "free_y") + scale_linetype_manual(values = c(1, 1, 2)) +
  labs(x = NULL, y = NULL, colour = NULL, linetype = NULL) + theme(legend.position = "top")

# SS3's unfished and last-year SSB from its time series (the derived quantities of this report are empty)
tsa <- rep$timeseries; ey <- rep$endyr; ny <- length(d$years)
ssb0_3 <- sum(tsa$SpawnBio[tsa$Era == "VIRG"]); ssbl_3 <- sum(tsa$SpawnBio[tsa$Era == "TIME" & tsa$Yr == ey])
tab <- rbindlist(lapply(names(fits), function(m) { f <- fits[[m]]
  data.table(model = paste("FLacc", m), SSB0 = signif(f$report$SSB0, 4), SSB_last = signif(f$report$SSB[ny], 4),
             `SSB/SSB0` = round(f$report$SSB[ny] / f$report$SSB0, 3), `max gradient` = signif(f$maxgrad, 2),
             seconds = round(f$time[["total"]], 1)) }))
tab <- rbind(data.table(model = "SS3", SSB0 = signif(ssb0_3, 4), SSB_last = signif(ssbl_3, 4),
                        `SSB/SSB0` = round(ssbl_3 / ssb0_3, 3)), tab, fill = TRUE)
knitr::kable(tab)

# With SS3's selectivity and retention (step 1), FLacc reproduces SS3's SSB within about 10% over the whole series
# and its status in 2025. Estimating selectivity (step 2) lowers the status a little (SSB about 10% below SS3's).
# Without retention (the retained lengths read as whole catch and the discards left out), the same steps gave
# 0.33-0.35: retention matters for this stock.

# ------------------------------------------------------------------------------------------------------------------
# Step 8: Diagnostics (selectivity estimated)
# ------------------------------------------------------------------------------------------------------------------

# ------------------------------------------------------------------------------------------------------------------
# Step 9: Convergence
# ------------------------------------------------------------------------------------------------------------------
# flacc_check() looks at the gradient, the Hessian, parameters at bounds and large standard errors:
flacc_check(f2)

# ------------------------------------------------------------------------------------------------------------------
# Step 10: Fits and residuals
# ------------------------------------------------------------------------------------------------------------------
plot_index_flacc(f2)
plot_runs_flacc(f2, "index")

# Runs tests: green panels pass (no pattern in the residuals), red ones fail; shading marks 3 SD.
plot_mlen_flacc(f2)
plot_runs_flacc(f2, "mlen")
plot_comps_flacc(f2)
plot_resid_flacc(f2)

# ------------------------------------------------------------------------------------------------------------------
# Step 11: Retrospective analysis and hindcasts
# ------------------------------------------------------------------------------------------------------------------
# Five peels: the last 1-5 years of index, length and discard data are removed (catch kept) and the model refitted.
# flacc2ss3rep() turns the peels into SS3-like reports for ss3diags2. Mohn's rho measures the drift of SSB and F;
# the hindcasts predict the removed observations, and MASE below 1 means they beat a naive (last-value) prediction.
ro <- flacc_retro(f2, peels = 0:5, fast = TRUE, cores = 2)

rr <- flacc2ss3rep(ro)
ss3_mohn(rr)[peel == "Combined"]
ss3plot_retro(ss3_retro(rr))
ss3plot_hcxval(ss3_hindcast(rr))           # indices
ss3plot_hcxval(ss3_hindcast(rr, "len"))    # mean length

# ------------------------------------------------------------------------------------------------------------------
# Step 12: Diagnostic scorecard
# ------------------------------------------------------------------------------------------------------------------
ss3_scorecard(list(`FLacc` = flacc2ss3rep(f2)), retro = list(`FLacc` = rr), quant = "len")

# ------------------------------------------------------------------------------------------------------------------
# Step 13: Jitter and likelihood profile
# ------------------------------------------------------------------------------------------------------------------
# Six refits from jittered start values (if one ends lower, the f2 was not at the minimum), and the objective by
# data source over unfished recruitment R0:
jt <- flacc_jitter(f2, n = 6, fast = TRUE, cores = 2)
pr <- flacc_profile(f2, "R0", values = f2$report$R0 * exp(seq(-0.4, 0.4, by = 0.1)), fast = TRUE, cores = 2)

jt
plot(pr)

# ------------------------------------------------------------------------------------------------------------------
# Step 14: Results
# ------------------------------------------------------------------------------------------------------------------
plot(f2)                           # stock status: SSB, F, recruitment, catch, SSB/SSBmsy, F/Fmsy
plot_kobe_flacc(f2)
plot_sel_flacc(f2)
plot_fapic_flacc(f2)
plot_eqcurves_flacc(f2)

# Dynamic B0 (the stock without fishing, with the same recruitment), the SSB lost to each fleet, the cohort check
# (do cohorts fade in the survey as the model says?) and the sex ratio:
plot_dynB0_flacc(flacc_dynB0(f2))
plot_partial_impact(flacc_partial_impact(f2))
plot_cohort_flacc(flacc_cohort(f2))
plot_sexratio_flacc(f2)

# ------------------------------------------------------------------------------------------------------------------
# Step 15: Forecasts
# ------------------------------------------------------------------------------------------------------------------
# Ten years at constant F as fractions of Fmsy, recruitment from the stock-recruitment relationship with
# autocorrelated deviations, 500 draws from the estimates and their covariance:
pj <- flacc_project(f2, fmsy = c(0, 0.5, 0.75, 1, 1.25), nyears = 10)

plot_flacc_projection(pj)
flacc_fwdtable(pj)
plot_flacc_kobematrix(flacc_kobematrix(pj))
