# ==================================================================================================================
# FLacc case study: Pandalus (pra.27.3a4a): the SS3 structure in FLacc
# Seasons, sex change, retention and discards; reproducing SS3, then refitting
#
# Step-by-step script of the FLacc user guide page https://henning-winker.github.io/FLacc/integrated/pandalus.html
# The data ship with FLacc: system.file("extdata", ..., package = "FLacc"). Run the steps in order; the
# longer ones (fits, retrospectives, forecasts) take seconds to a few minutes.
# Made from guide/integrated/pandalus.qmd by dev/make_case_scripts.py; edit the page, not this file.
# ==================================================================================================================

# Northern shrimp (Pandalus borealis) in the Skagerrak and Norwegian Deep (ICES 3.a and 4.a East) is assessed with
# SS3 in a structure well beyond an annual age-structured model: four seasons, two areas (3.a and 4.a, no movement),
# two sexes with sex change (shrimp are born male and turn female at age 2-3), six fishing fleets by area with
# retention and discards, and two surveys. The SS3 example in ss3diags2 holds the fitted model and its input files.
#
# FLacc's main model (fit_flacc()) now holds this structure with switchable modules, all off by default:
#
#  - seasons of any length (nseason, season_dur), M by season and age, F by season (as parameters or
# hybrid, solved to each season's catch), samples at their time in the season;
#  - sex change by age (sex_change), here at the start of every season, with exact equilibria;
#  - areas (areas): the stock's rows repeated by area, each with its share of the recruits (a base share and
# random-walk deviations by year); fleets fish and surveys sample their area; one spawning stock;
#  - retention and discards (retention): logistic retention in length by fleet with random-walk deviations of
# the inflection, discard mortality, discards fitted, length samples of the retained, discarded or whole catch;
#  - SS3's conventions where they matter: initial F by season and fleet with the equilibrium catch, robust catch
# likelihood, CompressBins and addtocomp, first-year recruitment from the stock-recruitment curve, exact sum-to-zero
# of the main recruitment deviations, SS3's length keys at the start and middle of each season.
#
# The separate seasonal-spatial engine that FLacc used for this stock until now (R/flacc_ssa.R) is retired: it still
# reads the SS3 report (ss3rep_to_flacc_ssa()), and it is kept as a test of the main model.
suppressPackageStartupMessages({
  library(FLCore); library(ggplotFL); library(FLRef); library(FLacc); library(ss3diags2)
  library(ggplot2); library(data.table)
})

# ------------------------------------------------------------------------------------------------------------------
# Step 1: The SS3 run
# ------------------------------------------------------------------------------------------------------------------
# The SS3 report (r4ss::SS_output(), SS3 3.30.22) as stored in ss3diags2:
rep <- readRDS(system.file("extdata", "pra_3a4a/pra.27.3a4a.rds", package = "FLacc"))
c(seasons = rep$nseasons, areas = rep$nareas, sexes = rep$nsexes, ages = rep$accuage, years = paste(rep$startyr, rep$endyr, sep = "-"))
data.table(fleet = rep$FleetNames, type = c("fishery", "bycatch", "survey")[rep$fleet_type], area = rep$fleet_area)

dq <- rep$derived_quants
knitr::kable(data.table(quantity = c("SSB0", "SSB 2024", "SSB 2024 / SSB0"),
                        SS3 = signif(c(dq["SSB_Virgin", "Value"], dq["SSB_2024", "Value"], dq["SSB_2024", "Value"] / dq["SSB_Virgin", "Value"]), 4)))

# ------------------------------------------------------------------------------------------------------------------
# Step 2: FLacc input
# ------------------------------------------------------------------------------------------------------------------
# ss3rep_to_flacc_ssa() reads the SS3 report: catch and discards by season, length compositions by fleet, season and
# partition, indices, SS3's biology by season (length keys, M), the sex change, the recruitment split, selectivity,
# retention and their deviations. ssa_to_flacc() turns it into data and settings of the main model:
d <- ss3rep_to_flacc_ssa(rep)
b <- ssa_to_flacc(d)

# ------------------------------------------------------------------------------------------------------------------
# Step 3: The data
# ------------------------------------------------------------------------------------------------------------------
b$data

plot(b$data)

# The fleet table has one row per fleet, survey and sample gear (fleet × season × partition); the first rows:
head(flacc_fleets(b$data, b$settings), 12)

# The modules switched on (settings), in brief:
st <- b$settings
str(st[c("nseason", "season_dur", "sex_change", "rec_first", "rec_sum0", "catch_lik", "comp_catch")], max.level = 1, give.attr = FALSE)
str(st$areas, max.level = 1, give.attr = FALSE)
str(st$retention[[1]], max.level = 1, give.attr = FALSE)

# The length samples are held by one gear per fleet, season and partition (retained, discarded or whole catch),
# linked to their fleet (comp_fleet), with SS3's pooled upper bins (comp_nkeep) and added constant:
c(gears = length(b$data$gears), sample_gears = length(b$names$comp_gears), samples = length(d$comps))
head(unlist(st$comp_fleet), 6)

# ------------------------------------------------------------------------------------------------------------------
# Step 4: FLacc at SS3's estimates
# ------------------------------------------------------------------------------------------------------------------
# Started at SS3's estimates, without optimising, the main model reproduces the retired engine (and so SS3):
f0 <- suppressWarnings(fit_flacc(b$data, settings = st, sel_init = b$sel_init, start = b$start,
                                 control = list(iter.max = 0, eval.max = 1), newton = 0, se = FALSE))
r0 <- f0$obj$report(f0$obj$par)
o0 <- FLacc:::ssa_run(d, FLacc:::ssa_start(d))
s3 <- d$ss3$SSB[match(d$years, d$ss3$SSB[[1]]), 2]
data.table(quantity = c("SSB0", "SSB ratio to the engine (range)", "SSB ratio to SS3 (range)", "R ratio to the engine (range)"),
           value = c(sprintf("%.1f (engine %.1f, SS3 %.1f)", r0$SSB0, o0$SSB0, d$ss3$SSB0),
                     paste(round(range(r0$SSB / o0$SSB), 5), collapse = " - "), paste(round(range(r0$SSB / s3), 4), collapse = " - "),
                     paste(round(range(r0$R / o0$R), 5), collapse = " - ")))

# ------------------------------------------------------------------------------------------------------------------
# Step 5: Fit
# ------------------------------------------------------------------------------------------------------------------
# FLacc estimates what SS3 estimates: R0, the recruitment deviations, the recruitment split and its deviations,
# selectivity and retention by fleet with the retention deviations, initial F by season and fleet, F by season for
# the fleets with F as parameters (the others hybrid) and the survey catchabilities:
fit <- fit_flacc(b$data, settings = st, sel_init = b$sel_init, start = b$start,
                 control = list(iter.max = 3000, eval.max = 6000), newton = 2, se = TRUE)
c(parameters = length(fit$opt$par), seconds_with_Hessian = round(fit$time[["total"]]),
  convergence = fit$opt$convergence, max_gradient = signif(fit$maxgrad, 2), Hessian_pd = fit$sdrep$pdHess)

# ------------------------------------------------------------------------------------------------------------------
# Step 6: Comparison with SS3
# ------------------------------------------------------------------------------------------------------------------
# plot_compare_flacc() puts FLacc and SS3 on the same definitions: F is SS3's (Z - M averaged over ages 1-3, read
# from the report), catch is the dead catch (landings and dead discards), and B/Btgt and F/Ftgt use SS3's benchmark,
# Btgt = 30% SSB0 and Ftgt the F that gives it (FLacc's own, from its fit). Intervals are 95%, lognormal from SS3's
# standard deviations and from FLacc's sdreport.
flacc_ss3_basis(rep)

plot_compare_flacc(list(SS3 = rep, FLacc = fit))

cmp <- as.data.table(plot_compare_flacc(list(SS3 = rep, FLacc = fit), data = TRUE))
dcast(cmp[year == max(year)], quant ~ model, value.var = "est")[, ratio := round(FLacc / SS3, 4)][]

data.table(SSB_ratio_range = paste(round(range(fit$report$SSB / s3), 4), collapse = " - "),
           SSB_ratio_2024 = round(tail(fit$report$SSB / s3, 1), 4), SSB0 = round(fit$report$SSB0), SSB0_SS3 = round(d$ss3$SSB0))

# Dynamics by area: SSB, total biomass at the start of the year, recruitment and dead catch in 3.a and 4.a, FLacc
# against SS3, and the share of each area:
plot_area_flacc(list(SS3 = rep, FLacc = fit), areas = c("3.a", "4.a"))

plot_area_flacc(list(SS3 = rep, FLacc = fit), type = c("SSB", "Recruitment"), share = TRUE, areas = c("3.a", "4.a"))

# ------------------------------------------------------------------------------------------------------------------
# Step 7: Diagnostics with ss3diags2
# ------------------------------------------------------------------------------------------------------------------
# flacc2ss3rep() writes the FLacc fit as an SS3-style report, with SS3's seasons, areas and partitions (retained,
# discarded or whole catch), so ss3diags2 runs on it as on SS3. Season colours follow r4ss.
rp <- flacc2ss3rep(fit)
ss3_fleets(rp)

# Retained catch by fleet, season and area (FLacc's observed catch, as SS3):
ss3plot_catch(ss3_catch(rp), by = c("season", "area"))

# Discards by fleet and season (observed), and the fits of FLacc and SS3 (summed over seasons):
ss3plot_catch(ss3_discards(rp), by = "season", ylab = "Discards (t)")
plot_discards_flacc(fit, ss3 = rep)

# Survey indices (season 3) with the FLacc fit, SS3 for comparison:
ss3plot_indices(ss3_indices(rp), fit = ss3_indices(rp, what = "exp"), by = "season") + labs(title = "FLacc")
ss3plot_indices(ss3_indices(rep), fit = ss3_indices(rep, what = "exp"), by = "season") + labs(title = "SS3")

# Runs tests of the index residuals:
ss3plot_runs(ss3_iresid(rp, "cpue"))

# Length compositions by fleet and partition, pooled over years, coloured by season (FLacc fit as lines):
lf <- ss3_lencomp(rp); lfe <- ss3_lencomp(rp, what = "exp")

ss3plot_comps(lf, fit = lfe, fleets = c("DK3a", "NOR3a", "SWE3a"), by = "season")

ss3plot_comps(lf, fit = lfe, fleets = c("DK4a", "NOR4a", "SWE4a"), by = "season")

# The surveys by sex (protandry: the large shrimp are females), and their Pearson residuals:
ss3plot_comps(lf, fit = lfe, fleets = c("NORSURVEY3a", "NORSURVEY4a"), by = "unit")

ss3plot_resid(ss3_resid(rp, fleets = c("NORSURVEY3a", "NORSURVEY4a")))

# Mean length by fleet and partition with the runs test:
ss3plot_runs(ss3_iresid(rp, "len"))

# Selectivity and retention at length in 2024:
ss3plot_sel(ss3_sel(rp), ret = ss3_sel(rp, "ret"))

# The stock by area (SSB, biomass and recruits) and F at age:
ss3plot_byarea(ss3_byarea(rp))

ss3plot_fa(ss3_fa(rp))

# Partial F by country (Denmark, Norway, Sweden; both areas):
countries <- list(Denmark = c("DK3a", "DK4a"), Norway = c("NOR3a", "NOR4a"), Sweden = c("SWE3a", "SWE4a"))

ss3plot_partialF(ss3_partialF(rp, groups = countries))

# ------------------------------------------------------------------------------------------------------------------
# Step 8: Retrospective analysis and hindcasts
# ------------------------------------------------------------------------------------------------------------------
# Five peels: the observations (indices, length compositions, discards) of the last 1-5 years are removed and the
# model refitted (catch kept), so each peel also predicts the removed observations (hindcasts, MASE). Each peel
# starts from the full fit (fast = TRUE: a quick search finished with Newton steps).
ro <- flacc_retro(fit, peels = 0:5, fast = TRUE, cores = 2)

rr <- flacc2ss3rep(ro)        # one SS3-like report per peel, for ss3diags2
ss3_mohn(rr)[peel == "Combined"]

ss3plot_retro(ss3_retro(rr))

ss3plot_hcxval(ss3_hindcast(rr)) + labs(title = "Indices")

ss3plot_hcxval(ss3_hindcast(rr, "len")) + labs(title = "Mean length")

# ------------------------------------------------------------------------------------------------------------------
# Step 9: Reference points
# ------------------------------------------------------------------------------------------------------------------
# With seasons the per-recruit equilibrium is walked season by season: M by season and age, each fleet's seasonal F
# pattern of the last three years, retained yield, and the sex change at the start of every season. SS3's benchmark
# for this stock is the F that keeps SSB at 30% of SSB0 (forecast option "MSY: set to F(Btgt)", Btgt 0.3):
rpts <- flacc_refpts(fit)
Ft <- rpts[["F_SB30"]]; pb <- flacc_prbrp(fit, Fseq = c(0, Ft))
Req <- FLacc:::eq_recruit(pb$SBPR[2], "bevholt", fit$report$R0, fit$report$SSB0, fit$report$h %||% fit$data$biol$h)
knitr::kable(data.table(quantity = c("SSB0", "SSB at Btgt (30% SSB0)", "SPR at Btgt", "retained yield at Btgt"),
  FLacc = signif(c(fit$report$SSB0, Req * pb$SBPR[2], pb$SBPR[2] / pb$SBPR[1], Req * pb$YPR[2]), 5),
  SS3 = signif(c(dq["SSB_Virgin", "Value"], dq["SSB_MSY", "Value"], dq["SPR_Btgt", "Value"], dq["Ret_Catch_MSY", "Value"]), 5)), format.args = list(scientific = FALSE, big.mark = ","))

# SPR and SSB at the target agree; the retained yield is about 1% higher in FLacc, which takes selectivity,
# retention and the fleets' F shares of the last three years where SS3 averages over its benchmark years.

# ------------------------------------------------------------------------------------------------------------------
# Step 10: Results and forecasts
# ------------------------------------------------------------------------------------------------------------------

# ------------------------------------------------------------------------------------------------------------------
# Step 11: Results
# ------------------------------------------------------------------------------------------------------------------
plot(fit)                           # stock status: SSB, F, recruitment, catch, SSB/SSBmsy, F/Fmsy
plot_kobe_flacc(fit)
plot_sel_flacc(fit)
plot_eqcurves_flacc(fit)

# Dynamic B0 (the stock without fishing, with the same recruitment). F at age by fleet and the SSB lost to each
# fleet are not yet available for seasonal models.
plot_dynB0_flacc(flacc_dynB0(fit))

# ------------------------------------------------------------------------------------------------------------------
# Step 12: Forecasts
# ------------------------------------------------------------------------------------------------------------------
# Ten years at constant F as fractions of Fmsy, recruitment from the stock-recruitment relationship with
# autocorrelated deviations, 500 draws from the estimates and their covariance:
pj <- flacc_project(fit, fmsy = c(0, 0.5, 0.75, 1, 1.25), nyears = 10)

plot_flacc_projection(pj)
flacc_fwdtable(pj)
plot_flacc_kobematrix(flacc_kobematrix(pj))

# ------------------------------------------------------------------------------------------------------------------
# Step 13: FLStockR
# ------------------------------------------------------------------------------------------------------------------
# flacc2FLStockR() turns the fit into an FLStockR (FLRef): numbers, M and F by age and year (seasons, sexes and
# areas combined), landings and discards by age from the fleets' retention, the reference points (Btgt = SSBmsy,
# Ftgt = Fmsy as Fbar, MSY as landings, Blim and Bthr at 30% and 50% of Btgt), and 100 parameter draws from the
# covariance of the fit. The FLR slots reproduce the model: SSB, landings, discards, recruitment and survival. F and
# M by age are FLR's annual aggregates over seasons, sexes and areas (from survival and catch at age), so m and Fbar
# differ from the model's input M and its own Fbar by a few percent:
stk <- flacc2FLStockR(fit, nsim = 100, seasons = FALSE, name = "pra")
flacc_flr_check(stk, fit)

plotAdvice(stk, rpts = iterMedians(stk@refpts)[c("Ftgt", "Btgt", "MSY", "B0", "R0", "Blim", "Bthr")])

# For SS3's benchmark, target = 0.3 sets Btgt = 30% SSB0 and Ftgt the F that gives it. plot_compare_flacc() also
# takes FLStocks, with intervals from the iterations; F is taken over SS3's ages 1-3 and F/Ftgt on the stock's own
# Fbar ages:
stk30 <- flacc2FLStockR(fit, nsim = 100, seasons = FALSE, target = 0.3, name = "pra")

plot_compare_flacc(list(SS3 = rep, FLStockR = stk30))

# ------------------------------------------------------------------------------------------------------------------
# Step 14: Run time
# ------------------------------------------------------------------------------------------------------------------
# The base model with the Hessian (as SS3 runs by default), both on this machine (2-core cloud machine): SS3
# 3.30.22.1 from the input files in FLaccWorld (pra_3a4a/data/ss3/); FLacc building, fitting and the Hessian.
rt <- data.table(stock = "pra_3a4a", model = c("SS3 (with Hessian)", "FLacc (with Hessian)"),
                 seconds = round(c(as.numeric(readLines(system.file("extdata", "pra_3a4a/ss3_runtime.txt", package = "FLacc"))), fit$time[["total"]]), 1),
                 machine = c("this machine", "this machine"))
rt[, ratio := round(seconds[1] / seconds, 1)][]

# ------------------------------------------------------------------------------------------------------------------
# Step 15: Next
# ------------------------------------------------------------------------------------------------------------------
#  - Movement between areas and two spawning units with mixing of adults or recruits.

# ------------------------------------------------------------------------------------------------------------------
# Step 16: Session
# ------------------------------------------------------------------------------------------------------------------
sessionInfo()
