# ==================================================================================================================
# FLacc case study: Snapper: two sexes and age-length keys
# Sexual growth dimorphism, sexed and unsexed lengths, and age-length samples, in a simulated reef snapper
#
# Step-by-step script of the FLacc user guide page https://henning-winker.github.io/FLacc/data-moderate/snapper.html
# The data ship with FLacc: system.file("extdata", ..., package = "FLacc"). Run the steps in order; the
# longer ones (fits, retrospectives, forecasts) take seconds to a few minutes.
# Made from guide/data-moderate/snapper.qmd by dev/make_case_scripts.py; edit the page, not this file.
# ==================================================================================================================

library(FLacc)
library(FLCore)
library(ggplot2)
library(ss3diags2)    # diagnostics: retrospective, hindcasts, scorecard
library(data.table)

# Many snappers grow differently by sex: here males reach about 70% of the female asymptotic length. A one-sex model
# fitted to pooled lengths reads the small males as fish that died young. This page fits the two-sex model of FLacc,
# uses age-length samples to estimate growth by sex, and compares it with the usual pooled model with female growth.

# ------------------------------------------------------------------------------------------------------------------
# Step 1: The simulation
# ------------------------------------------------------------------------------------------------------------------
# The data come from the sex-structured reef snapper (Lutjanus bohar) of the FLicc paper, simulated with FLOSS
# (om_sex(), 15 growth groups per sex):
#
#  - Females: von Bertalanffy Linf 71.4 cm, k 0.21, t0 −0.1; M 0.325; maturity at length L50 34.5, L95 48.8 cm.
#  - Males: Linf 50.0 cm (0.7 × female), k 0.30, the same M; not in the spawning biomass.
#  - Stock-recruitment: Beverton-Holt, steepness 0.68, recruitment SD 0.5, recruits split 50:50.
#  - Fishing: traps (dome-shaped), gillnet (dome-shaped) and linefish (logistic) share one apical F, which
# rises from 1970, peaks near F at 20% SPR in the late 1990s and stays near F at 47% SPR from about 2003.
#
# dev/snapper_guide_data.R builds the operating model and draws the data of one simulated stock:
#
# | Data | Years | Sample |
# | Catch by fleet | 1970-2025 | CV 0.1 |
# | Survey biomass index | 2001-2025 | start of year, CV 0.25 |
# | Survey lengths, sexed | 2001-2025 | 300 a year |
# | Linefish lengths, sexed | 2011-2025 | 300 a year |
# | Gillnet lengths, unsexed | 2016-2025 | 300 a year |
# | Trap lengths, unsexed | 2021-2025 | 200 a year |
# | Aged fish from the linefish catch, sexed | 2021-2025 | 200 a year, by quarter of capture |
sn <- readRDS(system.file("extdata", "snapper.rds", package = "FLacc"))
names(sn)

# ------------------------------------------------------------------------------------------------------------------
# Step 2: Data
# ------------------------------------------------------------------------------------------------------------------
# The life history goes in by sex, list(F = , M = ). Growth and M are the true values here; the age-length samples
# are used to estimate growth below.
lhF <- c(as.list(sn$lh$F), s = sn$lh$s, sigR = sn$lh$sigR, tmax = sn$lh$tmax)
lhM <- c(as.list(sn$lh$M), s = sn$lh$s, sigR = sn$lh$sigR, tmax = sn$lh$tmax)
round(rbind(female = unlist(lhF[c("linf", "k", "t0", "M", "L50", "L95")]),
            male = unlist(lhM[c("linf", "k", "t0", "M", "L50", "L95")])), 3)

# Sexed length compositions are FLQuants with units F and M; unsexed ones have the single unit unique and are
# predicted as the sum over sexes:
sapply(sn$lfd, function(q) paste(dimnames(q)$unit, collapse = "+"))

# The age-length samples are one row per aged fish: gear, year, age, length class, sex and the time of year of
# capture:
head(sn$alk, 3)
table(sn$alk$sex, sn$alk$year)

dat <- flacc_data(catch = sn$catch, lfd = sn$lfd, lhpar = list(F = lhF, M = lhM), alk = sn$alk,
                  sel_fun = c(traps = "dsnormal", gillnet = "normal", linefish = "logistic", survey = "logistic"),
                  surveys = "survey",
                  timing = list(traps = "continuous", gillnet = "continuous", linefish = "continuous", survey = 0),
                  indices = list(survey = sn$index), index.sel = c(survey = "survey"), index.time = c(survey = 0))
dat

plot(dat)

# ------------------------------------------------------------------------------------------------------------------
# Step 3: The two-sex model
# ------------------------------------------------------------------------------------------------------------------
# Two sexes need no setting: they follow from the life history by sex. Growth by sex is estimated from the age-
# length samples (est_growth), and F is estimated as a parameter by fleet and year, which converges more cleanly
# here than the hybrid method:
st <- list(ngtg = 1, F_method = "parameter", est_growth = c("linf", "k"))
flacc_spec(dat, st)

fit <- fit_flacc(dat, st)

flacc_check(fit)
flacc_status(fit, truth = sn$truth)

# The age-length samples recover the growth of both sexes (true Linf 71.4 and 50.0 cm, k 0.21 and 0.30):
pp <- flacc_pars(fit)
pp[grepl("^growth", pp$name), c("name", "value", "se")]

plot_vb_flacc(fit)

# ------------------------------------------------------------------------------------------------------------------
# Step 4: Alternatives
# ------------------------------------------------------------------------------------------------------------------
# Three alternatives, each one line:
#
#  - two sexes without the age-length samples, growth fixed at the true values;
#  - pooled sexes with female growth: the sexed lengths summed, one sex with the female life history (the usual
# practice when sexes are not separated);
#  - catch + length: the two-sex model with the age-length samples but without the survey (index and survey
# lengths).
dat_noalk <- flacc_data(catch = sn$catch, lfd = sn$lfd, lhpar = list(F = lhF, M = lhM),
                        sel_fun = c(traps = "dsnormal", gillnet = "normal", linefish = "logistic", survey = "logistic"),
                        surveys = "survey",
                        timing = list(traps = "continuous", gillnet = "continuous", linefish = "continuous", survey = 0),
                        indices = list(survey = sn$index), index.sel = c(survey = "survey"), index.time = c(survey = 0))
fit_noalk <- fit_flacc(dat_noalk, list(ngtg = 1, F_method = "parameter"))

lfd_pooled <- FLQuants(lapply(sn$lfd, function(q) {
  if (dim(q)[3] == 1) return(q)
  u <- unitSums(q); dimnames(u)$unit <- "unique"; u
}))
dat_pooled <- flacc_data(catch = sn$catch, lfd = lfd_pooled, lhpar = lhF,
                         sel_fun = c(traps = "dsnormal", gillnet = "normal", linefish = "logistic", survey = "logistic"),
                         surveys = "survey",
                         timing = list(traps = "continuous", gillnet = "continuous", linefish = "continuous", survey = 0),
                         indices = list(survey = sn$index), index.sel = c(survey = "survey"), index.time = c(survey = 0))
fit_pooled <- fit_flacc(dat_pooled, list(ngtg = 1, F_method = "parameter"))

dat_cl <- flacc_data(catch = sn$catch, lfd = sn$lfd[c("traps", "gillnet", "linefish")], lhpar = list(F = lhF, M = lhM),
                     alk = sn$alk, sel_fun = c(traps = "dsnormal", gillnet = "normal", linefish = "logistic"),
                     timing = list(traps = "continuous", gillnet = "continuous", linefish = "continuous"))
fit_cl <- fit_flacc(dat_cl, st)

# ------------------------------------------------------------------------------------------------------------------
# Step 5: Comparison
# ------------------------------------------------------------------------------------------------------------------
fits <- list(`two sexes + ALK` = fit, `two sexes, no ALK` = fit_noalk, `pooled, female growth` = fit_pooled,
             `catch + length` = fit_cl)
truth <- data.frame(year = sn$truth$year, quant = "SSB/SSB0", value = sn$truth$B_B0)

plot_trj_flacc(fits, type = "SSB/SSB0", truth = truth)

flacc_status(fits, truth = sn$truth)

# The pooled model with female growth is far too pessimistic: the small males look like fish that died before
# reaching the female sizes, so it estimates much higher mortality from fishing. The two-sex models with the survey
# track the truth.
#
# One simulated stock can be lucky or unlucky. Over 10 stocks drawn from the same simulation
# (dev/snapper_guide_check.R), the error in the last-year SSB/SSB0 was:
#
# | Model | Median error | Mean error | 10-90% range |
# | Two sexes + age-length samples, growth estimated | 0% | +2% | −14% to +29% |
# | Two sexes, growth known, no age-length samples | −5% | −2% | −18% to +14% |
# | Pooled sexes, female growth | −61% | −60% | −70% to −51% |
# | Catch + length (no survey), two sexes, growth estimated | +46% | +51% | +29% to +88% |
#
# The two-sex model is unbiased, with growth known or estimated from the age-length samples. The pooled model with
# female growth is pessimistic in every stock, as in the FLicc paper (−26% to −42% in SPR). Without the survey the
# model has no information on the stock's scale other than the catch, and estimating growth as well makes it clearly
# optimistic: here the index matters more than the age-length samples.

# ------------------------------------------------------------------------------------------------------------------
# Step 6: Diagnostics
# ------------------------------------------------------------------------------------------------------------------
# For the two-sex model with the age-length samples.

# --- Fits and residuals ---
plot_index_flacc(fit)
plot_runs_flacc(fit, "index")

plot_mlen_flacc(fit)
plot_runs_flacc(fit, "mlen")
plot_comps_flacc(fit)
plot_resid_flacc(fit)

# The sex ratio at length in the sexed samples, observed and predicted:
plot_sexratio_flacc(fit)

# --- Retrospective analysis and hindcasts ---
ro <- flacc_retro(fit, peels = 0:5, fast = TRUE, cores = 2)

rr <- flacc2ss3rep(ro)
ss3_mohn(rr)[peel == "Combined"]
ss3plot_retro(ss3_retro(rr))
ss3plot_hcxval(ss3_hindcast(rr))           # index
ss3plot_hcxval(ss3_hindcast(rr, "len"))    # mean length
ss3_scorecard(list(snapper = flacc2ss3rep(fit)), retro = list(snapper = rr), quant = "len")

# ------------------------------------------------------------------------------------------------------------------
# Step 7: Results
# ------------------------------------------------------------------------------------------------------------------
plot(fit)                           # stock status: SSB, F, recruitment, catch, SSB/SSBmsy, F/Fmsy
plot_kobe_flacc(fit)
plot_sel_flacc(fit)
plot_fapic_flacc(fit)
plot_eqcurves_flacc(fit)

plot_dynB0_flacc(flacc_dynB0(fit))
plot_partial_impact(flacc_partial_impact(fit))

# ------------------------------------------------------------------------------------------------------------------
# Step 8: Forecasts
# ------------------------------------------------------------------------------------------------------------------
pj <- flacc_project(fit, fmsy = c(0, 0.5, 0.75, 1, 1.25), nyears = 10)

plot_flacc_projection(pj)
flacc_fwdtable(pj)
plot_flacc_kobematrix(flacc_kobematrix(pj))
