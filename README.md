# FLacc: length-based assessment of cohort compositions in FLR

FLacc is the dynamic, age-structured sibling of [FLicc](https://github.com/Henning-Winker/FLicc)
(integrated catch curves). Each year's length composition, by fleet and sex, is built up from
the cohorts that produced it, with their own recruitment strength and accumulated fishing
mortality, instead of an equilibrium catch curve at that year's F. It fits **catch, indices, length
compositions, age-length keys and catch at age**, and reads Stock Synthesis (SS3) models directly, so an
SS3 assessment can be rebuilt, checked and simplified in FLacc.

Engine: [RTMB](https://github.com/kaskr/RTMB). Model structure adapted from SAMtool's RCM (Blue
Matter Science, GPL-3).

## Features

**Population dynamics**

- Age-structured, annual, with optional explicit **seasons** (`nseason`, seasonal F shares) and
  within-year timing by data source: fishery samples taken through the year (`"continuous"`,
  integrated over `znodes` points) or point samples such as surveys (a fraction of the year).
- **Growth-type groups** (`ngtg`, as FLicc and FLOSS): persistent growth variability, so that
  size-selective fishing removes fast growers (Lee's phenomenon); `ngtg = 1` gives a standard
  age-structured model.
- **Two sexes**: growth, M, maturity and selectivity by sex; sexed, unsexed and mixed length
  compositions; sex ratio at length fitted where sexes are sampled.
- Start unfished or at an equilibrium initial F (`init`, `Finit`); catch conditioning (F free by year
  and fleet) or F as a penalised random walk (`sigmaF`).

**Growth and natural mortality**

- Von Bertalanffy growth fixed or estimated (`est_growth`: Linf, k, t0, CV of length at age) with
  priors; SS3's form with length at a reference age (`growth_param = "L1"`, shared L1 across sexes);
  males as offsets from females (`sex_offset`); converters `vb_t0_to_L1()`, `vb_L1_to_t0()`,
  `flacc_growth_pars()`.
- M at age from the input; male M estimated relative to females (`est_Mm`); **Lorenzen M** from the
  model's own growth (`M_lorenzen`): M = Mref (L/Lref)^-c at mid-year length, anchored at an age or a
  range of ages, by sex or on one sex, with c fixed or estimated.

**Recruitment and stock-recruitment**

- Beverton-Holt (steepness h fixed or estimated with a prior, as FLSRTMB) or a smooth hockey stick.
- Stock Synthesis recruitment options: penalised or random-effect deviations, estimated sigmaR,
  main and early deviations, the **bias-adjustment ramp** (`bias_adj`; `flacc_biasramp()`), AR(1)
  deviations, a soft sum-to-zero constraint, and **regimes** of R0 or productivity
  (`rec_regimes`, `rec_regime_ref`) with time-varying SSB0/R0 as in SS3.

**Observations and likelihoods**

- Length compositions: multinomial or **Dirichlet-multinomial** (estimated weighting), weights by gear,
  Francis reweighting (`flacc_francis()`, `tune_flacc()`).
- Indices as in JABBA3: additive observation error, estimated extra SD by variance group, catchability
  groups and priors; numbers or biomass; own selectivity or linked to a fleet.
- Age-length keys (conditional age at length), catch at age, ageing error (`ageing_error()`).
- SS3 variance adjustments (`var_adj`).

**Selectivity**

- FLicc functions (`logistic`, `dsnormal`, `normal`, `binormal`, `bidsnormal`) and a half-normal (`hnormal`,
  asymptotic above the mode, SS3 pattern 24) with fixed
  parameters (`sel_fixed`), start values and priors (`sel_prior`).
- **Time-varying selectivity** (`sel_tv`) as SS3 parameter deviations: random walks of one or several
  parameters per gear (SS3 dev_link 3 / 23), which also give blocks (one deviation kept from a year on).

**Reference points and status**

- MSY, F_SPR_x, F_SB_x, F0.1, Blim/Flim, Fbar over chosen ages (`flacc_refpts()`, `flacc_refpts_h()`,
  `flacc_fbar()`); per-recruit curves (`flacc_prbrp()`); MVLN status draws (`flacc_mvln()`).
- **Dynamic B0** (`flacc_dynB0()`): native unfished history and the regulated dynamic B0 with
  recruitment productivity over a trailing window or the current STARS regime, with matching F targets.

**Inputs and outputs**

- One entry point, `flacc_input()`: an SS3 input folder (`ss3_to_flacc()`), an SS3 report
  (`ss3rep_to_flacc()`, keeps SS3's estimates for comparison), FLR objects (FLicc `FLQuants` /
  `FLStockLen`, JABBA3 `FLIndices`) or csv files. `fitacc()` takes FLicc's `fiticc()` arguments.
- Out: `FLStock`, `FLQuants`, `FLPar` reference points (`fit$flr`, `flacc_flr()`); an FLR operating model for
  FLOSS / MSE (`flacc2flr()`); an SS3-style report (`flacc2ss3rep()`) so that every
  [ss3diags2](https://github.com/Henning-Winker/ss3diags2) diagnostic and plot runs on a FLacc fit.

**Diagnostics**

- Retrospective peels, hindcast cross-validation (MASE), jitter and likelihood profiles
  (`flacc_retro()`, `flacc_jitter()`, `flacc_profile()`), in parallel, warm-started from the fit, with
  optional fast refits (`fast`, `flacc_freeze_growth()`) and profiles chained from the estimate outward.
- **Cohort check** (`flacc_cohort()`, `plot_cohort_flacc()`): observed against model-expected cohort
  decline in a survey, by age and period, a check on mortality at age independent of data weighting.
- Recruitment deviation check (`flacc_recdev_check()`), comparison with SS3 (`flacc_vs_ss3()`),
  Bayesian sampling with NUTS (`flacc_nuts()`).
- Plots: `flaccplot()` (ss3diags2 summary), fits, residuals, selectivity, sex ratio, length
  compositions, ridge plots with cohort tracks, data overview, and `plot_compare_flacc()` for several
  fits and SS3 reports on one plot (r4ss colours).

## Install

```r
remotes::install_github("Henning-Winker/FLacc", ref = "sex-alk")   # until merged into main
```

`r4ss` is only suggested: SS3 reports can be read from saved `SS_output()` lists (`.rds`).

## Examples

From an SS3 report:

```r
library(FLacc)
inp <- flacc_input("ss3_report.rds")                   # r4ss::SS_output() list saved as .rds
fit <- fit_flacc_input(inp)
fit
flaccplot(fit)                                          # ss3diags2 summary plot
plot_compare_flacc(list(SS3 = readRDS("ss3_report.rds"), FLacc = fit))
rr  <- flacc_retro(fit, peels = 0:5, cores = 2)         # retrospective peels
```

From FLicc-style inputs:

```r
fit <- fitacc(lfd, stklen, sel_fun = c(Linefish = "logistic", Survey = "dsnormal"),
              catch = catch, indices = idx, settings = list(ngtg = 13, obs_model = "dm"))
fit$flr$stock                                           # FLStock (also FLQuants and FLPar reference points)
flacc_mvln(fit)                                         # status draws
```

## Case studies

Eight step-by-step scripts ship with FLacc, with their data (`system.file("extdata", package = "FLacc")`), one per
case study of the [user guide](https://henning-winker.github.io/FLacc/):

```r
library(FLacc)
flacc_scripts()                          # list: emperor, rabbitfish, snapper (simulated); sole, herring,
                                         # Pacific hake (age-based); Pandalus, anglerfish (from SS3)
file.edit(flacc_scripts("emperor"))      # open one, then run it step by step
```

Worked assessments, one folder per stock with the model chain in `config.R`, are in
[FLaccWorld](https://github.com/Henning-Winker/FLaccWorld).

License: GPL (>= 3).
