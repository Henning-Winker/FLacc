#' FLacc settings
#'
#' Names and defaults follow FLicc (`fiticc(settings = )`) for growth groups, length
#' compositions, catch and reference points, and JABBA3 (`jb3_model()`, `jb3_priors()`) for the
#' indices, so the three packages can be set up alike.
#'
#' **Growth groups and lengths (FLicc)**
#' * `gtg_grid` (`"gh"`): spacing of the growth-type groups, `"gh"` (Gauss-Hermite nodes and weights; the best
#'   approximation of a normal spread with few groups) or `"equal"` (equally spaced over +-`maxsd`, normal weights).
#'   Five Gauss-Hermite groups are the default: in the FLacc paper simulation they removed the F bias of one group
#'   (Rosa Lee's phenomenon; -11% to -17% in F) at 3-5 times its run time, and more equally spaced groups were slower
#'   and no better (SS3's platoons and the SS-DL default of 5 likewise).
#' * `ngtg` (5), `maxsd` (3), `CVL` (0.1): growth-type groups, their range in SDs of Linf and
#'   the total CV of length at age. `cv_res`: within-group CV (default `CVL / sqrt(ngtg)`, as FLOSS;
#'   FLicc's GTGs have none, which a model with explicit ages needs for smooth gradients).
#'   `gtg_warm` (TRUE): with `ngtg` > 1 and no start values, start from a fit with one group (fitted first, without
#'   the Hessian); a fit with many groups from the default start can drift to a large-stock solution with F near zero.
#'   `restarts` (2): when nlminb stops with a gradient above 0.1 (e.g. relative convergence along a ridge such as M and
#'   R0), restart it from where it stopped, up to this many times, keeping the better solution.
#'   `runaway_retry` (TRUE): when a fit without start values is a runaway (F near zero in all years), refit from R0
#'   starts of 2, 0.5 and 4 times the default and keep the first refit that is not a runaway and has a lower objective
#'   (`fit$runaway_retry` records it). A runaway that remains is the optimum for these data (e.g. no information on the
#'   scale), not a start problem.
#' * `obs_model`: `"mn"` multinomial (default) or `"dm"` Dirichlet-multinomial;
#'   `dm_theta` `"saturating"` (alpha0 = beta) or `"linear"` (alpha0 = theta n, SS3's Dirichlet-multinomial
#'   option 1), as FLicc. `dm_lntheta`: start values of ln(theta) by gear (named; SS3's from [ss3rep_to_flacc()]);
#'   `dm_fixed`: gears whose theta is fixed at its start value. Theta is shared by a gear's length and age
#'   compositions; with `"linear"` ln(theta) is bounded at -5 and 5 as in SS3.
#' * `lambda.lfd`: weights of the length likelihoods by gear (default 1).
#'
#' **Catch, F and recruitment**
#' * `catch.sd` (0.05): SD of log catch (FLicc); one value, or one per fleet (named, or in fleet order), e.g. a
#'   larger SD for a discard fleet fitted to uncertain discard estimates (SS3 bycatch fleets); or a years x fleets
#'   matrix (columns by fleet name or in fleet order), SD by year as SS3's catch SE ([ss3rep_to_flacc()] sets it when
#'   SS3's SE changes over years). The F method (`"auto"`) and reference tables use the median by fleet.
#' * `sigmaF`: `NULL` (default) = F free in each year and fleet (catch conditioning, as RCM and
#'   JABBA3 `frw = "gaps"`); a number = random walk penalty on log F with that SD (FLicc).
#' * `init`: `"unfished"` or `"F"` (equilibrium at an estimated initial F of the first fleet).
#' * `Finit` (NULL): with `init = "F"`, a value fixes the initial F (for example from a fitted SS3
#'   model, where initial F is informed by an equilibrium catch); NULL estimates it.
#' * `spinup` (NULL): a spin-up period before the first data year instead of an equilibrium start, for series that
#'   start in a fished state. `list(years = "auto", min = 5, max = 20, start = "unfished", sigmaF = 0.2,
#'   dep_prior = NULL, share_years = 3)`: the model starts `years` earlier ("auto": min(max, max(min, min(plus group,
#'   round(log(20) / M))))) in equilibrium (`start` "unfished" or "F", an estimated initial F) and runs through the
#'   spin-up years with a random walk on log total F (SD `sigmaF`; the F split across fleets by their catch shares in
#'   the first `share_years` data years) and recruitment deviations, without data; the walk is linked to the first
#'   data year's total F. `dep_prior = c(median, sd)`: lognormal prior on SSB/SSB0 at the start of the spin-up.
#'   `F_prior`: F by fleet in the last spin-up year (e.g. FLicc's F by gear in the first length year; vector or
#'   `list(F =, sd = 0.3)`): lognormal prior on the total and the fleet shares of the spin-up F. `TRUE` takes the defaults.
#' * `Finit_est` (TRUE): FALSE fixes the initial F at `Finit` (e.g. FLicc's F by gear); a logical vector (one per
#'   season and fleet of a `Finit` matrix) estimates only some (SS3 phase > 0). `Finit_bounds` (c(1e-6, 3)): bounds
#'   of the initial F. `Finit_phase` (TRUE): when the initial F is estimated, fit first with it fixed at its start
#'   values, then free it from that fit (as SS3's phases).
#' * `init = "eqcatch"`, `catch_free`, `dep_prior`, `preset = "ssdl"`: SS-DL-style set-ups (Cope's data-limited
#'   Stock Synthesis tool): initial F by fleet only where the equilibrium catch `data$C_eq` > 0; length-only fits
#'   without catch (F by fleet and year, R0 fixed, relative results); a lognormal prior on SSB/SSB0 in one year
#'   (`list(median, sd, year)`, SSS); and SS-DL's defaults (hybrid F, catch SD 0.01, no recruitment deviations,
#'   sigR 0.5, `init = "eqcatch"`) for settings not given. See `flacc_ssdl_settings()`.
#' * `sigR`: SD of log recruitment deviations (default from `lhpar`); the start value when estimated.
#'
#' **Recruitment deviations (Stock Synthesis options)**
#' * `rec_devs`: `"penalised"` (default; deviations are fixed effects with a N(0, sigR) penalty, sigR
#'   fixed), `"random"` (random effects integrated out by the Laplace approximation, so sigR can be
#'   estimated; Thorson et al. 2019 style, recommended when sigR is unknown) or `"none"`
#'   (deterministic recruitment from the stock-recruitment curve).
#' * `est_sigR` (FALSE): estimate sigR (use with `rec_devs = "random"`; with penalised deviations the
#'   estimate collapses towards 0). `sigR.prior`: optional lognormal prior `c(median, log.sd)`.
#' * `rho_R` (0): lag-1 autocorrelation of the recruitment deviations (AR1 with marginal SD sigR, conditional SD
#'   sigR sqrt(1 - rho^2); Johnson et al. 2016). `est_rho` (FALSE): estimate it (atanh scale; start `rho_R`). Use it
#'   with `rec_devs = "random"`: with penalised deviations the estimate is biased towards +-1 (Johnson et al. 2016),
#'   where taking it afterwards from the estimated deviations is nearly unbiased ([flacc_rho()]). `rho.prior`: optional
#'   normal prior on atanh(rho), `c(rho, sd)`.
#' * `rec_years`: first and last year of the main deviations (default: second to last model year). A first year equal to
#'   the first model year adds a deviation to the initial age-0 numbers (as SS3 main devs from the start year).
#'   Years without information on recruitment (before the first length data of the recruited ages,
#'   or the last years) are better left out or kept short.
#' * `early_devs` (0): number of ages (1, 2, ...) in the initial numbers with deviations (SS3 early
#'   deviations), for a first year that is not in equilibrium; at most the oldest age below the plus group.
#' * `h.prior_type` (`"logitnormal"`): form of the steepness prior; `"beta"`: SS3's full beta (Pr_type 2) with
#'   `h.prior = c(mean, SD)` on `h.prior_bounds` (SS3's parameter bounds; default `h.bounds`).
#' * `dm_bounds` (NULL): bounds of ln(theta) of the Dirichlet-multinomial (default -5, 5; SS3's from the converter).
#' * `dm_share` (NULL): named by gear, the gear whose theta it uses (SS3: one theta per fleet for its retained,
#'   discard and whole-catch samples). `dm_prior` (NULL): `c(mean, sd)`, normal prior on ln(theta) of each estimated
#'   theta (SS3's DM parameter prior; both set by [ss3rep_to_flacc()]).
#' * `sex_change` (NULL): sequential hermaphroditism, `list(from = "M", rate = )` with the fraction of fish of each age
#'   (0..tmax) that change sex (protandry from males, `from = "F"` protogyny), or `a50`, `sd`, `asym` (SS3:
#'   asym x pnorm((age - a50) / sd)); `timing = "age"` (default: on ageing, once a year) or `"season"` (at the start of
#'   every season with `nseason` > 1, as SS3's hermaphroditism season -1). Fish entering age a change at the rate of
#'   age a - 1 (SS3). The equilibria (SSB0, initial state, reference points, forecasts) include it (with seasonal timing
#'   `eq = "consistent"`, as the dynamics, or `"ss3"`, SS3's equilibrium rule); spawning output is that of the females.
#' * `rec_main` (NULL): first and last year of the main recruitment deviations, the years `rec_sum0` applies to
#'   (SS3 main period; default all deviation years).
#' * `add_to_comp` (NULL): SS3 addtocomp, the constant added to observed and expected proportions of length and age
#'   compositions before the likelihood: `list(len = c(<gear> = 0.001), age = c(<gear> = 0.001))` (or one value).
#' * `bias_adj_init` (NULL): bias adjustment of the initial-age deviations by age 1, 2, ... (SS3: 0 before the first
#'   year); default that of the first year.
#' * `bias_adj`: a named vector by year (the bias adjustment of each year), or the SS3 bias-adjustment ramp `c(last_early_yr_nobias_adj, first_yr_fullbias_adj,
#'   last_yr_fullbias_adj, first_recent_yr_nobias_adj, max_bias_adj)` (Methot and Taylor 2011): the
#'   lognormal correction exp(dev - b_y sigR^2 / 2) uses b_y from the ramp; default `NULL` = full
#'   correction in all years. See [flacc_biasramp()] for a ramp suggested by a fit.
#' * `rec_first` ("R0"): recruits of the first year: R0 x deviation (the initial equilibrium), or "sr" (SS3): from the
#'   stock-recruitment curve at the initial SSB (lower than SSB0 with initial F) x deviation.
#' * `rho_R` (0): AR(1) autocorrelation of the deviations (fixed).
#' * `rec_sum0` (NULL): "exact" makes the main deviations sum to zero exactly (the last is minus the sum of the
#'   others, SS3); a number is soft sum-to-zero constraint on the main deviations, the SD of a normal
#'   penalty on their mean (e.g. 0.001, close to SS3's `do_recdev = 1`; 0.05 a looser version).
#'   NULL: only the N(0, sigR) penalty, so the mean deviation is free (as SS3 `do_recdev = 2`).
#' * `rec_regimes` (NULL): first years of recruitment regimes after the baseline, e.g.
#'   `c(1993, 2010)` for three regimes. Each later regime has an estimated multiplier on recruitment
#'   (log scale, `log_rmult`), an explicit alternative to runs of same-signed deviations. The
#'   deviations then vary around the regime's curve. `rec_regime_type`: `"R0"` (default; unfished
#'   recruitment and SSB0 scale together, steepness and the slope at the origin unchanged:
#'   R = m BH(SSB / m)) or `"alpha"` (the whole curve scales: R = m BH(SSB)).
#'   `rec_regime.sd` (NULL): optional N(0, sd) penalty on the log multipliers (shrinks towards no
#'   shift). With type "R0" this is SS3's time-varying R0 (a block on `SR_LN(R0)`): SSB0 changes with
#'   the regime (report `SSB0_y`, `R0_y`), and status and reference points refer to the regime set by
#'   `rec_regime_ref`: `"last"` (default; the regime of the last year, as SS3's benchmark years for the
#'   SR parameters), `"first"` (baseline) or a year. The reported `SSB0` and `R0` are then those of that
#'   regime (baseline values in `SSB0_base`, `R0_base`). With type "alpha" SSB0 and the reference points
#'   stay at the baseline. The report gives `rmult` and `rmult_y` (multiplier by year).
#'
#' **Variance adjustments (Stock Synthesis `var_adj`)**
#' * `var_adj`: list with named vectors `index` (added to the input SE of each log index), `lfd`
#'   (multiplier of the input sample size of each gear's lengths) and `alk` (multiplier of the
#'   age-length likelihood of each gear). [tune_flacc()] sets `lfd` by Francis (2011) weighting.
#'
#' **Indices (JABBA3)**
#' * `catch_mult` (NULL): named by fleet, catch multipliers (SS3: observed catch = multiplier x model catch), start or
#'   fixed values; `catch_mult_est`: fleets whose multiplier is estimated. Fleets with F as parameters only (hybrid fleets
#'   take their catch exactly).
#' * `q_power` (NULL): names of indices with a power relationship I = q x^(1 + c), c estimated (SS3 Q link 3);
#'   `q_est` (FALSE): estimate q also for the indices `"dep"`, `"rdev"`, `"SSBrdev"` (fixed at 1 otherwise).
#' * `index_dist` (NULL): named by index, `"lognormal"` (default), a number (Student's t on the log scale with that many
#'   degrees of freedom, SS3 error type > 0) or `"normal"` (normal in index units, the SE in index units; SS3 error
#'   type -1).
#' * `obs.error = "additive"`: total SD = sqrt(se^2 + sdi^2), se from the input (`index.var()`); `"ss3"`: SS3's
#'   extra SD (Q_extraSD), total SD = se + sdi. `sdi.start` (NULL): start values of the additional SD by variance group.
#' * `sdi.est` (TRUE): estimate the additional SD by variance group (or one logical per group);
#'   `sdi.bound` (1): soft upper bound. `sdi.prior` (`c(0.001, 0.001)`): JABBA's gamma prior on
#'   1/sdi^2, which keeps sdi from drifting to 0 (a flat direction that slows convergence) without
#'   affecting estimates otherwise; `NULL` = none.
#' * `se.min`: minimum observation SD (NULL = JABBA default: 0.1 without SEs, 0.001 with SEs);
#'   `se.na` (0.3): SE where an index has SEs but a year has none.
#' * `sets.q`, `sets.var`: catchability and variance groups, one entry per index (default one each).
#' * `q`: catchability prior, `NULL` = flat on log q; or a matrix/vector with one row
#'   `c(median, log.sd, on)` per q group.
#' * `lambda`: index likelihood weights (default 1).
#'
#' **Sexes, growth and age-length keys**
#' * `CVL_m`: CV of length at age of males (default `CVL`). `CVL` default: the life history's
#'   `cvl` if given, else 0.1.
#' * CV young / old (SS3 `CV_young`, `CV_old`): `CVL = c(young, old)` (and `CVL_m`), or `cvl` and
#'   `cvl_old` in the life history. The CV is `young` up to age `cvl_ages[1]` (SS3 A1), `old` from
#'   `cvl_ages[2]` (SS3 A2), linear in between: in mean length at age (`cvl_pattern = "length"`,
#'   SS3 CV pattern 0, default) or in age (`"age"`, pattern 1). Default `cvl_ages` = c(1, oldest age).
#'   The split between and within growth groups keeps its proportions at every age.
#' * `est_growth`: growth parameters to estimate, any of `"linf"`, `"k"`, `"t0"`, `"cvl"` (CV, or CV young),
#'   `"cvl_old"`
#'   (default none: growth fixed and length keys precomputed, which is fastest). Estimated by sex
#'   for two sexes; needs informative data (age-length keys, or sexed lengths for male Linf).
#' * `linf.sd`, `k.sd`, `cvl.sd` (log scale), `t0.sd` (years): prior SDs around the input values
#'   for estimated growth parameters (`NULL` = flat), one value or one per sex (FLicc `linf.sd`).
#' * `growth_param` ("t0"): von Bertalanffy form. `"t0"`: L(a) = Linf (1 - exp(-k (a - t0))). `"L1"`
#'   (SS3): L(a) = Linf + (L1 - Linf) exp(-k (a - A1)), with the length `L1` at age `growth_A1` (SS3
#'   `Growth_Age_for_L1`; default `cvl_ages[1]`, else 1) as parameter; t0 is then derived
#'   ([vb_L1_to_t0()]). `L1_shared` (TRUE): one L1 for both sexes (the sexes grow apart only after
#'   A1, which anchors the sex ratio of small fish at the recruits' ratio). `L1`: input value (one, or
#'   one per sex), default the females' length at A1 from their Linf, k, t0. Estimate it with
#'   `est_growth = "L1"` (prior SD `L1.sd`, log scale).
#' * `sex_offset` (FALSE): with two sexes, male Linf and k are parameterised as log offsets from the
#'   females' (male = female x exp(offset), SS3 `parameter_offset_approach` 2), so that female and
#'   male estimates move together and `linf.sd` / `k.sd` for males are priors on the offsets (around
#'   the input ratio). Estimating only the male offsets (map female `NA`) is the same model as
#'   estimating male values directly.
#' * `est_M` (FALSE): estimate natural mortality as a multiplier on the input M at all ages and sexes (SS3 NatM
#'   estimated); `M.prior` (NULL): `list(type = "lognormal", mean = , sd = )` on log M (SS3 Pr_type 3; `mean` on the log
#'   scale) or `type = "normal"` on M, at the reference M (median input M of the first sex); `M.bounds` (NULL):
#'   bounds on that M. Reported as `M_est`. [ss3rep_to_flacc()] sets them when SS3 estimates a constant M.
#' * `est_Mm` (FALSE): with two sexes, estimate male natural mortality as the females' M at age
#'   x exp(offset) (one parameter; start at the input ratio of mean M, male / female; the male M at age
#'   then has the females' shape). `Mm.sd`: prior SD of the log offset around that start (`NULL` = flat).
#' * `rp` (NULL): Richards (Schnute) growth shape by sex, L(a) = Linf (1 - exp(-k (a - t0)))^rp (1 = von Bertalanffy,
#'   > 1 sigmoid: slow early growth, fast at intermediate sizes, as SS3's Richards/Schnute growth); add `"rp"` to
#'   `est_growth` to estimate it, with an optional log-normal prior SD `rp.sd`.
#' * `k_change` (NULL): two-phase growth, as SS3's age-specific K: from age `age` on the growth rate is
#'   k x kmult, with the same Linf and continuous length, L(a) = Linf + (L(age) - Linf) exp(-k kmult (a - age)).
#'   `list(age = 2.5, sex = 2)` (sexes it applies to; default all), `kmult` (start, 1), `est` (TRUE) and an optional
#'   log-normal prior SD `kmult.sd` around `kmult`. E.g. males that grow like females to maturity, then slow down.
#'   `est_linf2 = TRUE` adds a second asymptote after that age, Linf2 = Linf x l2mult (start `l2mult`, 1):
#'   biphasic growth, L(a) = Linf2 + (L(age) - Linf2) exp(-k kmult (a - age)).
#' * `M_lorenzen` (NULL): Lorenzen-type M from the model's own growth, M(a) = Mref x (L(a) / Lref)^-c with L(a) the
#'   mid-year length at age by sex (so M follows estimated growth). A list: `age_ref` (3; several ages = their mean)
#'   and `sex_ref` (1; `"own"` = each sex anchored at its own input M and length) of the anchor, where Mref = the mean
#'   input M at those ages (or `Mref`) and Lref = the mean mid-year length at those ages; `c` (1, Lorenzen; 0 = constant); `est_c` (FALSE) to estimate c, with optional log-normal prior SD `c.sd`
#'   around `c`; `ages` (default 1 to the plus group) to which it applies, other ages keep their input M (e.g.
#'   `ages = 1:2` for young fish only). The report gives `M_v` and `cM`.
#' * `lambda.alk` (1): weight of the age-length likelihood.
#'
#' **Stock-recruitment**
#' * `sr` ("bevholt"): "bevholt" (steepness h), "survival" (SS3's survival-based curve, SRR type 7, for low-fecundity
#'   stocks such as sharks; `sr.zfrac` and `sr.beta` fixed), or "hockey", a smoothed hockey stick (Mesnil &
#'   Rochet 2010) with the breakpoint at `bp` x SSB0, scaled so that R(SSB0) = R0; `hs.gamma` (0.1)
#'   sets the smoothing as a fraction of the breakpoint. Its equivalent steepness R(0.2 SSB0)/R0
#'   = min(1, 0.2 / bp) is reported as `h_eq`.
#' * "rickerSV": Ricker with steepness h = R(0.2 SSB0)/R0, as FLSRTMB and FLCore `rickerSV()`:
#'   R = R0 x exp(log(5 h) / 0.8 (1 - x)), x = SSB/SSB0; h above 1 means overcompensation; `h.bounds` default
#'   c(0.2, 20) as FLSRTMB, with the logit-normal prior of `h.prior` / `h.logitsd`. Without `h.prior`, the prior is
#'   centred on the Ricker steepness with the same maximum lifetime reproductive rate alpha = 4 h / (1 - h) as the
#'   life-history (Beverton-Holt) steepness h of the data: 0.2 alpha^0.8, e.g. 0.7 -> 1.19, 0.647 -> 0.98
#'   (for SS3's form "ricker": log(alpha)). A fixed steepness (`est_h = FALSE`) is the data's `biol$h` as given.
#'   The FLSRTMB names "bevholtSV" and "segreg" are accepted for "bevholt" and "hockey".
#' * Further curves as in SS3 (h estimable as for "bevholt"): "ricker" (SRR 2: R0 x x exp(h (1 - x)): h is the
#'   exponent, not steepness; steepness = 0.2 exp(0.8 h), reported as `h_eq`; default `h.bounds` c(0, 5.76), i.e.
#'   steepness 0.2-20; SS3's usual upper bound of 1 allows steepness up to 0.445 only), "bh_flat" (SRR 6: Beverton-Holt, R0 beyond SSB0), "shepherd" (SRR 8, shape `sr.c`),
#'   "ricker_power" (SRR 9, power `sr.gamma`; Punt & Cope 2019) and "none" (SRR 4: mean recruitment R0, no
#'   stock-recruitment relationship).
#' * With `est_h = TRUE` the breakpoint is estimated on a bounded logit within `hs.bounds`
#'   (default c(0.01, 0.5), soft bounds as FLSRTMB's `lplim`/`uplim`; the upper bound 0.5 allows an
#'   equivalent steepness down to 0.4) with prior `hs.prior` = c(mean, CV) on the breakpoint
#'   scale. Default mean 0.2 / h, from `h.prior` or the life-history h, so one steepness prior
#'   serves both curves; without a CV the logit SD is 1.4.
#'
#' **Soft bounds and symmetric-beta priors (SS3)**
#' * `soft_bounds` (FALSE): SS3's soft bounds on the estimated selectivity parameters (and sex offsets) with two
#'   finite bounds: a symmetric beta prior with SD 0.001, a weak barrier that keeps parameters off their bounds
#'   (reported as `nll_softbounds`).
#' * `sel_symbeta` (NULL): SS3's symmetric-beta priors on selectivity parameters, by gear the Pr_SD of each parameter
#'   (NA for none), e.g. `list(Fleet = c(0.05, 0.05, NA, ...))`; sex offsets take `sel_sex[[gear]]$symbeta`
#'   (reported as `nll_selprior`). Both set by [ss3rep_to_flacc()] from the SS3 run.
#'
#' **Settlement and the initial state**
#' * `settle` (0): time of settlement as a fraction of the year (SS3 (Settle_Month - 1) / 12). Age-0 fish are in the
#'   stock after settlement only: their M and F are scaled by 1 - settle (dynamics, equilibria, reference points).
#'   Several times give settlement groups (SS3 settlement morphs): the growth groups are repeated once per settlement,
#'   with shares `settle_frac` of the recruits (default equal) and an age offset for growth `settle_dt` (real age =
#'   age + time - settle_dt; default the settlement time less the earliest one). With seasons, each time must be the
#'   start of a season. `settle_est = TRUE` estimates the shares (multinomial logit against the first settlement,
#'   started at `settle_frac`); `settle_dev = list(years, sd = 0.5, type = "rw" or "iid")` adds deviations of the
#'   shares by year with that SD (and estimates the base shares), as `areas$dev` for the recruitment split by area.
#' * `catch_wt` (`"age"`): catch weight at age. `"age"`: each row's mean weight at mid-year; `"selected"`: the mean weight
#'   of the fish each fleet selects, from selectivity at length and weight at length through the mid-year length key (as
#'   SS3); fleets with selectivity at age, empirical weight at age and explicit seasons keep the mean weight. Reference
#'   points and forecasts use the catch-weighted mean over the fleets and the benchmark years.
#' * `init_regime` (NULL): recruitment offset of the initial equilibrium (SS3 SR_regime block before the first year),
#'   `list(start = , est = TRUE, prior = 0, sd = )`: the initial numbers are multiplied by exp(offset), with a normal
#'   prior on the offset.
#'
#' **Selectivity by sex**
#' * `sel_sex` (NULL): sex offsets of the SS3 double normal (`ss3_dnormal`, `ss3_dnormal_age`) by gear, as SS3's male
#'   (or female) selectivity offsets: `list(<gear> = list(sex = "M", off = c(peak, ascend, descend, final, scale),
#'   fixed = , lo = , hi = ))`. The offset sex's curve has the gear's parameters plus the offsets on peak, ascending
#'   and descending width and final, times the apical scale; the other sex has the gear's curve. Offsets are estimated
#'   unless `fixed`. Set by [ss3rep_to_flacc()] from SS3's `SzSel_Male_*` / `SzSel_Fem_*` parameters.
#'
#' **Steepness**
#' * `est_h` (FALSE): estimate Beverton-Holt steepness. As in FLSRTMB (`srrTMB(s.est = TRUE)`), h is
#'   estimated on a bounded logit, h = lo + (hi - lo) plogis(theta), which keeps it inside
#'   `h.bounds` (default c(0.2, 1)) as soft bounds, with a normal prior on theta.
#' * `h.prior` (NULL): c(mean, CV), both on the h scale (default mean: the life-history h). The CV is
#'   converted to the SD on the bounded-logit scale that gives that CV of h (Gauss-Hermite moments),
#'   e.g. h 0.7 with CV 0.1, 0.2 or 0.3. Without a CV the logit SD is 1.4 (close to flat on h within
#'   the bounds, as FLSRTMB's flat setting). `h.logitsd` sets the logit-scale SD directly (as
#'   FLSRTMB `s.logitsd`) and overrides the CV.
#'   Reference points, `flacc2flr()` and the stock-recruit curve use the estimated h (report `h`).
#'
#' **Selectivity priors**
#' * `sel_prior`: named list by gear of priors on selectivity parameters, each `c(mean, sd)` with
#'   the mean on the length (natural) scale and the sd on the packed scale: log for lengths, widths
#'   and `CVdesc` (sd ~ CV), logit for `Smin` and `final`. E.g.
#'   `list(Trawl = list(Smin = c(0.3, 0.5), SLdesc = c(70, 0.1)))`. Not available for `SL95` of the
#'   logistic forms (packed as SL95 - SL50).
#' * `sel_bounds` (NULL): bounds of selectivity parameters by gear, `list(<gear> = list(lo = , hi = ))` on the packed
#'   scale (SS3 units for the age patterns; default for those: peak / A50 within the ages, logits -15 to 5, widths
#'   -15 to 15, as SS3's usual bounds). [ss3rep_to_flacc()] passes SS3's Min / Max.
#' * `bio.years` (NULL): with empirical weight at age ([flacc_data()] `wtatage`), the first and last year
#'   whose mean weights and spawning output define the biology of reference points and forecasts (as SS3's
#'   benchmark biology years); default the last 3 model years.
#' * `sel_tv` (NULL): time-varying selectivity, as SS3 parameter deviations. Named list by gear, each
#'   `list(par = 1, years = c(first, last), se = 1.5, link = 23)`:
#'   - `par`: selectivity parameter that varies (1 = the location: peak / mode / SL50 of every form);
#'   - `years`: first and last year with a deviation (default: all years);
#'   - `se`: SD of the deviations; on the length scale (cm) for the location (`scale = "natural"`, as
#'     SS3's peak), else on the packed scale;
#'   - `link`: SS3 dev_link. 3 = random walk, P(y) = P(y - 1) + dev(y) se from the first year;
#'     23 = the same, keeping the last value after the last year (SS3 21-25). Deviations are N(0, 1)
#'     (SS3 dev_PH > 0, dev_autocorr 0). 2 (or 22) = additive, P(y) = P + dev(y) se in the deviation years only
#'     (SS3 _DEVadd_; 1, multiplicative, is read as additive on the parameter's scale).
#'   - `at` (optional): years of the deviations, in place of the range in `years`: with link 23, a step at each
#'     year that holds to the next (time blocks; [tv_block()]).
#'   E.g. the SS3 hake OTB peak: `list(OTB = list(par = 1, years = c(2002, 2024), se = 1.5, link = 23))`.
#'   Parameters can be named (FLicc forms: `mode`, `lsd`, `rsd`, `SL50`, ...), with [tv_rw()] and [tv_block()]:
#'   `list(gillnet = list(mode = tv_block(c(2010, 2018)), rsd = tv_rw(2015:2024, se = 0.2)))`; several per gear.
#'   Several parameters of one gear: an unnamed list of specs, e.g. a block from 2013 on all three parameters of a
#'   double normal: `list(net = lapply(1:3, function(k) list(par = k, years = c(2013, 2013), se = 5, link = 23)))`.
#'   Reference points, forecasts and the SS3-style report use the end-year selectivity.
#'
#' **F reporting and reference points**
#' * `F_report` (`"fbar"`): the F that FLacc reports, with Fmsy in the same basis ([flacc_F()]), as SS3's
#'   F_report_units: `"fbar"` (5, unweighted mean F over the Fbar ages; ICES), `"fbar_num"` (4, numbers-weighted),
#'   `"apical_sum"` (3, sum of the fleets' apical F, FLacc's internal F), `"exploitation_num"` (2) and
#'   `"exploitation_bio"` (1; catch over numbers or biomass at ages >= `F_report_age`, e.g. US west coast and tuna
#'   assessments). [ss3rep_to_flacc()] takes it from the SS3 run.
#' * `F_report_age` (NULL): first age of the exploitation rates (SS3 summary age); NULL = the first model age.
#' * `fbar_range` (NULL): ages of Fbar; NULL takes the ages where the combined F at age is at least
#'   half its maximum ([flacc_fbar_ages()]).
#' * `spr_x` (20, 30, 35, 40), `sb_x` (20, 30, 40): percentages for F_SPR_x and F_SB_x.
#' * `blim` (c(SSB0 = 0.2, SSBmsy = 0.5)): Blim as fractions of SSB0 and SSBmsy (with Flim).
#'
#' **Seasons**
#' * `nseason` (1): number of seasons with explicit seasonal dynamics (F, catch and
#'   survival by season; ageing and recruitment at the start of the year), for fast-growing species
#'   and small pelagics. Length and age samples, indices and age-length samples are predicted at
#'   their within-year timing from the numbers of their season; fleet samples taken through the
#'   year are weighted by the season's F. Catch by season (an `FLQuant` with seasons) is fitted by
#'   season with F estimated by season; with annual catch, the fleets' F is split by `season_F`.
#' * `season_F`: shares of each fleet's annual F by season (matrix seasons x fleets, or a vector
#'   used for all fleets); default equal. Hybrid fleets (`F_method`) take each season's catch (the
#'   catch by season, or the annual catch x the share).
#' * `season_dur` (NULL): season durations as fractions of the year (e.g. `c(3, 3, 6) / 12`); default
#'   equal.
#'
#' **Areas**
#' * `areas` (NULL): `list(names = c("N", "S"), fleets = c(fleet = "N", ...), gears = c(survey = "S"), indices = c(index =
#'   "S"), rec_frac = c(0.6, 0.4), est = TRUE, dev = list(years = c(y1, y2), sd = 0.5, type = "rw"))`. The stock's
#'   rows are repeated by area (growth groups x areas); each area receives its share of the recruits (base shares
#'   estimated by multinomial logit, `est`; deviations by year as a random walk or iid, `dev`); fleets fish, and gears
#'   and indices sample, the rows of their area (unnamed: all areas). One spawning stock (SSB summed over areas).
#'   No movement between areas yet. Reported: `afrac`, `afrac_y`, `SSB_area`.
#'
#' **Retention and discards**
#' * `retention` (NULL): by fleet, `list(infl, width, asym = 1, dmort = 1, est = TRUE)`: retention at length
#'   asym / (1 + exp(-(L - infl) / width)) (SS3 retention pattern 1) and discard mortality. Catch data are then the
#'   retained catch (landings); Z takes the dead catch (retained + discards x dmort); `est` (one or two logicals)
#'   estimates infl and width. Discards (`data$discards`: data.frame year, fleet, obs, cv, optional season) are fitted
#'   lognormal with SD = cv (`discard_lik = "lognormal"`) or normal with SD = cv x obs (`"normal"`, SS3). Reference
#'   points and forecasts give yield as landings. Fleets with retention need selectivity at length.
#' * `comp_part` (NULL): by gear, the part of the catch its length samples measure: "retained" (default for fleets
#'   with retention), "discard" or "total".
#' * `comp_nkeep` (NULL): by gear, SS3 CompressBins: length bins from `nkeep` on pooled (observed and expected).
#' * `comp_tail` (NULL): SS3 tail compression (`mintailcomp`): by gear, a data frame `year, lo, hi` of the first and
#'   last length bin used in each sample (lower limits); the bins below `lo` are pooled into `lo` and those above `hi`
#'   into `hi`, observed and expected, before `add_to_comp`. [ss3rep_to_flacc()] sets it from SS3's `lendbase`.
#' * `comp_sex_joint` (FALSE): sexed length samples always fitted jointly over length and sex (SS3), also when one
#'   sex has no fish in the sample (default: within the measured sex).
#' * `sel_minL` (NULL): SS3's rule for population length bins below the first data bin: the selectivity of the SS3
#'   forms is that at this length (mid of the first data bin) times (L / sel_minL)^2.
#' * `comp_bins` (NULL): lower edges of data length bins wider than the length grid (all among `data$LB`): the
#'   expected length compositions are pooled into these bins (SS3 data bins over finer population bins).
#' * `sr_ss3_dev` (NULL): SS3's survival-based stock-recruitment (type 7) applies the recruitment deviation inside the
#'   expected recruitment as well: the bias correction twice in every year, and the deviation twice in the years given
#'   (SS3's late deviations). NULL: the deviation once.
#' * `alk_sex_joint` (FALSE): female and male age-at-length samples of a gear and year with the same lengths are
#'   fitted jointly (age and sex at length, SS3 Sexes 3) instead of age at length given sex.
#' * `sel_mirror` (NULL): named list, gear = source gear: the gear's selectivity is the source's (SS3 mirror); both
#'   need the same `sel_fun`, and the gear's own parameters should be fixed (`sel_fixed`).
#' * `alk_subseasons` (NULL): SS3 N_sub_seasons. Samples taken at given times (surveys, age-length keys, fishery samples
#'   without `comp_catch`) use the length key at the start of the sub-season that holds the sampling time (the season
#'   split into this many equal parts), while the numbers stay at the sampling time. NULL: the key at the sampling time.
#' * `comp_catch` (FALSE): fishery length samples predicted from the catch of their season (Baranov N (1 - e^-Zd) / Z
#'   at the season's mid key, per unit F, as SS3) instead of the numbers at their sampling times.
#' * `catch_lik` ("lognormal"): or "ss3", SS3's robust lognormal for fleets with F as parameters (hybrid fleets take
#'   their catch exactly). `catch_eq_sd`: SD of the equilibrium catch (`data$C_eq`, seasons x fleets) fitted with
#'   initial F by season and fleet (`Finit` a seasons x fleets matrix).
#' * `comp_fleet` (NULL): gear = fleet for samples predicted through a fleet's selectivity, F and retention (e.g. a
#'   gear holding the fleet's discard length samples, with `comp_part = "discard"`); its own selectivity is not used.
#'
#' * `M_season` (NULL): relative M rate by season (e.g. `c(1, 1.5, 1)`), scaled so that the year's M is
#'   unchanged; default the same rate all year.
#'
#' **Other**
#' * `spr_ref` (40): SPR reference (%), as FLicc.
#' * `znodes` (12): within-year nodes for the annual selectivity at age (as FLOSS `nsub`); or list(tau, w) of node times
#'   and weights; or "ss3": one node at the middle of each season (SS3: selectivity at age from the mid-season length key).
#'
#' * `freeze_growth` (TRUE): when no growth parameter is estimated (including a fixed Richards/Schnute shape or
#'   two-phase growth), the length keys and biology at length are computed once before fitting instead of inside
#'   the likelihood at every evaluation (same results). FALSE keeps them in the tape.
#' * `F_method` ("auto"): how fishing mortality is found, as SS3's F_Method. "parameter": a log F by fleet and year,
#'   fitted to the catch (likelihood with `catch.sd`). "hybrid": F of each fleet and year solved from its catch inside
#'   the model (Pope start, then `hybrid_iter` steps on the Baranov equation), no F parameters; much faster when catches
#'   are taken as exact. "auto": the fleets in `F_param_fleets` (set from SS3 F_Method 4 by the converters) as
#'   parameters, the others hybrid; without that list, the fleet with the largest catch as parameters and the others
#'   hybrid when `catch.sd` <= 0.1 (with every fleet hybrid, the hake base did not converge). Fits made before this
#'   setting existed used "parameter" throughout. Or a named vector by fleet
#'   (`c(OTB = "parameter", LLS = "hybrid")`, unnamed fleets as parameters). Hybrid needs annual dynamics.
#' * `comp_nodes` (NULL): within-year nodes of compositions sampled through the year (timing "continuous"); NULL keeps
#'   the data's (12). With `znodes` set to the same number (e.g. 4, quarterly), each evaluation is cheaper.
#' * `precondition` (TRUE): scale the parameters for the optimiser by the square root of the diagonal of the Hessian
#'   at the start values (one Hessian before the search); fewer quasi-Newton iterations when parameters differ much
#'   in curvature (hake base: 295 instead of over 20,000 iterations, same optimum).
#' @param ... settings to change.
#' @return a list.
#' @export
flacc_settings <- function(...) {
  d <- list(ngtg = 5, gtg_grid = "gh", gtg_warm = TRUE, runaway_retry = TRUE, restarts = 2, maxsd = 3, CVL = NULL, CVL_m = NULL, cv_res = NULL,
            est_growth = character(0), cvl_ages = NULL, cvl_pattern = "length", linf.sd = NULL, k.sd = NULL, t0.sd = NULL, cvl.sd = NULL,
            growth_param = "t0", growth_A1 = NULL, L1 = NULL, L1_shared = TRUE, L1.sd = NULL, sex_offset = FALSE,
            est_Mm = FALSE, Mm.sd = NULL, est_M = FALSE, M.prior = NULL, M.bounds = NULL, M_lorenzen = NULL, k_change = NULL, rp = NULL, rp.sd = NULL,
            lambda.alk = 1,
            obs_model = "mn", dm_theta = "saturating", dm_lntheta = NULL, dm_fixed = NULL, lambda.lfd = NULL,
            catch.sd = 0.05, sigmaF = NULL, init = "unfished", Finit = NULL, Finit_est = TRUE, Finit_bounds = NULL, Finit_phase = TRUE, q_group = NULL, var_group = NULL, par_bounds = NULL, spinup = NULL, dep_prior = NULL, catch_free = FALSE, preset = NULL, sigR = NULL,
            rec_devs = "penalised", est_sigR = FALSE, sigR.prior = NULL, est_rho = FALSE, rho.prior = NULL, rec_years = NULL, early_devs = 0,
            bias_adj = NULL, rho_R = 0, rec_sum0 = NULL, rec_regimes = NULL, rec_regime_type = "R0", rec_regime.sd = NULL, rec_regime_ref = "last", var_adj = NULL,
            obs.error = "additive", catch_mult = NULL, catch_mult_est = NULL, q_power = NULL, q_est = FALSE, index_dist = NULL, sdi.start = NULL, sdi.est = TRUE, sdi.bound = 1, sdi.prior = c(0.001, 0.001), se.min = NULL, se.na = 0.3,
            sets.q = NULL, sets.var = NULL, q = NULL, lambda = NULL,
            nseason = 1, season_F = NULL, season_dur = NULL, M_season = NULL, areas = NULL, retention = NULL, comp_part = NULL, comp_fleet = NULL, discard_lik = "lognormal", comp_nkeep = NULL, comp_tail = NULL, comp_catch = FALSE, alk_subseasons = NULL, sel_mirror = NULL, alk_sex_joint = FALSE, sr_ss3_dev = NULL, comp_bins = NULL, sel_minL = NULL, rec_first = "R0", comp_sex_joint = FALSE, catch_lik = "lognormal", catch_eq_sd = NULL, bio.years = NULL, sel_bounds = NULL, sel_prior = NULL, sel_tv = NULL, sel_sex = NULL, soft_bounds = FALSE, sel_symbeta = NULL, settle = NULL, settle_frac = NULL, settle_dt = NULL, settle_est = FALSE, settle_dev = NULL, init_regime = NULL, catch_wt = "age", bias_adj_init = NULL, add_to_comp = NULL, rec_main = NULL, sex_change = NULL, h.prior_type = "logitnormal", h.prior_bounds = NULL, dm_bounds = NULL, dm_share = NULL, dm_prior = NULL, est_h = FALSE, sr.c = NULL, sr.gamma = NULL, h.prior = NULL, h.logitsd = NULL, h.bounds = c(0.2, 1),
            sr = "bevholt", sr.zfrac = NULL, sr.beta = NULL, hs.gamma = 0.1, hs.prior = NULL, hs.bounds = c(0.01, 0.5),
            F_report = "fbar", F_report_age = NULL, fbar_range = NULL, spr_x = c(20, 30, 35, 40), sb_x = c(20, 30, 40), blim = c(SSB0 = 0.2, SSBmsy = 0.5),
            spr_ref = 40, znodes = 12, freeze_growth = TRUE, precondition = TRUE,
            F_method = "auto", F_param_fleets = NULL, hybrid_iter = 6, comp_nodes = NULL)
  u <- list(...)
  if (length(u) == 1 && is.list(u[[1]]) && is.null(names(u))) u <- u[[1]]
  bad <- setdiff(names(u), c(names(d), "given"))
  if (length(bad)) stop("unknown setting(s): ", paste(bad, collapse = ", "))
  s <- d
  for (n in names(u)) s[n] <- list(u[[n]])     # keeps NULL settings (modifyList would drop them)
  s$obs_model <- match.arg(s$obs_model, c("mn", "dm"))
  s$dm_theta <- match.arg(s$dm_theta, c("saturating", "linear"))
  s$init <- match.arg(s$init, c("unfished", "F", "eqcatch"))
  s$given <- u$given %||% names(u)    # the settings the user gave (presets fill in the rest)
  s$rec_devs <- match.arg(s$rec_devs, c("penalised", "random", "none"))
  s$rec_regime_type <- match.arg(s$rec_regime_type, c("R0", "alpha"))
  if (s$sr %in% c("bevholtSV", "segreg")) s$sr <- c(bevholtSV = "bevholt", segreg = "hockey")[[s$sr]]   # FLSRTMB / FLCore names
  s$sr <- match.arg(s$sr, c("bevholt", "hockey", "rickerSV", "survival", "ricker", "bh_flat", "shepherd", "ricker_power", "none"))
  # steepness bounds by curve unless given (FLSRTMB): Beverton-Holt 0.2-1; rickerSV 0.2-20; SS3's Ricker parameter
  # 0-5.76 (the same steepness 0.2-20; SS3's usual upper bound 1 limits the steepness to 0.445)
  if (!"h.bounds" %in% s$given) s$h.bounds <- switch(s$sr, rickerSV = c(0.2, 20), ricker = c(0, log(100) / 0.8), c(0.2, 1))
  if (s$sr == "shepherd" && is.null(s$sr.c)) stop("sr = 'shepherd' needs sr.c (shape)")
  if (s$sr == "ricker_power" && is.null(s$sr.gamma)) stop("sr = 'ricker_power' needs sr.gamma (power)")
  if (s$sr == "survival" && (is.null(s$sr.zfrac) || is.null(s$sr.beta))) stop("sr = 'survival' needs sr.zfrac and sr.beta")
  s$cvl_pattern <- match.arg(s$cvl_pattern, c("length", "age"))
  if (isTRUE(s$est_sigR) && s$rec_devs == "penalised")
    warning("est_sigR with penalised deviations: sigR tends to collapse; use rec_devs = 'random'", call. = FALSE)
  if (isTRUE(s$est_rho) && s$rec_devs != "random")
    warning("est_rho with ", s$rec_devs, " deviations: the estimate is biased towards +-1 (Johnson et al. 2016); ",
            "use rec_devs = 'random', or flacc_rho() on a fit with rho_R = 0", call. = FALSE)
  if (abs(s$rho_R %||% 0) >= 1) stop("rho_R must be between -1 and 1")
  if (!s$obs.error %in% c("additive", "ss3")) stop("obs.error: 'additive' or 'ss3'")
  for (g in names(s$sel_tv)) {
    xs <- s$sel_tv[[g]]; if (!is.null(names(xs))) xs <- list(xs)
    for (x in xs) if (is.list(x) && !inherits(x, "flacc_tv") && !(x$link %||% 23) %in% c(2, 3, 22, 23))
      stop("sel_tv (", g, "): link 2 / 22 (additive) or 3 / 23 (random walk)")
  }
  s$growth_param <- match.arg(s$growth_param, c("t0", "L1"))
  bad <- setdiff(s$est_growth, c("linf", "k", "t0", "L1", "cvl", "cvl_old", "rp"))
  if (length(bad)) stop("est_growth: unknown parameter(s) ", paste(bad, collapse = ", "))
  if (s$growth_param == "L1" && "t0" %in% s$est_growth) stop("growth_param = 'L1': estimate 'L1', not 't0' (t0 is derived)")
  if (s$growth_param == "t0" && "L1" %in% s$est_growth) stop("est_growth 'L1' needs growth_param = 'L1'")
  s
}
