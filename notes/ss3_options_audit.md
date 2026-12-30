# Stock Synthesis 3.30 options in FLacc: audit against the SS3 user manual

Source: SS3 v3.30 user manual (266 pages), read section by section (starter, forecast, data and control files).
State: FLacc branch `ss3-options` (30 Dec 2026).

Legend:
- **✓** in FLacc (and set by `ss3rep_to_flacc()` where SS3 uses it)
- **✚** added on this branch
- **◐** partly covered, or covered in a simpler form
- **○** not yet, but straightforward within the current design
- **✗** needs a major design change, or deliberately left out

All SS3 options in FLacc are ordinary FLacc settings: the converter sets them from an SS3 report, and any model can
use them.

## Starter file

| SS3 option | FLacc | Notes |
|---|---|---|
| Jitter | ✓ | `flacc_jitter()` |
| Retrospective year | ✓ | `flacc_retro()` (hindcasts, Mohn's rho) |
| Prior likelihood, soft bounds | ✓ | priors on all estimated quantities; `soft_bounds` (SS3's symmetric beta, SD 0.001) |
| MCMC | ✓ | `flacc_nuts()` (tmbstan / adnuts) |
| Turn off estimation, phases | ◐ | no phases; staged fits where needed (initial F), restarts and Newton steps |
| Depletion basis, fraction X | ◐ | SSB/SSB0 and SSB/SSBmsy reported; other denominators by hand |
| F_std reporting units (1-5) | ✓ | `flacc_fbar()`: apical sum (SS3 3), Fbar over ages with partial Fbar by fleet (SS3 5), harvest rates (SS3 1, 2) |
| SPR report basis | ✓ | SPR and F_SPRx in `flacc_refpts()` |
| Extra SD report years | ✓ | the sdreport covers every year |
| Summary biomass minimum age | ○ | report option |

## Forecast file

| SS3 option | FLacc | Notes |
|---|---|---|
| Benchmarks: MSY, SPR target, relative biomass target | ✓ | `flacc_refpts()`: Fmsy, F_SPRx, F_SBx, F0.1, Fmax, Blim/Flim, Fcrash |
| MEY (prices and costs) | ○ | needs fleet prices and costs; a yield-to-profit step in the reference points |
| Benchmark years, relative F basis | ◐ | the last `nyears` (fleet mix, selectivity) and `bio.years` (biology); not five separate ranges |
| Forecast F options (F scalar, F at SPR or Btgt, Fmsy, catch) | ✓ | `flacc_fwd()`: F, catch, fractions of Fmsy or any reference F |
| Control rule (40-10, buffer) | ◐ | hockey-stick rule with Btrigger (`"HCR"`, `"Fadv"`); SS3's cut-off and buffer forms ○ |
| Forecast recruitment (SR, geometric mean, scalar) | ✓ | `rec = "sr"` or `"geomean"`, autocorrelated deviations |
| Implementation error | ✓ | `impl.cv` |
| Fleet allocation, caps, allocation groups | ○ | catch splits by fleet are possible; caps and allocation groups not yet |
| Stochastic forecast loops, OFL/ABC | ◐ | joint parameter draws carry the uncertainty; OFL/ABC buffers by hand |
| West Coast rebuilder | ✗ | US-specific output |

## Data file

| SS3 option | FLacc | Notes |
|---|---|---|
| Seasons, months per season, sub-seasons | ✓ | `nseason`, `season_dur`; `alk_subseasons` (length keys by sub-season) |
| Spawning month | ◐ | SSB at the start of the year or of the spawning season; a spawning time within a season ○ |
| Fleet types: fishery, bycatch, survey | ✓ | bycatch fleets fitted to their discards |
| Predator fleets (M2) | ✗ | predation mortality as a fleet: a separate mortality source by age |
| Catch units (biomass, numbers) | ✓ | |
| Catch SE by year | ✓ | `catch.sd` matrix |
| Index units: numbers (0), biomass (1) | ✓ | |
| Index units: effort / F (2) | ○ | expected value proportional to the fleet's F |
| Special surveys 30 (SSB), 33 (recruitment) | ✓ | `index.sel = "SSB"`, `"R"` |
| Special surveys 31 (exp rec dev), 32 (SSB x exp rec dev), 34 (depletion) | ✚ | `index.sel = "rdev"`, `"SSBrdev"`, `"dep"`; q fixed at 1 (`q_est`) |
| Special surveys 35, 36 (parameter deviation vectors) | ✗ | needs SS3's environmental / deviation-vector links |
| Index error: lognormal (0) | ✓ | |
| Index error: Student's t (> 0), normal (-1) | ✚ | `index_dist` (SS3's t on the log scale) |
| Discards: biomass, error normal or lognormal | ✓ | `discard_lik` |
| Discard units: fraction (2), numbers (3); t error | ○ | the discard likelihood on a ratio or in numbers |
| Mean body weight data | ○ | a new likelihood component (Student's t on mean weight by fleet) |
| Population length bins; data bins | ✓ | wider data bins pooled (`comp_bins`) |
| Length compositions: tail compression, added constant, CompressBins | ✓ | `comp_tail`, `add_to_comp`, `comp_nkeep` |
| Composition error: multinomial, Dirichlet-multinomial (linear, saturating) | ✓ | `obs_model`, `dm_theta`, shared weights `dm_share`, prior `dm_prior` |
| Composition error: multivariate Tweedie | ○ | another composition likelihood |
| Age compositions with ageing-error matrices | ✓ | by observation |
| Ageing error estimated (parameters) | ✗ | ageing-error parameters inside the model |
| Conditional age-at-length | ✓ | `alks`, joint sexes (`alk_sex_joint`) |
| Mean size (or weight) at age | ○ | a new likelihood component; informative on growth |
| Environmental data and links | ✗ | the general time-varying parameter design (below) |
| Generalised size compositions (weight bins) | ○ | a composition on weight bins |
| Tag-recapture | ✗ | not planned (HW) |
| Morph composition | ✗ | needs growth patterns |

## Control file: structure and time variation

| SS3 option | FLacc | Notes |
|---|---|---|
| Platoons (within growth pattern) | ✓ | growth-type groups, equal or Gauss-Hermite grid |
| Several growth patterns (morphs) | ✗ | biology by growth pattern: a model dimension |
| Settlement events and timing | ✓ | `settle` (several events as settlement groups) |
| Settlement shares estimated, varying by year | ✓ | `settle_est`, `settle_dev` |
| Recruitment distribution by area (with deviations) | ✓ | `areas$rec_frac`, `areas$dev` |
| Movement between areas | ✗ | the next spatial extension, with local density dependence |
| Time blocks on selectivity, retention, catchability | ○ | block replacement / offset of parameters by year, as the existing parameter deviations |
| Time blocks and trends on biology (growth, M, maturity) | ✗ | time-varying biology parameters: the length keys by year |
| Environmental links on parameters | ✗ | as above |
| Parameter deviations: selectivity, retention | ✓ | random walk or additive (`sel_tv`, retention deviations) |
| Parameter deviations: biology, catchability | ✗ / ○ | biology ✗ (as blocks); catchability deviations ○ |
| Auto-generation of time-varying lines | n/a | |

## Control file: biology

| SS3 option | FLacc | Notes |
|---|---|---|
| M: single parameter (0) | ✓ | estimated with SS3's prior (`est_M`) |
| M: breakpoints (1), age-specific input (3, 4) | ✓ | M at age (and by year) from SS3; only a common multiplier estimable |
| M: Lorenzen (2) | ✓ | `M_lorenzen` |
| M: Maunder age-specific linked to length and maturity (5) | ○ | a further M-at-age form |
| M: age-range Lorenzen (6) | ○ | the Lorenzen form with a reference age range |
| M by year (blocks, devs) | ◐ | M by year read from SS3 (Z − F at age), not estimated |
| Growth: von Bertalanffy (L1 at A1, L2 at A2) | ✓ | `growth_param = "L1"`, SS3's exact length at age |
| Growth: Richards (2) | ○ | one more growth form |
| Growth: age-specific K (3-5) | ◐ | `k_change` (a K multiplier from an age); SS3's per-age K ○ |
| Growth: cessation (8) | ○ | one more growth form |
| CV of length at age by length or age | ✓ | `cvl_pattern`; SD forms (CV patterns 2, 4) ○ |
| Growth in the plus group | ✓ | SS3's length at age used |
| Maturity: length logistic (1), age logistic (2), age vector (3), fecundity x maturity vector (4) | ✓ | |
| Maturity: length vector (6); first mature age | ○ | |
| Fecundity options (1-5) | ◐ | spawning output = weight x maturity; from SS3 reports the converter solves maturity from SS3's SSB, which covers every option |
| Hermaphroditism (both directions, by season) | ✓ | `sex_change` |
| Fraction of males in spawning biomass | ○ | |
| Sex offsets (male parameters as offsets) | ◐ | growth and M offsets for males |
| Cohort growth deviation | ✗ | growth by cohort |
| Catch multiplier | ✚ | `catch_mult`, `catch_mult_est` (fleets with F as parameters) |
| Fraction female | ✓ | `sex_ratio` |
| Seasonal biology parameters | ○ | weight-length and maturity by season |

## Control file: stock and recruitment

| SS3 option | FLacc | Notes |
|---|---|---|
| Beverton-Holt (3) | ✓ | |
| Survival-based (7) | ✓ | with SS3's double bias correction (`sr_ss3_dev`) |
| Ricker (2), no relationship (4), flat-top Beverton-Holt (6), Shepherd (8), Ricker with power (9) | ✚ | `sr = "ricker"`, `"none"`, `"bh_flat"`, `"shepherd"` (`sr.c`), `"ricker_power"` (`sr.gamma`); in the fit, equilibria, reference points and forecasts |
| Hockey stick (5) | ◐ | FLacc's smoothed hockey stick; SS3's Rmin (recruitment at SSB = 0) not reproduced |
| Alpha-beta Beverton-Holt (10) | ◐ | fitted as Beverton-Holt in R0 and h |
| Steepness priors (full beta, symmetric beta, lognormal) | ✓ | `h.prior_type`, `h.prior_bounds` |
| Regimes in R0; initial regime offset | ✓ | `rec_regimes`, `init_regime` |
| Recruitment autocorrelation | ✓ | `rho_R`, `est_rho` |
| Recruitment deviations: none (0), sum to zero (1), simple (2) | ✓ | `rec_devs`, `rec_sum0` |
| Recruitment deviations 3, 4 | ◐ | equivalent to 2 in practice (SS3 manual) |
| Eras: early, main, late, forecast; initial age deviations | ✓ | `rec_years`, `early_devs`, `rec_main` |
| Bias adjustment ramp | ✓ | `bias_adj`, fitted as `r4ss::SS_fitbiasramp()` (`flacc_biasramp()`) |
| Random-effect deviations (sigma R estimated) | ✓ | `rec_devs = "random"` (Laplace) |
| Recruitment cycle (seasonal cycle parameters) | ○ | |

## Control file: fishing mortality and catchability

| SS3 option | FLacc | Notes |
|---|---|---|
| F as parameters (2), hybrid (3), mixed by fleet (4) | ✓ | `F_method`, `F_param_fleets`; SS3's robust catch likelihood |
| Pope's approximation (1) | ✗ | not needed (continuous F) |
| Maximum F | ✓ | bounds on F |
| Initial F by fleet and season | ✓ | estimated with the equilibrium catch |
| Q link 1 (proportional), 2 (mirror) | ✓ | catchability groups (`sets.q`) |
| Q link 3 (power) | ✚ | `q_power` |
| Q link 4 (mirror with scale) | ○ | a fixed or estimated offset to a mirrored log q |
| Q links 5, 6 (offset; for deviation surveys) | ✗ | with surveys 35 and 36 |
| Extra SD of indices | ✓ | `obs.error = "ss3"` |
| Q priors | ✓ | `settings$q` |
| Float (analytical) Q | ◐ | analytical start; q then estimated (same estimate at the optimum) |
| Q time-varying (blocks, devs) | ○ | as time blocks on selectivity |

## Control file: selectivity, retention, discards

| SS3 pattern | FLacc | Notes |
|---|---|---|
| Size 1 (logistic), 24 (double normal), age 12, 20 | ✓ | `ss3_logistic(_age)`, `ss3_dnormal(_age)` |
| Size 5, 15 (mirror) | ✓ | `sel_mirror`, catch fleets merged into their mirror |
| Age 17 (random walk over ages) | ✓ | `ss3_rw_age` |
| Size 25, age 26 (exponential logistic) | ✚ | `ss3_explogistic(_age)` |
| Size 9, age 19 (simple double logistic) | ✚ | `ss3_dlogistic(_age)`; `first` and `offset` fixed (specification) |
| Size 22 (double normal with plateau, CASAL) | ✚ | `ss3_dnormal_plateau` |
| Size or age 11 (selectivity 1 in a range) | ✚ | `ss3_range(_age)`; the converter maps age 11 when it is a fleet's only selectivity |
| Age 14 (revise age) | ✚ | `ss3_revise_age` |
| Age 0, 10 (all ages) | ◐ | `ss3_range_age` over all ages |
| Size 2 (old double normal) | ◐ | as 24 |
| Size 23 (24 with absolute final) | ○ | a variant of `ss3_dnormal` |
| Size or age 27 (cubic spline), 42 | ○ | a natural cubic spline on fixed nodes (AD-safe) |
| Size 6, 21, 43 (non-parametric, linear segments) | ○ | piecewise linear on fixed breaks |
| Size 8, age 13, 18 (double logistic with joiners) | ○ | |
| Age 16 (Coleraine Gaussian) | ○ | |
| Age 41, 44, 45 (random walk / revise age with scaling or by sex) | ○ | variants of 17 and 14 |
| Start / end codes (-999, -1000, < -1000) | ◐ | -999 / -1000 ✓; < -1000 (nil selectivity for the first bins) ○ |
| Small fish below the first data bin | ✓ | `sel_minL` |
| Sex-specific selectivity (male offsets) | ✓ | `sel_sex` for the double normal; logistic ○ |
| Retention: logistic with deviations, discard mortality | ✓ | `retention` |
| Retention: dome, male offset, time blocks | ○ | blocks as for selectivity |
| Two-dimensional autoregressive selectivity | ✗ | random effects over age and year (RTMB could) |
| Semi-parametric selectivity deviations | ✗ | |

## Variance adjustments and lambdas

| SS3 option | FLacc | Notes |
|---|---|---|
| Added index SE (1), multiplier on length and age sample sizes (4, 5) | ✓ | `var_adj`; Francis weighting `tune_flacc()` |
| Added discard SE (2), mean body weight (3), size at age (6), generalised sizes (7) | ○ | with the matching data types |
| Lambdas by component and fleet | ◐ | lengths, age-length, indices; others ○ |
| Lambdas by phase | ✗ | no phases |

## Summary

Added on this branch: SRR types 2, 4, 6, 8, 9; special surveys 31, 32, 34; Student's t and normal index errors;
Q power (link 3); catch multipliers; selectivity patterns 9/19, 11, 14, 22, 25/26; the converter maps each of these
from SS3 reports.

Straightforward next steps (○), in order of how often SS3 assessments use them: time blocks on selectivity,
retention and catchability; cubic-spline selectivity (27); mean size-at-age and mean body weight data; discard units
2 and 3; Q mirror with scale (4); Richards growth and growth cessation; M options 5 and 6; effort indices; the
remaining selectivity variants.

Major design changes (✗): several growth patterns (morphs) and cohort growth deviations; time-varying biology (blocks,
environmental links, biology deviations); movement between areas (with local density dependence); deviation-vector
surveys (35, 36); ageing-error parameters; predator fleets; two-dimensional AR selectivity; tagging (not planned).
