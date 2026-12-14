# FLacc diagnostics consistent with ss3diags2 (13 Dec 2026)

Branch `sex-alk` (FLacc). ss3diags2 at fc23aed. Plan agreed with HW ("Ok go"): core outputs →
ss3diags2 adapter → residual diagnostics → refit engine → MVLN / forecasts → scorecard → check on
SS3-converted stocks.

## 1. Adapter: `flacc2ss3rep(fit)`

Builds a pseudo `r4ss::SS_output()` list, so every ss3diags2 function runs on a FLacc fit without
FLacc-specific code in ss3diags2. Fields filled:

- set-up: FleetNames, fleet_type, nsexes, nseasons, startyr, endyr, Retro_year, lbins, agebins;
- data and fits: `cpue` (Obs, Exp, SE incl. added SD, Dev, Use ±1), `lendbase` (sex codes 0/3,
  Pearson, Nsamp), `ghostlendbase`, `condbase` (ALK, from `Ealk`), `agedbase` (caa, from `Ecaa`),
  `catch`, `catage`, `M_at_age`;
- states: `timeseries` (VIRG/INIT/TIME, SpawnBio, Bio_all, Bio_smry, Recruit_0, dead(B), obs_cat,
  F by fleet), `recruit`, `exploitation` (annual_F = Fbar, apical F by fleet);
- `derived_quants` with SDs (delta method from the sdreport of log SSB, R, depletion, F) and
  reference labels (SSB_Virgin, SSB_MSY, annF_MSY, SPR_MSY, SSB_Btgt = 0.4 SSB0, annF_Btgt = F_SB40,
  SSB_SPR, annF_SPR); `CoVar` (SSB, F, Bratio; zero-variance entries give NA);
- `parameters` (SR_LN(R0), SR_BH_steep or SR_hockey_bp, SR_sigmaR, Main_RecrDev_y),
  `recruitpars`, `equil_yield`, `Growth_Parameters`, `sizeselex`, `endgrowth`;
- labels: btarg 0.4, sprtarg, F_std_basis "_abs_F", F_report_basis "_abs_F;_with_F=Fbar".

F is reported as Fbar (ages where combined F-at-age ≥ 0.5 × max, mean of the last 3 years). Peeled
observations are SS3 ghost data (cpue `Use = -1`, `ghostlendbase` with negative Fleet).

## 2. Refit engine (`R/flacc_retro.R`)

- `flacc_retro(fit, peels = 0:5)`: removes indices, lengths, ALK and caa of the last p years
  (catch kept), ends the recruitment deviations at the peel's last data year, starts each peel from
  the full fit. The peeled length years are still *predicted* (`comps$ghost`), so length hindcasts
  work. `lapply(retro, flacc2ss3rep)` → `ss3_retro()`, `ss3_mohn()`, `ss3_hindcast()`,
  `ss3_scorecard()`.
- `flacc_jitter(fit, n, sd)`: perturbs the estimated parameters only (a first version also jittered
  mapped parameters, which changed the model and gave spurious "better" minima).
- `flacc_profile(fit, "R0" | "h" | "bp" | "sigR", values)`: objective and its components relative
  to their minima.
- `fit_flacc()` now stores `fit$args` (sel_fixed, sel_init, map, control, newton) and `fit$par`
  (estimates as a parameter list, usable as `start` after a saved fit is reloaded, since the RTMB
  tape does not survive `saveRDS`).

## 3. Battery results

Snapper (FLOSS reef OM, one iteration; objective 14194.614193, unchanged by all of this):
all 31 tests run (residuals, runs, OSA, Francis, indices and comps plots, selectivity, ss3stk,
trajectories, Kobe, MVLN, production, process deviations and process diagnostics, SR, catch, data,
Nsamp, partial F, equilibrium curve, growth, retro, hindcast, scorecard).

| Snapper | Value |
|---|---|
| Runs test p (Survey, CPUE) | 0.29, 0.40 |
| Mohn's rho SSB / F (5 peels) | 0.016 / −0.017 |
| MASE index (Survey, CPUE, joint) | 0.62, 0.53, 0.58 |
| MASE mean length (Linefish, Survey, joint) | 0.47, 0.38, 0.42 |
| Jitter (10 starts, SD 0.1) | all at the same minimum (|ΔNLL| < 1e-11) |
| R0 profile (±25%) | minimum at the MLE; lengths and recruitment drive the curvature |
| OSA length residuals | fail (SD ≈ 0.8; to check: multinomial ESS vs the sampler) |

Sexed FLOSS hake OM with ALK (two sexes): sexed lendbase, condbase (ALK), Francis for lengths and
ALK, OSA, ss3stk, MVLN, selectivity, growth, SR and partial F all run; 3 peels: rho SSB 0.035,
length MASE trawl 0.51, survey 2.21.

## 4. Convergence finding (ICES SS3-converted stocks)

The bss and southern hake FLacc fits used for the 11–12 Dec SS3 comparisons stopped at the nlminb
iteration limit (3000; convergence code 1). Continuing bss to convergence (16,564 iterations)
lowered the objective by 263 and moved SSB/SSB0 in the last year from 0.22 to 0.475 (SS3: 0.45).
The bss numbers in the 11–12 Dec comparison and the recdev Word doc are therefore not final.

Southern hake: the survey dome curves (SpSurv, PtSurv, CdSurv, dsnormal) run their mode to log 0
(the surveys see only a descending limb), leaving a flat direction (mode and left SD) that nlminb
crawls along; the Hessian is singular (one zero eigenvalue, Sm 13/16).

Changes:
- default `control = list(iter.max = 20000, eval.max = 40000)`;
- dome modes bounded at [1e-4 Linf, 1.5 max(L)], selectivity SDs at least half a bin (a bound at
  the first bin, tried first, cost the hake fit 1,900 likelihood units: these surveys want a
  curve that only descends from near zero);
- `fit_flacc()` reports parameters held at a bound (`fit$at_bound`), and warns when not converged
  or when the max gradient of the free parameters (`fit$maxgrad_free`) exceeds 0.1.

Refits from scratch with the new defaults (bss 93 s, hke 156 s):

| Stock | Iterations | Objective | SSB/SSB0 last year | SS3 |
|---|---|---|---|---|
| bss | 19,788 (converged, max gradient 0.006) | 22310.08 (−263 vs the 3000-iteration fit) | 0.475 | 0.45 |
| hke | 12,490 (relative convergence; max gradient 2.25, survey modes at the floor) | 88279.1 | 0.067 | 0.38 |

Same ss3diags2 functions on SS3's report and on FLacc's (`flacc_vs_ss3_diags.csv`):

| Stock | Model | Runs tests passed | Mohn's rho SSB / F | MASE index / mean length |
|---|---|---|---|---|
| bss | SS3 | 3/4 | (no retro runs) | |
| bss | FLacc | 2/3 (the REC_BSS8AB index is not converted) | 0.19 / −0.19 | 0.79 / 0.85 |
| hke | SS3 | 2/5 | | |
| hke | FLacc | 3/5 | 0.16 / −0.18 | 1.21 / 1.35 |

So bss now agrees with SS3 on status; southern hake still differs by a factor of six (the
recruitment-forcing question of 12 Dec). The hake surveys need a selectivity form that only
descends (or a mode fixed from SS3) before the hake comparison means much.

Open:
- OSA length residuals fail on the snapper simulation (SD ≈ 0.8): check the multinomial ESS against
  the FLOSS sampler before reading OSA on real stocks.
- REC_BSS8AB index dropped by `ss3rep_to_flacc()`.
- MVLN: reference points enter without SD (treated as fixed); planned option: parameter draws.
- ALK/caa hindcasts: peeled ALK and caa years are dropped, not predicted as ghost data yet.
