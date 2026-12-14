# FLacc input front end (13 Dec 2026)

Branch `sex-alk`. Request (HW): read SS3 files with r4ss, FLR as in FLicc and JABBA3, csv (format
from HW, 14 Dec); harmonise with FLicc's FLStockLen input and lhpar.

## One entry point: `flacc_input(x, type = "auto", settings, ...)`

Returns a `flacc_input` (data, settings, sel_fixed, sel_init, notes, source); fit with
`fit_flacc_input(inp)`. `type = "auto"` picks the reader from `x`:

| Source | `x` | Reader |
|---|---|---|
| SS3 input files | folder with `starter.ss` (or an `r4ss::SS_read()` list) | `ss3_to_flacc()` via `r4ss::SS_read()` |
| SS3 report | `r4ss::SS_output()` list or `.rds` path | `ss3rep_to_flacc()` (keeps SS3 estimates) |
| FLR (FLicc / JABBA3) | `NULL` or a list; objects in `...` | `flacc_data()` |
| csv | folder of csv files | placeholder until the format is agreed |

## FLicc harmonisation

- `fitacc(lfd, stklen, sel_fun, catch, indices, settings, ...)`: same names and order as
  `FLicc::fiticc()`. A FLicc set-up runs in FLacc by changing the function name and adding the catch
  (and indices). FLicc settings with the same meaning pass through (ngtg, maxsd, CVL, obs_model,
  dm_theta, catch.sd, linf.sd); FLicc-only ones (GL, pop_model, Mpow, Mk.sd, CVL.sd, t0/linf priors)
  are dropped with a message.
- `stklen` / `lhpar` accept the FLicc `FLStockLen` from `stocklen()` (life history in attribute
  `lhpar`), or the `list(F, M)` from `stocklen_sex()`. A length-dependent M (`m_model` Lorenzen,
  inverse, Gislason) becomes M at age through each sex's mean length at age.
- FLicc `stocklen()` keeps only linf, k, M, Mk, L50, L95, a, b and always sets s = 0.7 (it drops t0,
  sigR, CVL and the input s). In FLacc, `lhpar` given alongside `stklen` adds or replaces
  parameters, e.g. `fitacc(lfd, stklen, ..., lhpar = list(t0 = -0.5, s = 0.75, sigR = 0.5))`, by sex
  as `list(F = , M = )`. Suggested FLicc fix: keep all input parameters in `attr(, "lhpar")`.

Checks:
- snapper, `fitacc(stocklen(...))` vs the same life history as a list: identical objective
  (14349.424429) and SSB/SSB0 (0.2589);
- sexed FLOSS hake with ALK, `stocklen_sex()` + lhpar extras vs list input: identical (38450.151433,
  SSB/SSB0 0.245);
- Lorenzen M at length → M at age 1.52 (age 0) to 0.18 (oldest); fit converges.

## SS3 reader updates

- Steepness estimated in SS3 is now estimated (`est_h`) with SS3's bounds; priors of SS3 type 2 (beta),
  3 (lognormal) and 6 (normal) become FLacc's mean + CV on the bounded logit; type 1 (symmetric beta)
  is not converted (flat prior, noted).
- r4ss `simple_3.30.13` through `ss3_to_flacc()` with h fixed: objective 27153.71, SSB/SSB0 0.105
  (earlier run 27153.64, 0.106; the difference comes from the new selectivity bounds); 449 s.

## Notes

- The bss SS3 report has a REC_BSS8AB index in F units, which the converter leaves out (explains
  the missing index in the 13 Dec diagnostics comparison).
- OSA "stray row" in the snapper demo plot: real data. The simulated survey has a few fish at 7 cm in
  2 years where FLacc predicts a proportion of about 1e-5.
- Same model through `flacc_input()` with steepness estimated (flat prior; SS3's is a symmetric
  beta): h 0.598 (SS3 initial value 0.614), SSB/SSB0 0.104, objective 27154.95. That is 1.24 above the
  fixed-h fit, the normalising constant of the logit-h prior (1.26), so the data part improved
  slightly. 90 s.

## CV young / old (14 Dec 2026)

HW: "implement cvl A1 spread". SS3's CV young / old, as an option (default stays one CV):
- `CVL = c(young, old)` (and `CVL_m`), or `cvl`, `cvl_old` in the life history; `cvl_ages = c(A1, A2)`
  (default 1 and the oldest age); `cvl_pattern = "length"` (linear in mean length at age between
  L(A1) and L(A2), SS3 CV_Growth_Pattern 0, default) or `"age"` (pattern 1); constant outside
  A1–A2 (smooth clamp, so it also works with estimated growth).
- With growth groups, the between/within split keeps its proportions at every age.
- `est_growth` takes `"cvl_old"` as well as `"cvl"`; `cvl.sd` is the prior SD of both (log scale).
- SS3 readers: input files (CV_young / CV_old, Growth_Age_for_L1 / L2; patterns 2 and 3, SD at A1 /
  A2, converted to CV by L(A1), L(A2)), reports (Growth_Parameters CVmin / CVmax, A1 / A2,
  `growthCVtype`); A2 = 999 → oldest age.
- ss3diags2 adapter: `Growth_Parameters` and the SD at age in `endgrowth` from the fitted CVs.

Checks:
- Regressions unchanged: snapper 14194.614193; sexed hake + ALK 38450.151433.
- Snapper with CV 0.15 / 0.08 at ages 1 / 10: CV at ages 0, 1, 3, 5, 10, 15 = 0.15, 0.15, 0.134,
  0.119, 0.08, 0.08 (age pattern) and 0.15, 0.15, 0.122, 0.103, 0.08, 0.08 (length pattern).
- Sexed FLOSS hake with ALK, growth and both CVs estimated (true CV 0.1): females 0.102 / 0.097,
  males 0.100 / 0.110; Linf 101.7 / 71.3 (true 100 / 70).
- ICES reports (`flacc_ss3_cv_young_old.csv`): anf 0.20 / 0.10, ank 0.244 / 0.10, rapa 0.25 / 0.125,
  hke 0.15 / 0.15 (constant), bss SD 2.3 / 10.8 cm → CV 0.153 / 0.123. For SD patterns the SD is
  linear in length in SS3 but FLacc interpolates the CV, so the CV between A1 and A2 is approximate.
