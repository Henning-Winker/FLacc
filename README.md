# FLacc: length-based assessment of cohort compositions in FLR

FLacc is the dynamic, age-structured sibling of [FLicc](https://github.com/Henning-Winker/FLicc)
(integrated catch curves). Each year's length composition, by fleet and sex, is built up from
the cohorts that produced it, with their own recruitment strength and accumulated fishing
mortality, instead of an equilibrium catch curve at that year's F. It is aimed at the
data-limited to data-moderate transition: **catch, indices and length compositions** (age-length
keys later).

Design choices:

- **Growth-type groups** (`ngtg`, as FLicc and FLOSS): persistent growth variability, so that
  size-selective fishing removes fast growers (Lee's phenomenon). `ngtg = 1` gives a standard
  age-structured model (RCM / Stock Synthesis without platoons).
- **Within-year timing by data source**: fishery length samples taken through the year and pooled
  (`"continuous"`) or point samples (surveys, a fraction of the year), handled inside an annual
  model — no seasons or super-periods.
- **FLicc selectivity** (`logistic`, `dsnormal`, `normal`, `binormal`, `bidsnormal`), with
  FLicc's parameters and `sel_fixed`.
- **Settings as FLicc and JABBA3** (`flacc_settings()`): FLicc names for growth groups, length
  likelihoods (`obs_model = "mn"` / `"dm"`), catch and reference points; JABBA3 names for indices
  (additive observation error, `sdi.est`, `sets.q`, `sets.var`, q priors, weights).
- **FLR in and out**: `FLQuants` (FLicc) and `FLIndices` (JABBA3) or csv files in; `FLStock`,
  `FLQuants`, `FLPar` reference points and MVLN status draws out.
- **RTMB** engine. Model structure adapted from SAMtool's RCM (Blue Matter Science, GPL-3).

Status: stage-1 prototype (one sex, growth fixed, catch conditioning). Planned: sexes, ALKs and
growth estimation, SS3 inputs (via ss3diags2 converters), ss3diags-style diagnostics, forecasts,
and conversion of fits to FLOSS operating models.

```r
remotes::install_github("Henning-Winker/FLacc")
library(FLacc)
dat <- flacc_data(catch = catch, lfd = lfd, indices = idx, lhpar = lhpar,
                  sel_fun = c(Linefish = "logistic", Survey = "dsnormal"),
                  timing = list(Linefish = "continuous", Survey = 0.25))
fit <- fit_flacc(dat, settings = list(ngtg = 13, obs_model = "mn"))
fit
fit$flr$stock          # FLStock
flacc_mvln(fit)        # status draws
```

License: GPL (>= 3).
