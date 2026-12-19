# her_2532 data

Copied 17 Dec 2026 from ss3diags2 (`inst/extdata/her.27.25-2932/`, ss3diags2 commit fc23aed), as given; not edited.

- `her.27.25-2932.rds`: list of three SS3 runs (`Run1`, `Run2`, `Run3`), each an `r4ss::SS_output()` list
  (SS3 3.30.22). The runs differ only in natural mortality (M at age by year, replaced by year with blocks).

Model: central Baltic herring (ICES SD 25-29, 32), 1903-2024, one sex, ages 0-8+, one season. Fleets: 1 Fleet
(catch, age comps), 2 Acoustics (survey, age comps). Age selectivity pattern 17 (random walk over ages, zero at age 0,
flat from age 5), empirical weight at age (wtatage), Dirichlet-multinomial weighting (both theta estimated),
Beverton-Holt steepness estimated (prior 0.74, SD 0.11), sigmaR 0.5, recruitment autocorrelation 0.18, early
recruitment deviations 1966-1973, main 1974-2023 (summing to zero), late 2024, initial F. Benchmark biology 2015-2024.
