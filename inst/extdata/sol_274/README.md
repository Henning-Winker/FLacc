# sol_274 data

Received 17 Dec 2026 (Henning Winker), as given; not edited.

- `sol.27.4.rds`: report of the SS3 base run (`r4ss::SS_output()` list; SS3 3.30.24.2), the FLacc input
  (`ss3rep_to_flacc()`).
- `ss3/`: SS3 input files of that run: `starter.ss`, `sol274.dat`, `sol274.ctl`, `forecast.ss`, `wtatage.ss`
  (empirical weight at age: fleet 0 stock, -1 mid-year, -2 maturity x fecundity, 1-4 fleets).

Model: 1957-2025, one sex, ages 0-10+, one season. Fleets: 1 Fleet (landings, age comps), 2 BTS and 3 COAST
(surveys, numbers, month 8, age comps), 4 Discards (bycatch fleet, dead discards, age comps from 2002). Age-based
selectivity (pattern 12 logistic for the fleet with a random walk 2009-2021; pattern 20 double normal for the others),
M at age from breakpoints, Dirichlet-multinomial weighting, Beverton-Holt h = 0.665 and sigmaR = 0.538 fixed, main
recruitment deviations summing to zero (do_recdev 1), early deviations for ages 1-8, initial F.
