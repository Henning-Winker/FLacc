# F in a reporting basis, as SS3's F_report_units (starter file): the F that FLacc reports (print, status, plots, Kobe)
# and the matching Fmsy. FLacc's internal F (fit$report$Ftot, fit$refpts) stays the sum of the fleets' apical F.

F_report_codes <- c(exploitation_bio = 1, exploitation_num = 2, apical_sum = 3, fbar_num = 4, fbar = 5)

#' F reporting bases
#'
#' The F that FLacc reports: in `print()`, [flacc_status()], [plot_flacc()] and the Kobe plots, set by
#' `settings$F_report` (default `"fbar"`). The options follow SS3's `F_report_units` (starter file):
#'
#' | `F_report` | SS3 | F of year y |
#' |---|---|---|
#' | `"exploitation_bio"` | 1 | dead catch biomass (all ages) / biomass at ages >= `F_report_age` (SS3 summary biomass) |
#' | `"exploitation_num"` | 2 | dead catch numbers (all ages) / numbers at ages >= `F_report_age` |
#' | `"apical_sum"` | 3 | sum of the fleets' apical F (FLacc's internal F) |
#' | `"fbar_num"` | 4 | F at age over the Fbar ages, weighted by numbers |
#' | `"fbar"` | 5 | F at age over the Fbar ages, unweighted (ICES Fbar; default) |
#'
#' The Fbar ages are [flacc_fbar_ages()] (`settings$fbar_range`). Fmsy (and the other F reference points) are given in
#' the same basis at their equilibrium, so F/Fmsy compares like with like. [ss3rep_to_flacc()] sets `F_report`,
#' `fbar_range` and `F_report_age` from the SS3 run's starter file (the report's `F_report_basis` / `F_std_basis`).
#' Confidence intervals of the reported F scale those of the apical F (`log_F`) by the ratio of the two in each year.
#'
#' @param fit a `flacc_fit`.
#' @param basis one of the bases above (default `fit$settings$F_report`, else `"fbar"`).
#' @return `flacc_F()`: data frame by year with `F` in the basis, `F_apical_sum` and `scale` (their ratio), with
#'   attributes `basis`, `label` and `Fmsy` (in the basis). `flacc_F_eq()`: F in the basis at the equilibrium of the
#'   apical F `Fapical`.
#' @export
flacc_F <- function(fit, basis = NULL) {
  basis <- flacc_F_basis(fit, basis)
  r <- fit$report; s <- fit$setup; ages <- fit$data$biol$ages; ra <- row_ages(fit); Fm <- fleet_F(fit)
  fr <- flacc_fbar_ages(fit); ia <- ages >= fr[1] & ages <= fr[2]
  a0 <- fit$settings$F_report_age %||% min(ages); ir <- ra >= a0
  wt <- r$wt_v %||% s$wt_v; cw <- r$cwt_v %||% s$cwt_v
  Fb <- vapply(seq_len(s$ny), function(y) {
    n <- r$Nall[[y]]
    Frow <- Reduce(`+`, lapply(seq_len(s$nf), function(f) vz_at(r, f, y) * Fm[y, f]))
    switch(basis,
      apical_sum = sum(Fm[y, ]),
      fbar = mean(f_at_age(Frow, n, ra, ages)[ia]),
      fbar_num = { Fa <- f_at_age(Frow, n, ra, ages); Na <- vapply(ages, function(a) sum(n[ra == a]), 0); sum(Fa[ia] * Na[ia]) / sum(Na[ia]) },
      { z <- r$Zall[[y]]; cn <- Frow / z * (1 - exp(-z)) * n
        if (basis == "exploitation_num") sum(cn) / sum(n[ir])
        else { w <- if (is.matrix(r$wt_y)) r$wt_y[y, ] else wt
               cb <- sum(vapply(seq_len(s$nf), function(f)       # catch biomass, each fleet with its catch weight
                 sum(vz_at(r, f, y) * Fm[y, f] / z * (1 - exp(-z)) * n * catch_wt_at(r, s, f, y)), 0))
               cb / sum((n * w)[ir]) } })
  }, 0)
  Fa <- r$Ftot
  out <- data.frame(year = fit$data$years, F = Fb, F_apical_sum = Fa, scale = ifelse(Fa > 0, Fb / Fa, 1))
  attr(out, "basis") <- basis; attr(out, "label") <- flacc_F_label(fit, basis)
  attr(out, "Fmsy") <- if (!is.null(fit$refpts)) flacc_F_eq(fit, fit$refpts[["Fmsy"]], basis) else NA
  out
}

#' @rdname flacc_F
#' @param Fapical apical F (sum of the fleets' apical F, FLacc's internal F) of the equilibrium.
#' @param nyears years over which the fleet mix is averaged (as [flacc_refpts()]).
#' @export
flacc_F_eq <- function(fit, Fapical, basis = NULL, nyears = 3) {
  basis <- flacc_F_basis(fit, basis)
  if (!is.finite(Fapical)) return(NA_real_)
  if (basis == "apical_sum") return(Fapical)
  s <- fit$setup; r <- fit$report; ages <- fit$data$biol$ages; ra <- row_ages(fit)
  pb <- flacc_prbrp(fit, nyears = nyears, Fseq = 0)   # fleet mix (shares) and combined selectivity
  vz <- pb$vz; wt <- r$wt_v %||% s$wt_v; cw <- r$cwt_v %||% s$cwt_v
  Z <- s$M_v + Fapical * vz; n <- eq_npr_num(Z, s$na, s$nb %||% s$ng, s$wb %||% s$wg, s$sc)
  Frow <- Fapical * vz
  fr <- flacc_fbar_ages(fit); ia <- ages >= fr[1] & ages <= fr[2]
  a0 <- fit$settings$F_report_age %||% min(ages); ir <- ra >= a0
  switch(basis,
    fbar = mean(f_at_age(Frow, n, ra, ages)[ia]),
    fbar_num = { Fa <- f_at_age(Frow, n, ra, ages); Na <- vapply(ages, function(a) sum(n[ra == a]), 0); sum(Fa[ia] * Na[ia]) / sum(Na[ia]) },
    { cn <- Frow / Z * (1 - exp(-Z)) * n
      if (basis == "exploitation_num") sum(cn) / sum(n[ir])
      else { cwv <- if (is.list(cw)) Reduce(`+`, Map(function(v, w, sh) v * w * sh, r$vz, cw, pb$shares)) / pmax(vz, 1e-30) else cw
             sum(cn * cwv) / sum((n * wt)[ir]) } })
}

# catch weight at row of fleet f in year y: by fleet and year (list of year x row matrices, or one matrix), by fleet
# (list of vectors) or one vector
catch_wt_at <- function(r, s, f, y) {
  cw <- r$cwt_y
  if (is.list(cw) && length(cw) >= f && is.matrix(cw[[f]])) return(cw[[f]][y, ])
  if (is.matrix(cw)) return(cw[y, ])
  cv <- r$cwt_v %||% s$cwt_v
  if (is.list(cv)) cv[[f]] else cv
}

flacc_F_basis <- function(fit, basis = NULL) {
  b <- basis %||% fit$settings$F_report %||% "fbar"
  if (is.numeric(b)) b <- names(F_report_codes)[match(b, F_report_codes)]
  match.arg(b, names(F_report_codes))
}

flacc_F_label <- function(fit, basis) {
  fr <- flacc_fbar_ages(fit); a0 <- fit$settings$F_report_age %||% min(fit$data$biol$ages)
  switch(basis, fbar = paste0("Fbar ", fr[1], "-", fr[2]), fbar_num = paste0("F ", fr[1], "-", fr[2], " (numbers-weighted)"),
         apical_sum = "sum of apical F", exploitation_num = paste0("exploitation rate (numbers, ages ", a0, "+)"),
         exploitation_bio = paste0("exploitation rate (biomass, ages ", a0, "+)"))
}

# SS3 report's F basis (F_report_basis, or F_std_basis in some r4ss versions), e.g. "_abs_F;_with_F=Z-M;_for_ages_unweighted_2_6"
# or "_abs_F;_with_F=Exploit(bio)": FLacc's F_report and the Fbar ages; NULL if it cannot be read
ss3_F_report <- function(rep) {
  x <- c(rep$F_report_basis, rep$F_std_basis)[1]
  if (is.null(x) || !nzchar(x)) return(NULL)
  rg <- regmatches(x, regexec("ages[^0-9]*([0-9]+)_([0-9]+)", x))[[1]]
  basis <- if (grepl("Exploit\\(bio\\)", x, ignore.case = TRUE)) "exploitation_bio"
    else if (grepl("Exploit\\(num\\)", x, ignore.case = TRUE)) "exploitation_num"
    else if (grepl("sum\\(|apical|full_F", x, ignore.case = TRUE)) "apical_sum"
    else if (grepl("Z-M", x) && grepl("unweighted", x)) "fbar"
    else if (grepl("Z-M", x)) "fbar_num" else NULL
  if (is.null(basis)) return(NULL)
  list(F_report = basis, fbar_range = if (length(rg) == 3) as.numeric(rg[2:3]) else NULL,
       relative = grepl("Fmsy|F\\)/\\(", x), text = x)
}
