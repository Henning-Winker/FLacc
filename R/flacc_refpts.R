# F reporting (apical, Fbar, partial Fbar by fleet, harvest rates) and reference points for any stock-recruitment
# curve (Beverton-Holt or smoothed hockey stick), from the fitted equilibrium block (all growth groups and sexes).

# ages (rows) of the state vector: ages fastest, then growth group and sex
row_ages <- function(fit) rep(fit$data$biol$ages, times = length(fit$setup$M_v) / fit$setup$na)

# F at age (numbers-weighted over growth groups and sexes) of F-at-row v with numbers n
f_at_age <- function(v, n, ra, ages) vapply(ages, function(a) { i <- ra == a; sum(v[i] * n[i]) / max(sum(n[i]), 1e-30) }, 0)

# fleet F per year (apical, selectivity scaled to a maximum of 1)
fleet_F <- function(fit) {
  r <- fit$report; s <- fit$setup
  if (!is.null(r$Fyear)) r$Fyear else exp(matrix((fit$par %||% fit$obj$env$parList(fit$opt$par))$log_F, s$ny, s$nf))
}

#' Age range of Fbar
#'
#' `settings$fbar_range` if set (e.g. from an SS3 starter file); otherwise the ages at which the
#' combined F at age (all fleets, numbers-weighted over growth groups and sexes, mean of the last
#' `nyears` years) is at least `min_sel` of its maximum.
#' @param fit a `flacc_fit`.
#' @param nyears years averaged.
#' @param min_sel relative selectivity threshold.
#' @return c(minfbar, maxfbar).
#' @export
flacc_fbar_ages <- function(fit, nyears = 3, min_sel = 0.5) {
  if (!is.null(fit$settings$fbar_range)) return(stats::setNames(as.numeric(fit$settings$fbar_range), c("minfbar", "maxfbar")))
  r <- fit$report; s <- fit$setup; ages <- fit$data$biol$ages; ra <- row_ages(fit); Fm <- fleet_F(fit)
  yy <- max(1, s$ny - nyears + 1):s$ny
  fa <- rowMeans(vapply(yy, function(y) f_at_age(Reduce(`+`, lapply(seq_len(s$nf), function(f) vz_at(r, f, y) * Fm[y, f])), r$Nall[[y]], ra, ages), numeric(length(ages))))
  ok <- ages[fa >= min_sel * max(fa)]
  stats::setNames(c(min(ok), max(ok)), c("minfbar", "maxfbar"))
}

#' Fishing mortality by year in several units
#'
#' Total Fbar and partial Fbar by fleet over the Fbar ages ([flacc_fbar_ages()]): F at age is
#' additive across fleets and Fbar is a mean over ages, so the partial Fbar sum to the total
#' (SS3 `F_report_units` 5, FLR `fbar()`). Also the sum of the fleets' apical F (SS3 units 3,
#' FLacc's internal F; overstates total F when fleets select different sizes) and the harvest
#' rates in biomass (catch / biomass at the start of the year) and numbers.
#' @param fit a `flacc_fit`.
#' @return data frame by year: `Fbar`, `Fbar_<fleet>`, `F_apical_sum`, `HR_biomass`, `HR_numbers`.
#' @export
flacc_fbar <- function(fit) {
  r <- fit$report; s <- fit$setup; ages <- fit$data$biol$ages; ra <- row_ages(fit); Fm <- fleet_F(fit)
  fr <- flacc_fbar_ages(fit); ia <- ages >= fr[1] & ages <= fr[2]
  wt <- r$wt_v %||% s$wt_v; cw <- r$cwt_v %||% s$cwt_v
  out <- t(vapply(seq_len(s$ny), function(y) {
    n <- r$Nall[[y]]; z <- r$Zall[[y]]
    part <- vapply(seq_len(s$nf), function(f) mean(f_at_age(vz_at(r, f, y) * Fm[y, f], n, ra, ages)[ia]), 0)
    Ftot_row <- Reduce(`+`, lapply(seq_len(s$nf), function(f) vz_at(r, f, y) * Fm[y, f]))
    cn <- Ftot_row / z * (1 - exp(-z)) * n
    c(sum(part), part, sum(Fm[y, ]), sum(r$Cpred[y, ]) / sum(n * (if (!is.null(r$wt_y)) r$wt_y[y, ] else wt)), sum(cn) / sum(n))
  }, numeric(s$nf + 4)))
  colnames(out) <- c("Fbar", paste0("Fbar_", fit$data$fleets), "F_apical_sum", "HR_biomass", "HR_numbers")
  data.frame(year = fit$data$years, out, check.names = FALSE)
}

# SS3 survival-based stock-recruitment (SRR type 7; Taylor et al. 2013): pup survival falls from its maximum at low SSB
# to R0 / SSB0 at SSB0; zfrac the fraction of the gap closed, beta the shape. R = S exp((1 - (S/S0)^beta)(zmin - z0) + z0)
sr_survival <- function(S, R0, S0, zfrac, beta) {
  z0 <- log(R0 / S0); zmin <- z0 * (1 - zfrac)
  S * exp((1 - (S / S0)^beta) * (zmin - z0) + z0)
}

# mean recruitment of the stock-recruitment curves other than the hockey stick (AD-safe): Beverton-Holt (SS3 3),
# Beverton-Holt flat beyond SSB0 (6), Ricker (2: R0 x exp(h (1 - x)), x = S / S0, h unbounded above 1), Shepherd (8,
# shape c), Ricker with power gamma (9) and no relationship (4: R0), as SS3 (Punt & Cope 2019 for 8 and 9)
sr_curve <- function(S, R0, S0, sr, h, pars = list()) {
  x <- S / S0
  switch(sr,
    bevholt = 4 * h * R0 * S / (S0 * (1 - h) + S * (5 * h - 1)),
    bh_flat = { w <- ad_step(x - 1, 1e-4); (1 - w) * 4 * h * R0 * S / (S0 * (1 - h) + S * (5 * h - 1)) + w * R0 },
    ricker = R0 * x * exp(h * (1 - x)),                               # SS3 SRR 2: h is the exponent, true steepness 0.2 exp(0.8 h)
    rickerSV = R0 * x * exp(log(5 * h) / 0.8 * (1 - x)),             # FLSRTMB / FLCore rickerSV: h = R(0.2 SSB0) / R0
    shepherd = { cc <- pars$c; ha <- 0.2 + (h - 0.2) / 0.8 * (1 / (5 * 0.2^cc) - 0.2)
                 5 * ha * R0 * (1 - 0.2^cc) * x / (1 - 5 * ha * 0.2^cc + (5 * ha - 1) * x^cc) },
    ricker_power = { tm <- 1 - x; tm <- 0.001 + (tm - 0.001) * ad_step(tm - 0.001, 1e-5)
                     R0 * (1 - tm) * exp(log(5 * h) * tm^pars$gamma / 0.8) },
    none = R0 + 0 * S,
    stop("unknown stock-recruitment curve ", sr))
}

# equilibrium recruitment for spawning biomass per recruit sbpr (absolute) under the fitted SR
eq_recruit <- function(sbpr, sr, R0, S0, h, bp, gamma = 0.1, zfrac = NULL, beta = NULL, pars = list()) {
  spr0 <- S0 / R0
  if (sr %in% c("ricker", "rickerSV", "shepherd", "ricker_power", "none", "bh_flat")) {
    r <- sbpr / spr0                                   # SPR; x = S / S0 at equilibrium, R = R0 x / r
    x <- switch(sr,
      bh_flat = (4 * h * r - (1 - h)) / (5 * h - 1),
      ricker = 1 - log(1 / r) / h,
      rickerSV = 1 - 0.8 * log(1 / r) / log(5 * h),
      shepherd = { cc <- pars$c; ha <- 0.2 + (h - 0.2) / 0.8 * (1 / (5 * 0.2^cc) - 0.2)
                   v <- (5 * ha * (1 - 0.2^cc) * r - 1 + 5 * ha * 0.2^cc) / (5 * ha - 1); ifelse(v > 0, v^(1 / cc), 0) },
      ricker_power = { v <- 0.8 * log(1 / r) / log(5 * h); 1 - ifelse(v > 0, v, 0)^(1 / pars$gamma) },
      none = r)
    if (sr == "none") return(ifelse(sbpr > 0, R0, 0))
    return(ifelse(r > 0 & x > 0, R0 * pmin(x, if (sr %in% c("ricker", "rickerSV")) Inf else 1) / r, 0))
  }
  if (sr == "survival") {
    z0 <- log(R0 / S0); zmin <- z0 * (1 - zfrac)
    # 1 / sbpr = exp((1 - x^beta)(zmin - z0) + z0), x = S / S0
    xb <- 1 - (log(1 / sbpr) - z0) / (zmin - z0)
    S <- ifelse(sbpr > 0 & xb > 0, S0 * pmax(xb, 0)^(1 / beta), 0)
    return(ifelse(sbpr > 0, S / sbpr, 0))
  }
  if (sr == "bevholt") {
    x <- sbpr / spr0
    return(ifelse(x > 0, pmax(R0 * (4 * h * x - (1 - h)) / ((5 * h - 1) * x), 0), 0))
  }
  Sb <- bp * S0; gm2 <- (gamma * Sb)^2 / 4
  g <- function(x) x + sqrt(Sb^2 + gm2) - sqrt((x - Sb)^2 + gm2)
  vapply(sbpr, function(p) {
    if (p <= 0) return(0)
    f <- function(S) R0 * g(S) / g(S0) * p - S
    lo <- 1e-10 * S0
    if (f(lo) <= 0) return(0)
    S <- stats::uniroot(f, c(lo, R0 * p * 1.2 + S0 * 1e-6), tol = 1e-10 * S0)$root
    S / p
  }, 0)
}

#' Reference points of a FLacc fit
#'
#' Equilibrium reference points from the fitted per-recruit block (all growth groups and sexes,
#' fleet F shares and selectivity averaged over the last `nyears` years) and the fitted
#' stock-recruitment curve (Beverton-Holt with h, or the smoothed hockey stick with breakpoint
#' `bp` x SSB0; see [flacc_settings()]):
#'
#' * SPR-based: F_SPR_x for `settings$spr_x` (default 20, 30, 35, 40%).
#' * Biomass-based: F_SB_x giving SSB/SSB0 = x for `settings$sb_x` (20, 30, 40%).
#' * Yield per recruit: F0.1 (slope of YPR = 0.1 x slope at F = 0) and Fmax (NA when YPR has no
#'   interior maximum, e.g. with dome-shaped selectivity or low M); SPR, SSB and SSB/SSB0 at F0.1.
#' * MSY: Fmsy, MSY, SSBmsy, SSBmsy/SSB0, SPRmsy.
#' * Limits: Blim as fractions of SSB0 and of SSBmsy (`settings$blim`), the hockey-stick breakpoint,
#'   Flim at each Blim, and Fcrash.
#' * Unfished: SSB0, R0, B0 (total biomass).
#'
#' Every F is given as the sum of apical fleet F (FLacc's internal F), as total Fbar over
#' [flacc_fbar_ages()], as partial Fbar by fleet and in the reporting basis `settings$F_report` (column `F_report`;
#' [flacc_F()]), so ratios can be formed in either unit.
#'
#' @param fit a `flacc_fit`.
#' @param nyears years over which the fleet mix is averaged.
#' @param h,bp optional steepness or breakpoint to use instead of the fitted values (see
#'   [flacc_refpts_h()]).
#' @return a named numeric vector (with attribute `table`, a data frame with the F of each
#'   F-based quantity in all units).
#' @export
flacc_refpts <- function(fit, nyears = 3, h = NULL, bp = NULL) {
  st <- fit$settings; r <- fit$report; s <- fit$setup
  sr <- st$sr %||% "bevholt"; R0 <- r$R0; S0 <- r$SSB0
  h <- h %||% r$h %||% fit$data$biol$h
  bp <- bp %||% r$bp %||% (0.2 / h)
  pb <- flacc_prbrp(fit, nyears = nyears)
  # F range: extend until SPR < 1%
  Fhi <- 3; while (Fhi < 50 && flacc_prbrp(fit, nyears, Fseq = Fhi)$SBPR / pb$spr0 > 0.01) Fhi <- Fhi * 2
  Fseq <- c(seq(0, 0.05 * Fhi, length.out = 401), seq(0.05 * Fhi, Fhi, length.out = 1601)[-1])
  pb <- flacc_prbrp(fit, nyears = nyears, Fseq = Fseq)
  spr <- pb$SBPR / pb$spr0
  Req <- eq_recruit(pb$SBPR, sr, R0, S0, h, bp, st$hs.gamma %||% 0.1, st$sr.zfrac, st$sr.beta, list(c = st$sr.c, gamma = st$sr.gamma))
  SSBeq <- Req * pb$SBPR; Yeq <- Req * pb$YPR
  sf <- function(y) stats::splinefun(Fseq, y)
  root <- function(fun, target) {
    v <- fun(Fseq) - target
    i <- which(diff(sign(v)) != 0)[1]
    if (is.na(i)) return(NA_real_)
    stats::uniroot(function(x) fun(x) - target, Fseq[c(i, i + 1)], tol = 1e-10)$root
  }
  spr_f <- sf(spr); ssb_f <- sf(SSBeq / S0); ypr_f <- sf(pb$YPR); y_f <- sf(Yeq)
  # MSY
  i <- which.max(Yeq)
  Fmsy <- if (i > 1 && i < length(Fseq)) stats::optimize(function(x) -y_f(x), Fseq[c(i - 1, i + 1)])$minimum else Fseq[i]
  # YPR: F0.1 and Fmax from the derivative of the spline
  dypr <- function(x) ypr_f(x, deriv = 1); slope0 <- dypr(0)
  F01 <- root(dypr, 0.1 * slope0)
  Fmax <- root(dypr, 0)
  vals <- c(Fmsy = Fmsy, MSY = y_f(Fmsy), SSBmsy = ssb_f(Fmsy) * S0, SSBmsy_SSB0 = ssb_f(Fmsy), SPRmsy = spr_f(Fmsy),
            SSB0 = S0, R0 = R0, B0 = R0 * sum(eq_npr_num(s$M_v, s$na, s$nb %||% s$ng, s$wb %||% s$wg, s$sc, r$eqs$M) * (r$wt_v %||% s$wt_v)),
            F0.1 = F01, SPR_F0.1 = spr_f(F01), B_F0.1 = ssb_f(F01) * S0, B_F0.1_SSB0 = ssb_f(F01), Fmax = Fmax,
            h = h, h_eq = if (sr == "ricker") 0.2 * exp(0.8 * h) else h)   # h_eq: steepness R(0.2 SSB0) / R0
  if (sr == "hockey") {
    Sb <- bp * S0; gm2 <- ((st$hs.gamma %||% 0.1) * Sb)^2 / 4; g <- function(x) x + sqrt(Sb^2 + gm2) - sqrt((x - Sb)^2 + gm2)
    vals["h_eq"] <- g(0.2 * S0) / g(S0); vals["bp"] <- bp; vals["Blim_bp"] <- Sb
  }
  for (x in st$spr_x %||% c(20, 30, 35, 40)) vals[paste0("F_SPR", x)] <- root(spr_f, x / 100)
  for (x in st$sb_x %||% c(20, 30, 40)) vals[paste0("F_SB", x)] <- root(ssb_f, x / 100)
  bl <- st$blim %||% c(SSB0 = 0.2, SSBmsy = 0.5)
  for (k in names(bl)) {
    B <- bl[[k]] * vals[[k]]; nm <- paste0("Blim_", k); vals[nm] <- B
    vals[paste0("Flim_", k)] <- root(ssb_f, B / S0)
  }
  if (sr == "hockey") vals["Flim_bp"] <- root(ssb_f, bp)
  vals["Fcrash"] <- root(ssb_f, 1e-4)
  vals["Fspr"] <- root(spr_f, (st$spr_ref %||% 40) / 100)            # backward compatible
  # F-based quantities in Fbar and partial Fbar units
  fq <- names(vals)[grepl("^F", names(vals)) & !grepl("^F_SPR$", names(vals))]
  tab <- do.call(rbind, lapply(fq, function(k) {
    Fv <- vals[[k]]
    u <- if (is.finite(Fv)) flacc_prbrp(fit, nyears, Fseq = Fv, fbar = TRUE)$fbar else rep(NA, length(fit$data$fleets) + 1)
    data.frame(quantity = k, F_apical_sum = Fv, Fbar = u[1], t(stats::setNames(u[-1], paste0("Fbar_", fit$data$fleets))),
               F_report = tryCatch(flacc_F_eq(fit, Fv, nyears = nyears), error = function(e) NA_real_), check.names = FALSE)
  }))
  attr(vals, "table") <- tab
  attr(vals, "fbar_ages") <- flacc_fbar_ages(fit)
  vals
}

#' Reference points over a range of steepness values
#'
#' The same fit's per-recruit block with other steepness values (Beverton-Holt) or the matching
#' breakpoints 0.2 / h (hockey stick), with R0 and SSB0 kept: SPR-based points and F0.1 do not
#' change; F_SB_x, B_F0.1 and the MSY quantities do.
#' @param fit a `flacc_fit`.
#' @param h steepness values.
#' @return data frame, one row per h.
#' @export
flacc_refpts_h <- function(fit, h = c(0.6, 0.7, 0.8)) {
  hockey <- identical(fit$settings$sr, "hockey")
  do.call(rbind, lapply(h, function(x) {
    v <- if (hockey) flacc_refpts(fit, h = x, bp = 0.2 / x) else flacc_refpts(fit, h = x)
    data.frame(h = x, t(v[c("Fmsy", "SSBmsy_SSB0", "SPRmsy", "F0.1", "SPR_F0.1", "B_F0.1_SSB0", grep("^F_SPR|^F_SB", names(v), value = TRUE))]),
               check.names = FALSE)
  }))
}
