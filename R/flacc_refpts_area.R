# Spatial equilibrium reference points (Kapur et al. 2021, Fish. Res. 244: 106132, global density dependence):
# depletion by area at the reference points, and MSY with F allocated freely among areas or fleets.

# equilibrium per recruit with fleet F vector Fv (each fleet's apical F, as fit$report$Fyear): numbers per recruit by
# row (start of the year), yield per recruit by fleet and spawning biomass per recruit (total and by area)
eq_pr_fleets <- function(fit, Fv, cache = NULL) {
  s <- fit$setup; r <- fit$report
  cache <- cache %||% eq_pr_cache(fit)
  nf <- length(Fv); wb <- s$wb %||% s$wg; fec <- cache$fec
  if (!is.null(cache$pat)) {
    nse <- s$nse; dur <- s$sdur %||% rep(1 / nse, nse); eqs <- r$eqs; pat <- cache$pat
    Zs <- lapply(seq_len(nse), function(q) { z <- as.numeric(eqs$M[[q]])
      for (f in seq_len(nf)) z <- z + Fv[f] * pat[q, f] * as.numeric(eqs$vz[[q]][[f]]); z })
    Za <- Reduce(`+`, Map(`*`, Zs, dur))
    n <- eq_npr_num(Za, s$na, s$nb %||% s$ng, wb, s$sc, Zs)
    y <- numeric(nf); nn <- n
    for (q in seq_len(nse)) {
      for (f in seq_len(nf)) y[f] <- y[f] + sum(Fv[f] * pat[q, f] * as.numeric(eqs$yv[[q]][[f]]) / Zs[[q]] * nn * (1 - exp(-Zs[[q]] * dur[q])))
      nn <- nn * exp(-Zs[[q]] * dur[q])
      if (q < nse && !is.null(s$sc) && isTRUE(s$sc$seasonal)) nn <- sc_apply(nn, s$sc, s$sc$hw)
    }
  } else {
    Z <- s$M_v; for (f in seq_len(nf)) Z <- Z + Fv[f] * r$vz[[f]]
    n <- eq_npr_num(Z, s$na, s$nb %||% s$ng, wb, s$sc)
    y <- vapply(seq_len(nf), function(f) {
      if (!is.null(r$yv)) sum(Fv[f] * r$yv[[f]] / Z * n * (1 - exp(-Z)))
      else sum(Fv[f] * r$vz[[f]] / Z * n * (1 - exp(-Z)) * cache$cwt) }, 0)
  }
  sb <- n * fec
  list(n = n, YPR_f = y, YPR = sum(y), SBPR = sum(sb),
       SBPR_area = if (is.null(cache$arow)) NULL else vapply(seq_len(cache$narea), function(a) sum(sb[cache$arow == a]), 0))
}

eq_pr_cache <- function(fit, nyears = 3) {
  s <- fit$setup; r <- fit$report
  yy <- max(1, s$ny - nyears + 1):s$ny
  seas <- (s$nse %||% 1) > 1 && !is.null(r$eqs)
  list(fec = as.numeric((r$wt_v %||% s$wt_v) * (r$mat_v %||% s$mat_v)), cwt = r$cwt_v %||% s$cwt_v,
       pat = if (seas) flacc_season_pattern(r, s, yy) else NULL,
       arow = s$area$row, narea = s$area$n %||% 0L)
}

# equilibrium state (yield by fleet, SSB total and by area) for fleet F vector Fv, with the fitted stock-recruitment
eq_state_fleets <- function(fit, Fv, cache, R0, S0, h, bp) {
  st <- fit$settings; sr <- st$sr %||% "bevholt"
  e <- eq_pr_fleets(fit, Fv, cache)
  R <- eq_recruit(e$SBPR, sr, R0, S0, h, bp, st$hs.gamma %||% 0.1, st$sr.zfrac, st$sr.beta, list(c = st$sr.c, gamma = st$sr.gamma))
  list(R = R, Y_f = R * e$YPR_f, Y = R * e$YPR, SSB = R * e$SBPR, SSB_area = if (is.null(e$SBPR_area)) NULL else R * e$SBPR_area)
}

#' Spatial reference points: depletion by area and MSY with F allocated among areas or fleets
#'
#' Equilibrium reference points for models with areas (`settings$areas`) or several fleets, after Kapur et al. (2021,
#' Fish. Res. 244: 106132), under FLacc's global density dependence (one stock-recruitment curve for the summed SSB,
#' recruits split among areas by the fitted base shares; no movement between areas):
#'
#' * **Depletion by area**: SSB0, SSB at the global Fmsy ([flacc_refpts()]: one multiplier on the recent fleet F
#'   pattern) and its ratio to SSB0, by area; and the last year's SSB by area relative to both. A global model can be
#'   on target in total while one area is depleted.
#' * **MSY with free allocation** (`by`): total yield maximised over one F multiplier per area (fleets of the same
#'   area keep their recent relative F; fleets fishing all areas form their own unit) or per fleet. Reported: the
#'   multipliers, F (sum of apical fleet F) and yield by unit, total MSY, SSB and SSB/SSB0 total and by area, and the
#'   gain over the global MSY ("yield premium"). Yield surfaces are often flat across allocations: `surface = TRUE`
#'   adds the yield on a grid of multipliers (two units) relative to the free MSY.
#'
#' Under global density dependence an area's recruits do not depend on its own spawners, so the free allocation can
#' fish an area down to a few per cent of its SSB0 (the local depletion that Kapur et al. warn of). `min_dep` keeps
#' each area's SSB/SSB0 at or above a floor (e.g. 0.2) in the free allocation.
#'
#' Fleet F shares, selectivity, seasonal F pattern and biology are those of [flacc_refpts()] (last `nyears`).
#' @param fit a `flacc_fit`.
#' @param by "area" (needs `settings$areas`) or "fleet".
#' @param nyears years over which the fleet mix is averaged.
#' @param min_dep floor on SSB/SSB0 of every area in the free allocation (NULL: none; areas only).
#' @param surface add the yield surface (two allocation units only).
#' @param ngrid grid points per unit for the surface.
#' @return a list: `global` (Fmsy, MSY, SSBmsy, SSBmsy_SSB0), `area` (data frame by area: SSB0, SSB at the global
#'   Fmsy, at the free MSY and in the last year, and their ratios), `alloc` (data frame by unit: multiplier, F, yield
#'   and fleets), `msy` (total MSY, SSB, SSB/SSB0 and premium of the free allocation) and `surface` (if asked).
#' @export
flacc_refpts_area <- function(fit, by = c("area", "fleet"), nyears = 3, min_dep = NULL, surface = FALSE, ngrid = 41) {
  by <- match.arg(by); s <- fit$setup; r <- fit$report; st <- fit$settings; d <- fit$data
  if (by == "area" && is.null(s$area)) stop("by = \"area\" needs a model with areas (settings$areas); use by = \"fleet\"")
  rp <- fit$refpts %||% flacc_refpts(fit, nyears = nyears)
  R0 <- r$R0; S0 <- r$SSB0; h <- r$h %||% d$biol$h; bp <- r$bp %||% (0.2 / h)
  cache <- eq_pr_cache(fit, nyears)
  Fm <- fleet_F(fit); yy <- max(1, s$ny - nyears + 1):s$ny
  sh <- colMeans(Fm[yy, , drop = FALSE]); sh <- sh / sum(sh)
  nf <- length(sh)
  # allocation units: areas (fleets fishing all areas as one more unit) or fleets
  unit <- if (by == "area") { u <- s$area$fleet; ifelse(is.na(u), s$area$n + 1L, u) } else seq_len(nf)
  uid <- sort(unique(unit[sh > 0])); nu <- length(uid)
  ulab <- if (by == "area") ifelse(uid > s$area$n, "all areas", s$area$names[pmin(uid, s$area$n)]) else d$fleets[uid]
  Fv_of <- function(m) { mm <- rep(0, nf); for (k in seq_len(nu)) mm[unit == uid[k]] <- m[k]; sh * mm }
  e0 <- eq_pr_fleets(fit, rep(0, nf), cache)
  SSB0_area <- if (!is.null(e0$SBPR_area)) R0 * e0$SBPR_area else NULL
  # global Fmsy (one multiplier) and the state there
  Fg <- rp[["Fmsy"]]; eg <- eq_state_fleets(fit, Fg * sh, cache, R0, S0, h, bp)
  # free allocation: maximise total yield over the unit multipliers (log scale; start at the global Fmsy)
  Fhi <- max(10, 20 * Fg)
  if (!is.null(min_dep) && is.null(SSB0_area)) stop("min_dep needs a model with areas")
  nll <- function(lm) { e <- eq_state_fleets(fit, Fv_of(exp(lm)), cache, R0, S0, h, bp)
    pen <- if (is.null(min_dep)) 0 else 1e3 * eg$Y * sum(pmax(0, min_dep - e$SSB_area / SSB0_area)^2)
    -e$Y + pen }
  best <- NULL
  for (st0 in list(rep(log(max(Fg, 1e-3)), nu), rep(log(max(Fg, 1e-3) / 2), nu), rep(log(max(Fg, 1e-3) * 2), nu))) {
    o <- stats::optim(st0, nll, method = "L-BFGS-B", lower = rep(log(1e-8), nu), upper = rep(log(Fhi), nu),
                      control = list(factr = 1e3, pgtol = 0))
    if (is.null(best) || o$value < best$value) best <- o
  }
  m <- exp(best$par); m[m < 1e-6] <- 0
  ef <- eq_state_fleets(fit, Fv_of(m), cache, R0, S0, h, bp)
  alloc <- data.frame(unit = ulab, multiplier = m,
                      F = vapply(seq_len(nu), function(k) sum(Fv_of(m)[unit == uid[k]]), 0),
                      F_global = vapply(seq_len(nu), function(k) sum(Fg * sh[unit == uid[k]]), 0),
                      yield = vapply(seq_len(nu), function(k) sum(ef$Y_f[unit == uid[k]]), 0),
                      yield_global = vapply(seq_len(nu), function(k) sum(eg$Y_f[unit == uid[k]]), 0),
                      fleets = vapply(seq_len(nu), function(k) paste(d$fleets[unit == uid[k]], collapse = ", "), ""))
  area <- NULL
  if (!is.null(SSB0_area)) {
    nm <- s$area$names; last <- if (!is.null(r$SSB_area)) as.numeric(r$SSB_area[s$ny, ]) else rep(NA, s$area$n)
    area <- data.frame(area = nm, rec_share = as.numeric(r$afrac %||% s$area$frac0), SSB0 = SSB0_area,
                       SSBmsy = eg$SSB_area, SSBmsy_SSB0 = eg$SSB_area / SSB0_area,
                       SSB_free = ef$SSB_area, SSB_free_SSB0 = ef$SSB_area / SSB0_area,
                       SSB_last = last, SSB_last_SSB0 = last / SSB0_area, SSB_last_SSBmsy = last / eg$SSB_area)
  }
  out <- list(global = c(Fmsy = Fg, MSY = eg$Y, SSBmsy = eg$SSB, SSBmsy_SSB0 = eg$SSB / S0),
              area = area, alloc = alloc,
              msy = c(MSY = ef$Y, SSB = ef$SSB, SSB_SSB0 = ef$SSB / S0, premium = ef$Y / eg$Y - 1),
              by = by, min_dep = min_dep)
  if (surface) {
    if (nu != 2) stop("surface = TRUE needs two allocation units")
    g <- seq(0, 1.5 * max(m, 2 * Fg), length.out = ngrid)
    Y <- outer(g, g, Vectorize(function(a, b) eq_state_fleets(fit, Fv_of(c(a, b)), cache, R0, S0, h, bp)$Y))
    out$surface <- list(m1 = g, m2 = g, yield = Y, rel = Y / ef$Y, units = ulab)
  }
  class(out) <- c("flacc_refpts_area", "list")
  out
}

#' @export
print.flacc_refpts_area <- function(x, digits = 3, ...) {
  cat("Global MSY (one multiplier on the recent fleet F pattern):\n"); print(signif(x$global, digits))
  if (!is.null(x$area)) { cat("\nBy area (SSB at the global Fmsy, at the free MSY and in the last year):\n"); print(x$area, digits = digits, row.names = FALSE) }
  cat("\nMSY with F allocated by ", x$by, if (!is.null(x$min_dep)) paste0(" (each area's SSB/SSB0 >= ", x$min_dep, ")"), ":\n", sep = ""); print(x$alloc, digits = digits, row.names = FALSE)
  cat("\n"); print(signif(x$msy, digits))
  invisible(x)
}
