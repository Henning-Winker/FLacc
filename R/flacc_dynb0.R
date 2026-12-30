# Dynamic B0: native and regulated (StockPilot concept note, Max), with recruitment windows from STARS.

#' Dynamic B0 and a matched F target from a fitted model
#'
#' Reconstructs the stock history without fishing from the fitted model, keeping its cohort dynamics, and
#' derives a biomass target and the constant F that reaches it over the same years (a historical
#' counterfactual, not an equilibrium reference point). No refit is needed.
#'
#' Recruitment productivity in year y is q_y = fitted recruitment / baseline stock-recruitment expectation at
#' the fitted SSB (it holds the deviations, bias adjustment and any R0 regime). The reconstruction sets
#' R_y = q_y x SR(SSB_y under the scenario):
#' * `rec = "native"`: q as fitted, year by year (SS3's dynamic B0, `SSB_nofishing`);
#' * `rec = "trailing"`: q regulated over a trailing window of `rec_window` years, lognormal bias-corrected
#'   mean exp(mean(log q) + var(log q) / 2), no future years used (regulated dynamic B0);
#' * `rec = "stars"`: as "trailing", but the window is the STARS regime (Rodionov 2004) of the year, from its
#'   start to the year: regimes from STARS on the main recruitment deviations (`stars_L`, `stars_p`), or
#'   given as their first years in `regimes`. Years before the main deviations keep q as fitted.
#' FLacc biology is constant over time, so the biology window of the concept note has no effect.
#'
#' B0 is the mean unfished SSB over the last `ref_years`; the target is `frac` x B0, and `Ftgt` is the
#' constant F (Fbar units of the fit, applied with each year's fitted selectivity and fleet split) for which
#' mean fished SSB / mean unfished SSB over the same years = `frac`.
#' @param fit a `flacc_fit`.
#' @param rec recruitment: "native", "trailing" or "stars".
#' @param rec_window trailing window (years) for `rec = "trailing"`.
#' @param regimes first years of recruitment regimes for `rec = "stars"` (default: estimated by STARS).
#' @param stars_L,stars_p STARS cut-off length and significance (as `ss3diags2::ss3_stars()`).
#' @param ref_years number of last years averaged for B0.
#' @param frac target fraction of B0 (0.3: B30 and F30).
#' @param find_F solve for the matched F.
#' @return list: `ts` (year, fitted SSB, unfished SSB native and regulated, q, regulated q, regime), `B0`,
#'   `Btgt`, `Ftgt`, `ref_years`, `regimes`, `check` (relative difference between the reconstruction with the
#'   fitted F and q and the fitted SSB; should be ~0), and the equilibrium SSB0 of the fit.
#' @export
flacc_dynB0 <- function(fit, rec = c("stars", "trailing", "native"), rec_window = 15, regimes = NULL,
                        stars_L = 10, stars_p = 0.1, ref_years = 3, frac = 0.3, find_F = TRUE) {
  rec <- match.arg(rec)
  r <- fit$report; s <- fit$setup; st <- fit$settings; yrs <- fit$data$years; ny <- length(yrs)
  M <- r$M_v %||% s$M_v; wt <- r$wt_v %||% s$wt_v; mat <- r$mat_v %||% s$mat_v
  N1 <- r$Nall[[1]]; Zfit <- r$Zall
  pat <- lapply(seq_len(ny), function(y) if (r$Ftot[y] > 0) (Zfit[[y]] - M) / r$Ftot[y] else Zfit[[y]] * 0)
  # baseline stock-recruitment (without regime multipliers)
  R0 <- r$R0_base %||% r$R0; S0 <- r$SSB0_base %||% r$SSB0; h <- r$h; bp <- r$bp
  sr <- if (identical(st$sr, "survival")) function(S) sr_survival(S, R0, S0, st$sr.zfrac, st$sr.beta) else if (identical(st$sr, "hockey")) {
    Sb <- bp * S0; gm2 <- ((st$hs.gamma %||% 0.1) * Sb)^2 / 4; g <- function(x) x + sqrt(Sb^2 + gm2) - sqrt((x - Sb)^2 + gm2)
    function(S) R0 * g(S) / g(S0)
  } else function(S) sr_curve(S, R0, S0, st$sr, h, list(c = st$sr.c, gamma = st$sr.gamma))
  q <- c(1, r$R[-1] / sr(r$SSB[-1]))
  # regulated recruitment productivity
  lq <- log(q); bc <- function(x) if (length(x) > 1) exp(mean(x) + 0.5 * stats::var(x)) else exp(x)
  main <- s$rec_on
  reg <- rep(NA_integer_, ny)
  qreg <- switch(rec,
    native = q,
    trailing = vapply(seq_len(ny), function(y) bc(lq[max(1, y - rec_window + 1):y]), 0),
    stars = {
      if (is.null(regimes)) {
        if (!requireNamespace("ss3diags2", quietly = TRUE)) stop("rec = 'stars' needs ss3diags2, or give regimes")
        d <- data.frame(year = yrs[main], value = fit$par$rdev[main])
        regimes <- ss3diags2::ss3_stars(d, L = stars_L, p = stars_p, nsim = 0, ndraws = 0)$regimes$start
      }
      regimes <- sort(unique(c(min(yrs[main]), regimes)))
      reg[main] <- findInterval(yrs[main], regimes)
      vapply(seq_len(ny), function(y) if (!main[y]) q[y] else {
        w <- which(main & reg == reg[y] & seq_len(ny) <= y); bc(lq[w]) }, 0)
    })
  # projection with recruitment multipliers qq and fishing Fc (NULL: as fitted)
  run <- function(qq, Fc = 0, fitted_F = FALSE) {
    N <- N1; ssb <- numeric(ny)
    for (y in seq_len(ny)) {
      if (y > 1) { S <- sum(N * wt * mat); N[s$age0] <- qq[y] * sr(S) * s$wb }
      ssb[y] <- sum(N * wt * mat)
      Z <- if (fitted_F) Zfit[[y]] else M + Fc * pat[[y]]
      surv <- N * exp(-Z); nxt <- surv[s$src]; nxt[s$plus_pos] <- nxt[s$plus_pos] + surv[s$plus_pos]; N <- sc_apply(nxt, s$sc)
    }
    ssb
  }
  check <- max(abs(run(q, fitted_F = TRUE) / r$SSB - 1))
  ss_nat <- run(q); ss_reg <- run(qreg)
  iy <- (ny - ref_years + 1):ny
  B0 <- mean(ss_reg[iy]); Btgt <- frac * B0
  Ftgt <- NA_real_
  if (find_F) {
    fn <- function(Fc) mean(run(qreg, Fc)[iy]) / B0 - frac
    hi <- 1; while (fn(hi) > 0 && hi < 50) hi <- hi * 2
    Ftgt <- if (fn(hi) < 0) stats::uniroot(fn, c(0, hi), tol = 1e-8)$root else NA_real_
  }
  list(ts = data.frame(year = yrs, SSB = r$SSB, SSB0_native = ss_nat, SSB0_dyn = ss_reg, q = q, q_reg = qreg, regime = reg),
       rec = rec, B0 = B0, Btgt = Btgt, Ftgt = Ftgt, frac = frac, ref_years = yrs[iy], spin_years = flacc_spinup_years(fit),
       regimes = if (rec == "stars") regimes else NULL, rec_window = if (rec == "trailing") rec_window else NULL,
       B0_native = mean(ss_nat[iy]), SSB0_eq = r$SSB0, check = check)
}

#' @rdname flacc_dynB0
#' @param x output of `flacc_dynB0()`, or a named list of them.
#' @param spinup show the spin-up years before the first data year (default `FALSE`).
#' @export
plot_dynB0_flacc <- function(x, spinup = FALSE) {
  if (!is.null(x$ts)) x <- list(x)
  if (!spinup) x <- lapply(x, function(o) { o$ts <- o$ts[!o$ts$year %in% o$spin_years, ]; o })
  if (is.null(names(x))) names(x) <- vapply(x, `[[`, "", "rec")
  d <- do.call(rbind, lapply(names(x), function(n) { o <- x[[n]]$ts
    rbind(data.frame(year = o$year, SSB = o$SSB0_dyn, series = n), if (n == names(x)[1])
      rbind(data.frame(year = o$year, SSB = o$SSB0_native, series = "native dynamic B0"),
            data.frame(year = o$year, SSB = o$SSB, series = "fitted SSB"))) }))
  d$series <- factor(d$series, levels = unique(d$series))
  tg <- do.call(rbind, lapply(names(x), function(n) data.frame(series = n, B0 = x[[n]]$B0, Btgt = x[[n]]$Btgt)))
  tg$series <- factor(tg$series, levels = levels(d$series))
  ggplot2::ggplot(d, ggplot2::aes(year, SSB, colour = series)) + ggplot2::geom_line(linewidth = 0.7) +
    ggplot2::geom_hline(data = tg, ggplot2::aes(yintercept = Btgt, colour = series), linetype = 2) +
    ggplot2::labs(x = NULL, y = "SSB", colour = NULL, caption = "dashed: target (frac x B0, mean of the last reference years)") +
    ggplot2::theme_bw() + ggplot2::theme(legend.position = "bottom")
}
