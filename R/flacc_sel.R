# Selectivity at length: the five FLicc functions, with FLicc's names, parameters and internal
# parameterisation (packed vector `Sm`, logs relative to Linf; FLicc src/FLicc.cpp calc_sel()).

#' FLicc selectivity functions
#'
#' Names, number of parameters and parameter names (length scale) of the selectivity functions:
#' the five shared with FLicc and two reduced forms of Stock Synthesis' six-parameter double normal
#' (size pattern 24) as it is commonly configured, with the plateau switched off (`top` fixed at
#' a large negative logit) and the start and end of the curve not rescaled (`-999`):
#'
#' * `hnormal` (mode, lsd): ascending half-normal, flat at 1 above the mode. Pattern 24 with the
#'   descending width fixed very large (e.g. `descend_se` = 20), an asymptotic curve with a
#'   Gaussian rather than logistic ascending limb.
#' * `dsnormalf` (mode, lsd, rsd, final): `dsnormal` whose descending limb is rescaled to reach
#'   `final` (0-1) at the largest length, as SS3 does when the `end` parameter is used
#'   (`final` = 1 / (1 + exp(-end))); a dome with a non-zero right tail.
#'
#' `dsnormal` itself is pattern 24 with `top` fixed low and `start`, `end` = -999 (SS3's
#' `ascend_se` and `descend_se` are log(2 sd^2)).
#' @export
sel_functions <- function() {
  data.frame(
    sel_fun = c("logistic", "dsnormal", "normal", "binormal", "bidsnormal", "hnormal", "dsnormalf"),
    npar = c(2L, 3L, 2L, 5L, 6L, 2L, 4L),
    pars = c("SL50, SL95", "mode, lsd, rsd", "mode, sd", "mode1, sd1, mode2, sd2, h",
             "mode1, sd1, mode2, lsd2, rsd2, h", "mode, lsd", "mode, lsd, rsd, final"),
    stringsAsFactors = FALSE)
}

sel_npar <- function(sel_fun) {
  n <- c(logistic = 2L, dsnormal = 3L, normal = 2L, binormal = 5L, bidsnormal = 6L, hnormal = 2L, dsnormalf = 4L)[sel_fun]
  if (anyNA(n)) stop("unknown sel_fun: ", paste(sel_fun[is.na(n)], collapse = ", "),
                     "; use logistic, dsnormal, normal, binormal, bidsnormal, hnormal or dsnormalf")
  unname(n)
}

# AD-safe step 1(x > 0); eps in length units. Exact away from a band of a few eps around x = 0.
ad_step <- function(x, eps = 1e-3) 0.5 * (1 + tanh(x / (2 * eps)))   # tanh: no overflow far from 0

# AD-safe maximum of a vector with values in (0, ub]: log-sum-exp with sharpness k, shifted by the
# upper bound ub so that no exp() overflows. Overestimates the maximum by at most log(n) / k.
ad_max <- function(s, ub, k = 1000) ub + log(sum(exp(k * (s - ub)))) / k

#' Selectivity at length from FLicc's packed parameters
#'
#' Evaluates one selectivity function from its internal (packed) parameters, as FLicc's
#' `calc_sel()`: logs of lengths relative to `Linf` (and log `h` for the two-mode functions).
#' Works on numbers and on RTMB AD types.
#'
#' @param L lengths (bin mid-points).
#' @param sel_fun one of `sel_functions()$sel_fun`.
#' @param p packed parameter vector of that function.
#' @param Linf length used to scale the parameters.
#' @return selectivity at `L`.
#' @export
sel_packed <- function(L, sel_fun, p, Linf) {
  switch(sel_fun,
    logistic = {
      SL50 <- exp(p[1]) * Linf; dSL <- exp(p[2]) * Linf
      1 / (1 + exp(-log(19) * (L - SL50) / dSL))
    },
    dsnormal = {
      mode <- exp(p[1]) * Linf; lsd <- exp(p[2]) * Linf; rsd <- exp(p[3]) * Linf
      d <- L - mode; s <- lsd + (rsd - lsd) * ad_step(d)
      exp(-(d * d) / (2 * s * s))
    },
    normal = {
      mode <- exp(p[1]) * Linf; sd <- exp(p[2]) * Linf
      d <- L - mode
      exp(-(d * d) / (2 * sd * sd))
    },
    binormal = {
      m1 <- exp(p[1]) * Linf; s1 <- exp(p[2]) * Linf; m2 <- m1 + exp(p[3]) * Linf
      s2 <- exp(p[4]) * Linf; h <- exp(p[5])
      s <- exp(-(L - m1)^2 / (2 * s1 * s1)) + h * exp(-(L - m2)^2 / (2 * s2 * s2))
      s / ad_max(s, 1 + h)
    },
    bidsnormal = {
      m1 <- exp(p[1]) * Linf; s1 <- exp(p[2]) * Linf; m2 <- m1 + exp(p[3]) * Linf
      lsd2 <- exp(p[4]) * Linf; rsd2 <- exp(p[5]) * Linf; h <- exp(p[6])
      d2 <- L - m2; sd2 <- lsd2 + (rsd2 - lsd2) * ad_step(d2)
      s <- exp(-(L - m1)^2 / (2 * s1 * s1)) + h * exp(-(d2 * d2) / (2 * sd2 * sd2))
      s / ad_max(s, 1 + h)
    },
    hnormal = {
      mode <- exp(p[1]) * Linf; lsd <- exp(p[2]) * Linf
      d <- L - mode; a <- exp(-(d * d) / (2 * lsd * lsd))
      a + (1 - a) * ad_step(d)
    },
    dsnormalf = {
      mode <- exp(p[1]) * Linf; lsd <- exp(p[2]) * Linf; rsd <- exp(p[3]) * Linf
      fin <- 1 / (1 + exp(-p[4])); Lmax <- max(L)
      d <- L - mode; a <- exp(-(d * d) / (2 * lsd * lsd))
      dm <- Lmax - mode
      b <- 1 + (fin - 1) * (exp(-(d * d) / (2 * rsd * rsd)) - 1) / (exp(-(dm * dm) / (2 * rsd * rsd)) - 1)
      a + (b - a) * ad_step(d)
    },
    stop("unknown sel_fun ", sel_fun))
}

#' Selectivity at length on the length scale (as FLicc `sel_curve_flicc()`)
#'
#' @param L lengths.
#' @param sel_fun selectivity function.
#' @param pars named list or vector on the length scale: `SL50`, `SL95` (logistic); `mode`,
#'   `lsd`, `rsd` (dsnormal); `mode`, `sd` (normal); `mode1`, `sd1`, `mode2`, `sd2`, `h`
#'   (binormal); `mode1`, `sd1`, `mode2`, `lsd2`, `rsd2`, `h` (bidsnormal).
#' @return selectivity (maximum 1 for domes over `L`, asymptote 1 for logistic).
#' @export
sel_flacc <- function(L, sel_fun, pars) {
  p <- as.list(pars)
  switch(sel_fun,
    logistic = 1 / (1 + exp(-log(19) * (L - p$SL50) / (p$SL95 - p$SL50))),
    dsnormal = { d <- L - p$mode; exp(-d^2 / (2 * ifelse(L < p$mode, p$lsd, p$rsd)^2)) },
    normal = exp(-(L - p$mode)^2 / (2 * p$sd^2)),
    binormal = { s <- exp(-(L - p$mode1)^2 / (2 * p$sd1^2)) + p$h * exp(-(L - p$mode2)^2 / (2 * p$sd2^2))
                 s / max(s) },
    hnormal = { d <- L - p$mode; ifelse(d < 0, exp(-d^2 / (2 * p$lsd^2)), 1) },
    dsnormalf = { d <- L - p$mode; dm <- max(L) - p$mode
                  ifelse(d < 0, exp(-d^2 / (2 * p$lsd^2)),
                         1 + (p$final - 1) * (exp(-d^2 / (2 * p$rsd^2)) - 1) / (exp(-dm^2 / (2 * p$rsd^2)) - 1)) },
    bidsnormal = { d2 <- L - p$mode2
                   s <- exp(-(L - p$mode1)^2 / (2 * p$sd1^2)) +
                     p$h * exp(-d2^2 / (2 * ifelse(L < p$mode2, p$lsd2, p$rsd2)^2))
                   s / max(s) },
    stop("unknown sel_fun ", sel_fun))
}

#' Pack selectivity parameters (length scale) into FLicc's internal vector
#'
#' @param sel_fun selectivity function.
#' @param pars named list on the length scale (see [sel_flacc()]).
#' @param Linf scaling length.
#' @return numeric packed vector.
#' @export
sel_pack <- function(sel_fun, pars, Linf) {
  p <- as.list(pars)
  switch(sel_fun,
    logistic = log(c(p$SL50, p$SL95 - p$SL50) / Linf),
    dsnormal = log(c(p$mode, p$lsd, p$rsd) / Linf),
    normal = log(c(p$mode, p$sd) / Linf),
    binormal = c(log(c(p$mode1, p$sd1, p$mode2 - p$mode1, p$sd2) / Linf), log(p$h)),
    bidsnormal = c(log(c(p$mode1, p$sd1, p$mode2 - p$mode1, p$lsd2, p$rsd2) / Linf), log(p$h)),
    hnormal = log(c(p$mode, p$lsd) / Linf),
    dsnormalf = c(log(c(p$mode, p$lsd, p$rsd) / Linf), stats::qlogis(min(max(p$final, 1e-6), 1 - 1e-6))),
    stop("unknown sel_fun ", sel_fun))
}

#' Unpack FLicc's internal selectivity vector to the length scale
#' @inheritParams sel_pack
#' @param p packed vector.
#' @export
sel_unpack <- function(sel_fun, p, Linf) {
  e <- exp(p)
  switch(sel_fun,
    logistic = list(SL50 = e[1] * Linf, SL95 = (e[1] + e[2]) * Linf),
    dsnormal = list(mode = e[1] * Linf, lsd = e[2] * Linf, rsd = e[3] * Linf),
    normal = list(mode = e[1] * Linf, sd = e[2] * Linf),
    binormal = list(mode1 = e[1] * Linf, sd1 = e[2] * Linf, mode2 = (e[1] + e[3]) * Linf,
                    sd2 = e[4] * Linf, h = e[5]),
    bidsnormal = list(mode1 = e[1] * Linf, sd1 = e[2] * Linf, mode2 = (e[1] + e[3]) * Linf,
                      lsd2 = e[4] * Linf, rsd2 = e[5] * Linf, h = e[6]),
    hnormal = list(mode = e[1] * Linf, lsd = e[2] * Linf),
    dsnormalf = list(mode = e[1] * Linf, lsd = e[2] * Linf, rsd = e[3] * Linf, final = stats::plogis(p[4])),
    stop("unknown sel_fun ", sel_fun))
}

# Start values as FLicc init_tmb_flicc(): mode of the observed length composition, relative SDs 0.1
sel_start <- function(sel_fun, mode_rel) {
  mode_rel <- max(mode_rel, 1e-4)
  switch(sel_fun,
    logistic = log(c(mode_rel, 0.1)),
    dsnormal = log(c(mode_rel, 0.1, 0.1)),
    normal = log(c(mode_rel, 0.1)),
    binormal = c(log(c(0.8 * mode_rel, 0.08, 0.3, 0.1)), log(0.5)),
    bidsnormal = c(log(c(0.8 * mode_rel, 0.08, 0.3, 0.1, 0.3)), log(0.5)),
    hnormal = log(c(mode_rel, 0.1)),
    dsnormalf = c(log(c(mode_rel, 0.1, 0.2)), stats::qlogis(0.2)))
}
