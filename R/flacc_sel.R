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
#' * `jabba5` (SL50, SL95, SLdesc, CVdesc, Smin): the JABBA-Select five-parameter selectivity
#'   (JABBA3 `jb3_sel5()`): logistic ascending limb (`SL50`, `SL95`), multiplied above `SLdesc` by a
#'   normal descending limb with SD = `SLdesc` x `CVdesc` that declines from 1 towards the floor
#'   `Smin`. `Smin` = 1 (or a large `SLdesc`) gives the logistic. Each parameter has a direct
#'   meaning, so the dome can be anchored by fixing `SLdesc`, `CVdesc` or `Smin`, or by priors
#'   (`flacc_settings(sel_prior = )`). The multiplicative join keeps the curve continuous at
#'   `SLdesc`; it equals `jb3_sel5()` where the logistic is near 1 at `SLdesc`.
#'
#' `dsnormal` itself is pattern 24 with `top` fixed low and `start`, `end` = -999 (SS3's
#' `ascend_se` and `descend_se` are log(2 sd^2)).
#'
#' **Selectivity at age** (applied to the age of each model row, not through the length keys):
#'
#' * FLicc forms at age, the same functions and parameters as at length with ages instead of lengths (packed
#'   relative to the oldest age): `logistic_age` (SL50, SL95: ages at 50 and 95%), `dsnormal_age` (mode, lsd,
#'   rsd), `bidsnormal_age` (mode1, sd1, mode2, lsd2, rsd2, h).
#'
#' **Stock Synthesis forms** in SS3's own parameters and units (so SS3 values, fixed parameters, bounds and parameter
#' deviations carry over directly; packed = SS3 values):
#'
#' * `ss3_logistic` (inflection, width95): size pattern 1, 1 / (1 + exp(-log(19) (L - inflection) / width95));
#'   `ss3_logistic_age`: the same at age (age pattern 12).
#' * `ss3_dnormal` (peak, top, ascend_se, descend_se, start, end): size pattern 24, the double normal with joiners
#'   (r4ss `doubleNorm24.fn()`), at the lower length-bin limits as SS3 reports it (`sizeselex`); `ss3_dnormal_age`: the
#'   same on ages 0, 1, ... (age pattern 20).
#'   `start`, `end` are logits of the selectivity at the first and last bin; -999 (or less) switches the rescaling
#'   off, as in SS3.
#' * `ss3_rw_age` (P1, ..., one per age 0:tmax): age pattern 17, the random walk over ages. The log selectivity is the
#'   cumulative sum of the parameters (each the change from the previous age), scaled to a maximum of 1; -999 keeps the
#'   previous age's value, and -1000 sets the selectivity at that age to zero (any age, as in SS3).
#' * `ss3_explogistic` / `ss3_explogistic_age` (asc_rate, peak_frac, desc_rate): size 25 / age 26, exponential
#'   logistic.
#' * `ss3_dlogistic` / `ss3_dlogistic_age` (asc_infl, asc_slope, desc_infl, desc_slope, first, offset): size 9 / age
#'   19, simple double logistic; `first` (a length or age here) and `offset` (0/1) are fixed specifications.
#' * `ss3_dnormal_plateau` (peak1, peak2, ascend_se, descend_se): size 22, double normal with a plateau (CASAL).
#' * `ss3_range` / `ss3_range_age` (first, last): size or age 11, selectivity 1 from `first` to `last` (lengths or
#'   ages), near 0 elsewhere; fixed.
#' * `ss3_revise_age` (P1, ..., one per age): age 14, 1 / (1 + exp(-(p + 9 - max(p)))).
#' @export
sel_functions <- function() {
  data.frame(
    sel_fun = c("logistic", "dsnormal", "normal", "binormal", "bidsnormal", "hnormal", "dsnormalf", "jabba5",
                "logistic_age", "dsnormal_age", "bidsnormal_age",
                "ss3_logistic", "ss3_dnormal", "ss3_logistic_age", "ss3_dnormal_age", "ss3_rw_age",
                "ss3_explogistic", "ss3_explogistic_age", "ss3_dlogistic", "ss3_dlogistic_age", "ss3_dnormal_plateau",
                "ss3_range", "ss3_range_age", "ss3_revise_age"),
    npar = c(2L, 3L, 2L, 5L, 6L, 2L, 4L, 5L, 2L, 3L, 6L, 2L, 6L, 2L, 6L, NA, 3L, 3L, 6L, 6L, 4L, 2L, 2L, NA),
    pars = c("SL50, SL95", "mode, lsd, rsd", "mode, sd", "mode1, sd1, mode2, sd2, h",
             "mode1, sd1, mode2, lsd2, rsd2, h", "mode, lsd", "mode, lsd, rsd, final",
             "SL50, SL95, SLdesc, CVdesc, Smin", "SL50, SL95", "mode, lsd, rsd", "mode1, sd1, mode2, lsd2, rsd2, h",
             "inflection, width95", "peak, top, ascend_se, descend_se, start, end",
             "inflection, width95", "peak, top, ascend_se, descend_se, start, end", "P1, ..., one per age",
             "asc_rate, peak_frac, desc_rate", "asc_rate, peak_frac, desc_rate",
             "asc_infl, asc_slope, desc_infl, desc_slope, first, offset", "asc_infl, asc_slope, desc_infl, desc_slope, first, offset",
             "peak1, peak2, ascend_se, descend_se", "first, last", "first, last", "P1, ..., one per age"),
    scale = c(rep("length", 8), rep("age", 3), "length", "length", "age", "age", "age",
              "length", "age", "length", "age", "length", "length", "age", "age"),
    stringsAsFactors = FALSE)
}

# selectivity at age? (FLicc forms at age and SS3 age patterns)
sel_is_age <- function(sel_fun) grepl("_age$", sel_fun)
# Stock Synthesis forms (packed = SS3 parameter values)
sel_is_ss3 <- function(sel_fun) grepl("^ss3_", sel_fun)
# FLicc form evaluated on another axis (the age versions): its length form
sel_base <- function(sel_fun) if (!sel_is_ss3(sel_fun)) sub("_age$", "", sel_fun) else sel_fun
sel_ss3_names <- list(ss3_logistic = c("inflection", "width95"), ss3_dnormal = c("peak", "top", "ascend_se", "descend_se", "start", "end"))
sel_ss3_names$ss3_logistic_age <- sel_ss3_names$ss3_logistic; sel_ss3_names$ss3_dnormal_age <- sel_ss3_names$ss3_dnormal
sel_ss3_names$ss3_explogistic <- sel_ss3_names$ss3_explogistic_age <- c("asc_rate", "peak_frac", "desc_rate")
sel_ss3_names$ss3_dlogistic <- sel_ss3_names$ss3_dlogistic_age <- c("asc_infl", "asc_slope", "desc_infl", "desc_slope", "first", "offset")
sel_ss3_names$ss3_dnormal_plateau <- c("peak1", "peak2", "ascend_se", "descend_se")
sel_ss3_names$ss3_range <- sel_ss3_names$ss3_range_age <- c("first", "last")
# per-age forms (one parameter per age)
sel_per_age <- function(sel_fun) unlist(sel_fun) %in% c("ss3_rw_age", "ss3_revise_age")
# parameter names of a form (ss3_rw_age: one per age, P1, P2, ...)
sel_par_names <- function(sel_fun, n = NULL) if (sel_per_age(sel_fun)) paste0("P", seq_len(n)) else sel_ss3_names[[sel_fun]]

# SS3 size 25 / age 26, exponential logistic (Thompson 1994): peak = min(x) + p2 (max(x) - min(x)),
# S = exp(p3 p1 (peak - x)) / (1 - p3 (1 - exp(p1 (peak - x))))
ss3_explogistic <- function(x, p) {
  pk <- x[1] + p[2] * (x[length(x)] - x[1]); d <- pk - x
  exp(p[3] * p[1] * d) / (1 - p[3] * (1 - exp(p[1] * d)))
}
# SS3 size 9 / age 19, simple double logistic: 0 below `first` (p5, a length or age here), the product of an ascending
# and a descending logistic (descending inflection an offset from the ascending one when p6 = 1), rescaled to max 1
ss3_dlogistic <- function(x, p) {
  di <- p[3] + p[6] * p[1]                                   # p6 = 0: p3 itself; 1: p3 offset from p1
  sl <- 1 / (1 + exp(-p[2] * (x - p[1]))) * (1 - 1 / (1 + exp(-p[4] * (x - di))))
  sl <- (sl * ad_step(x - p[5] + 0.5, 1e-3) + 1e-6)          # selected from `first` on (inclusive)
  sl / exp(ad_max(log(sl), 0))
}
# SS3 size 22, double normal with a plateau (CASAL): 1 between peak1 and peak2 (peak2 a logistic fraction of the way
# from peak1 to 0.99 of the last length), ln(variance) on each side
ss3_dnormal_plateau <- function(x, p) {
  pk1 <- p[1]; pk2 <- pk1 + (0.99 * x[length(x)] - pk1) / (1 + exp(-p[2]))
  t1 <- x - pk1; t2 <- x - pk2
  join1 <- 1 / (1 + exp(-(20 / (1 + abs(t1))) * t1)); join2 <- 1 / (1 + exp(-(20 / (1 + abs(t2))) * t2))   # SS3's joiners
  exp(-t1^2 / exp(p[3])) * (1 - join1) + join1 * (1 - join2 + exp(-t2^2 / exp(p[4])) * join2)
}
# SS3 pattern 11: selectivity 1 from `first` to `last` (lengths or ages here), near 0 elsewhere
ss3_range <- function(x, p) 1e-10 + (1 - 1e-10) * ad_step(x - p[1] + 0.5, 1e-3) * ad_step(p[2] - x + 0.5, 1e-3)   # inclusive
# SS3 age pattern 14 (revise age): S_a = 1 / (1 + exp(-(p_a + 9 - max(p))))
ss3_revise <- function(x, p) {
  if (length(x) != length(p)) stop("ss3_revise_age: one parameter per age")
  m <- ad_max(p, 20)
  1 / (1 + exp(-(p + 9 - m)))
}

# SS3 age pattern 17, random walk over ages: log selectivity = cumulative sum of the parameters, max 1; -999 = no
# change from the previous age, -1000 = zero at that age. AD-safe (smooth switches and maximum).
ss3_rw <- function(x, p) {
  n <- length(p)
  if (length(x) != n) stop("ss3_rw_age: one parameter per age (", length(x), " ages, ", n, " parameters)")
  u <- ad_step(-(p + 998.5))            # 1 for -999 or less: no change
  z <- ad_step(-(p + 999.5))            # 1 for -1000: selectivity zero at that age (SS3: any age)
  l <- p * 0; acc <- 0
  for (i in seq_len(n)) { acc <- acc + p[i] * (1 - u[i]); l[i] <- acc }
  l <- l - 1000 * z                     # zeroed ages do not count in the maximum
  # smooth maximum of l (log-sum-exp in passes of increasing sharpness, none over- or underflows)
  m <- l[n]; for (k in c(1, 20, 1000, 1e4)) m <- m + log(sum(exp(k * (l - m)))) / k
  s <- exp(l - m)
  s * (1 - z)
}

# SS3 double normal with joiners (size pattern 24 / age pattern 20), as r4ss doubleNorm24.fn(); x the length-bin
# midpoints (as SS3 evaluates and reports size selectivity, sizeselex) or ages, first = x[1], last = x[n]; AD-safe (abs, exp; the -999 switches of start / end by a smooth step).
ss3_dnormal <- function(x, p) {
  peak <- p[1]; upsel <- exp(p[3]); dnsel <- exp(p[4])
  bw <- stats::median(diff(x)); xl <- x[length(x)]   # SS3: the regular bin width (a wider first bin does not count)
  peak2 <- peak + bw + (0.99 * xl - peak - bw) / (1 + exp(-p[2]))
  point1 <- 1 / (1 + exp(-p[5])); point2 <- 1 / (1 + exp(-p[6]))
  t1min <- exp(-(x[1] - peak)^2 / upsel); t2min <- exp(-(xl - peak2)^2 / dnsel)
  t1 <- x - peak; t2 <- x - peak2
  join1 <- 1 / (1 + exp(-(20 / (1 + abs(t1))) * t1)); join2 <- 1 / (1 + exp(-(20 / (1 + abs(t2))) * t2))
  u1 <- ad_step(p[5] + 998.5); u2 <- ad_step(p[6] + 998.5)      # 0 for start / end <= -999 (no rescaling)
  asc <- u1 * (point1 + (1 - point1) * (exp(-t1^2 / upsel) - t1min) / (1 - t1min)) + (1 - u1) * exp(-t1^2 / upsel)
  dsc <- u2 * (1 + (point2 - 1) * (exp(-t2^2 / dnsel) - 1) / (t2min - 1)) + (1 - u2) * exp(-t2^2 / dnsel)
  asc * (1 - join1) + join1 * (1 - join2 + dsc * join2)
}

sel_npar <- function(sel_fun, nage = NULL) {
  tb <- sel_functions(); n <- tb$npar[match(sel_fun, tb$sel_fun)]
  rw <- sel_per_age(sel_fun)
  if (any(rw)) { if (is.null(nage)) stop("ss3_rw_age / ss3_revise_age: the number of ages is needed"); n[rw] <- nage }
  if (anyNA(n)) stop("unknown sel_fun: ", paste(sel_fun[is.na(n)], collapse = ", "), "; use one of ", paste(tb$sel_fun, collapse = ", "))
  unname(n)
}

# AD-safe step 1(x > 0); eps in length units. Exact away from a band of a few eps around x = 0.
ad_step <- function(x, eps = 1e-3) 0.5 * (1 + tanh(x / (2 * eps)))   # tanh: no overflow far from 0

# AD-safe maximum of a vector with values in (0, ub]: log-sum-exp with sharpness k, shifted by the
# upper bound ub so that no exp() overflows. Overestimates the maximum by at most log(n) / k.
# Two passes: a coarse log-sum-exp (sharpness 20) from ub gives c >= max(s) within log(n) / 20, then the sharp one from c,
# so neither overflows nor underflows when every s is well below ub (e.g. few ages, peaks between them).
ad_max <- function(s, ub, k = 1000) {
  c <- ub + log(sum(exp(20 * (s - ub)))) / 20
  c + log(sum(exp(k * (s - c)))) / k
}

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
  if (sel_fun %in% c("logistic_age", "dsnormal_age", "bidsnormal_age")) return(sel_packed(L, sel_base(sel_fun), p, Linf))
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
    jabba5 = {
      SL50 <- exp(p[1]) * Linf; dSL <- exp(p[2]) * Linf; SLd <- exp(p[3]) * Linf
      sdd <- SLd * exp(p[4]); smin <- 1 / (1 + exp(-p[5]))
      up <- 1 / (1 + exp(-log(19) * (L - SL50) / dSL))
      d <- L - SLd; dn <- smin + (1 - smin) * exp(-(d * d) / (2 * sdd * sdd))
      up * (1 + (dn - 1) * ad_step(d))
    },
    ss3_logistic = , ss3_logistic_age = 1 / (1 + exp(-log(19) * (L - p[1]) / p[2])),
    ss3_dnormal = , ss3_dnormal_age = ss3_dnormal(L, p),
    ss3_rw_age = ss3_rw(L, p),
    ss3_explogistic = , ss3_explogistic_age = ss3_explogistic(L, p),
    ss3_dlogistic = , ss3_dlogistic_age = ss3_dlogistic(L, p),
    ss3_dnormal_plateau = ss3_dnormal_plateau(L, p),
    ss3_range = , ss3_range_age = ss3_range(L, p),
    ss3_revise_age = ss3_revise(L, p),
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
  if (sel_fun %in% c("logistic_age", "dsnormal_age", "bidsnormal_age")) return(sel_flacc(L, sel_base(sel_fun), pars))
  p <- as.list(pars)
  switch(sel_fun,
    logistic = 1 / (1 + exp(-log(19) * (L - p$SL50) / (p$SL95 - p$SL50))),
    dsnormal = { d <- L - p$mode; exp(-d^2 / (2 * ifelse(L < p$mode, p$lsd, p$rsd)^2)) },
    normal = exp(-(L - p$mode)^2 / (2 * p$sd^2)),
    binormal = { s <- exp(-(L - p$mode1)^2 / (2 * p$sd1^2)) + p$h * exp(-(L - p$mode2)^2 / (2 * p$sd2^2))
                 s / max(s) },
    hnormal = { d <- L - p$mode; ifelse(d < 0, exp(-d^2 / (2 * p$lsd^2)), 1) },
    jabba5 = { up <- 1 / (1 + exp(-log(19) * (L - p$SL50) / (p$SL95 - p$SL50)))
               up * ifelse(L > p$SLdesc, p$Smin + (1 - p$Smin) * exp(-(L - p$SLdesc)^2 / (2 * (p$SLdesc * p$CVdesc)^2)), 1) },
    dsnormalf = { d <- L - p$mode; dm <- max(L) - p$mode
                  ifelse(d < 0, exp(-d^2 / (2 * p$lsd^2)),
                         1 + (p$final - 1) * (exp(-d^2 / (2 * p$rsd^2)) - 1) / (exp(-dm^2 / (2 * p$rsd^2)) - 1)) },
    bidsnormal = { d2 <- L - p$mode2
                   s <- exp(-(L - p$mode1)^2 / (2 * p$sd1^2)) +
                     p$h * exp(-d2^2 / (2 * ifelse(L < p$mode2, p$lsd2, p$rsd2)^2))
                   s / max(s) },
    ss3_logistic = , ss3_logistic_age = 1 / (1 + exp(-log(19) * (L - p$inflection) / p$width95)),
    ss3_dnormal = , ss3_dnormal_age = ss3_dnormal(L, unlist(p[sel_ss3_names$ss3_dnormal])),
    ss3_rw_age = ss3_rw(L, as.numeric(unlist(p))),
    ss3_revise_age = ss3_revise(L, as.numeric(unlist(p))),
    ss3_explogistic = , ss3_explogistic_age = , ss3_dlogistic = , ss3_dlogistic_age = , ss3_dnormal_plateau = ,
    ss3_range = , ss3_range_age = sel_packed(L, sel_fun, as.numeric(unlist(p[sel_ss3_names[[sel_fun]]])), 1),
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
  if (sel_fun %in% c("logistic_age", "dsnormal_age", "bidsnormal_age")) return(sel_pack(sel_base(sel_fun), pars, Linf))
  p <- as.list(pars)
  switch(sel_fun,
    logistic = log(c(p$SL50, p$SL95 - p$SL50) / Linf),
    dsnormal = log(c(p$mode, p$lsd, p$rsd) / Linf),
    normal = log(c(p$mode, p$sd) / Linf),
    binormal = c(log(c(p$mode1, p$sd1, p$mode2 - p$mode1, p$sd2) / Linf), log(p$h)),
    bidsnormal = c(log(c(p$mode1, p$sd1, p$mode2 - p$mode1, p$lsd2, p$rsd2) / Linf), log(p$h)),
    hnormal = log(c(p$mode, p$lsd) / Linf),
    dsnormalf = c(log(c(p$mode, p$lsd, p$rsd) / Linf), stats::qlogis(min(max(p$final, 1e-6), 1 - 1e-6))),
    jabba5 = c(log(c(p$SL50, p$SL95 - p$SL50, p$SLdesc) / Linf), log(p$CVdesc), stats::qlogis(min(max(p$Smin, 1e-6), 1 - 1e-6))),
    ss3_logistic = , ss3_dnormal = , ss3_logistic_age = , ss3_dnormal_age = , ss3_explogistic = , ss3_explogistic_age = ,
    ss3_dlogistic = , ss3_dlogistic_age = , ss3_dnormal_plateau = , ss3_range = , ss3_range_age = as.numeric(unlist(p[sel_ss3_names[[sel_fun]]])),
    ss3_rw_age = , ss3_revise_age = as.numeric(unlist(p)),
    stop("unknown sel_fun ", sel_fun))
}

#' Unpack FLicc's internal selectivity vector to the length scale
#' @inheritParams sel_pack
#' @param p packed vector.
#' @export
sel_unpack <- function(sel_fun, p, Linf) {
  if (sel_fun %in% c("logistic_age", "dsnormal_age", "bidsnormal_age")) return(sel_unpack(sel_base(sel_fun), p, Linf))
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
    jabba5 = list(SL50 = e[1] * Linf, SL95 = (e[1] + e[2]) * Linf, SLdesc = e[3] * Linf, CVdesc = e[4], Smin = stats::plogis(p[5])),
    ss3_logistic = , ss3_dnormal = , ss3_logistic_age = , ss3_dnormal_age = , ss3_explogistic = , ss3_explogistic_age = ,
    ss3_dlogistic = , ss3_dlogistic_age = , ss3_dnormal_plateau = , ss3_range = , ss3_range_age = as.list(stats::setNames(as.numeric(p), sel_ss3_names[[sel_fun]])),
    ss3_rw_age = , ss3_revise_age = as.list(stats::setNames(as.numeric(p), sel_par_names(sel_fun, length(p)))),
    stop("unknown sel_fun ", sel_fun))
}

# Start values as FLicc init_tmb_flicc(): mode of the observed length composition, relative SDs 0.1
sel_start <- function(sel_fun, mode_rel, mode_abs = NULL, nage = NULL) {
  if (sel_fun %in% c("logistic_age", "dsnormal_age", "bidsnormal_age")) return(sel_start(sel_base(sel_fun), mode_rel))
  mode_rel <- max(mode_rel, 1e-4); ma <- mode_abs %||% 2
  switch(sel_fun,
    logistic = log(c(mode_rel, 0.1)),
    dsnormal = log(c(mode_rel, 0.1, 0.1)),
    normal = log(c(mode_rel, 0.1)),
    binormal = c(log(c(0.8 * mode_rel, 0.08, 0.3, 0.1)), log(0.5)),
    bidsnormal = c(log(c(0.8 * mode_rel, 0.08, 0.3, 0.1, 0.3)), log(0.5)),
    hnormal = log(c(mode_rel, 0.1)),
    dsnormalf = c(log(c(mode_rel, 0.1, 0.2)), stats::qlogis(0.2)),
    jabba5 = c(log(c(0.8 * mode_rel, 0.1, 1.3 * mode_rel)), log(0.2), stats::qlogis(0.3)),
    # SS3 forms: from the modal length or age (mode_abs)
    ss3_logistic = c(ma, 0.3 * ma), ss3_logistic_age = c(ma, 1),
    ss3_dnormal = c(ma, -5, log(2 * (0.2 * ma)^2), log(2 * (0.4 * ma)^2), -999, -999),
    ss3_dnormal_age = c(ma, -5, 0, 3, -5, -5),
    # random walk: zero at age 0, rising to the modal age, flat after it
    ss3_rw_age = { n <- nage %||% stop("ss3_rw_age: nage needed"); c(-1000, 1, ifelse(seq_len(n - 2) < ma, 0.5, 0)) },
    ss3_revise_age = { n <- nage %||% stop("ss3_revise_age: nage needed"); ifelse(seq_len(n) - 1 < ma, -5 + 10 * (seq_len(n) - 1) / max(ma, 1), 5) },
    ss3_explogistic = , ss3_explogistic_age = c(0.1, 0.5, 0.01),
    ss3_dlogistic = c(ma, 2 / max(0.2 * ma, 1e-3), 2 * ma, 2 / max(0.2 * ma, 1e-3), 0, 0),
    ss3_dlogistic_age = c(ma, 2, ma + 5, 1, 0, 0),
    ss3_dnormal_plateau = c(ma, 0, log(2 * (0.2 * ma)^2), log(2 * (0.4 * ma)^2)),
    ss3_range = c(0, 1e6), ss3_range_age = c(0, 1e3))
}

# Packed scale of each selectivity parameter, for priors: the transform from the length (natural)
# scale to the packed element, or NULL where the packed element is not a single parameter
# (SL95 of the logistic forms is packed as SL95 - SL50).
sel_par_transform <- function(sel_fun, par, Linf) {
  if (sel_fun %in% c("logistic_age", "dsnormal_age", "bidsnormal_age")) return(sel_par_transform(sel_base(sel_fun), par, Linf))
  lg <- function(x) log(x / Linf)
  tr <- switch(sel_fun,
    logistic = list(SL50 = lg),
    dsnormal = list(mode = lg, lsd = lg, rsd = lg),
    normal = list(mode = lg, sd = lg),
    hnormal = list(mode = lg, lsd = lg),
    dsnormalf = list(mode = lg, lsd = lg, rsd = lg, final = stats::qlogis),
    jabba5 = list(SL50 = lg, SLdesc = lg, CVdesc = log, Smin = stats::qlogis),
    ss3_logistic = , ss3_logistic_age = list(inflection = identity, width95 = identity),
    ss3_explogistic = , ss3_explogistic_age = , ss3_dlogistic = , ss3_dlogistic_age = , ss3_dnormal_plateau = ,
    ss3_range = , ss3_range_age = stats::setNames(rep(list(identity), length(sel_ss3_names[[sel_fun]])), sel_ss3_names[[sel_fun]]),
    ss3_dnormal = , ss3_dnormal_age = stats::setNames(rep(list(identity), 6), sel_ss3_names$ss3_dnormal),
    list())
  pos <- switch(sel_fun, logistic = c(SL50 = 1), dsnormal = c(mode = 1, lsd = 2, rsd = 3), normal = c(mode = 1, sd = 2),
                hnormal = c(mode = 1, lsd = 2), dsnormalf = c(mode = 1, lsd = 2, rsd = 3, final = 4),
                jabba5 = c(SL50 = 1, SLdesc = 3, CVdesc = 4, Smin = 5),
                ss3_logistic = , ss3_logistic_age = c(inflection = 1, width95 = 2),
                ss3_dnormal = , ss3_dnormal_age = stats::setNames(1:6, sel_ss3_names$ss3_dnormal),
                ss3_rw_age = , ss3_revise_age = { k <- as.integer(sub("^P", "", par)); if (is.na(k)) integer(0) else stats::setNames(k, par) },
                if (sel_is_ss3(sel_fun) && !is.null(sel_ss3_names[[sel_fun]])) stats::setNames(seq_along(sel_ss3_names[[sel_fun]]), sel_ss3_names[[sel_fun]]) else integer(0))
  if (sel_per_age(sel_fun) && length(pos)) return(list(f = identity, pos = pos[[par]]))
  if (!par %in% names(tr)) return(NULL)
  list(f = tr[[par]], pos = pos[[par]])
}
