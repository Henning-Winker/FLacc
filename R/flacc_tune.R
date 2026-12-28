# Data weighting, bias-adjustment ramp, model checks and Bayesian sampling.

#' Francis (2011) weights for length compositions
#'
#' Method TA1.8 of Francis (2011): for each gear, the standardised residuals of the mean length
#' per year, (observed - expected) / SD, with the SD of the mean under the model's input sample
#' size; the weight is 1 / var(residuals), the multiplier of the input sample sizes that makes the
#' mean lengths fit as well as the input sample sizes say they should.
#' @param fit a `flacc_fit`.
#' @return named numeric: multiplier by gear (with lengths in at least 3 years).
#' @export
flacc_francis <- function(fit) {
  d <- fit$data; r <- fit$report; L <- d$Lmid
  va <- fit$setup$va_lfd %||% stats::setNames(rep(1, length(d$gears)), d$gears)
  w <- vapply(seq_along(d$gears), function(j) {
    cp <- d$comps[[j]]; yy <- which(cp$ess > 0)
    if (length(yy) < 3) return(NA_real_)
    z <- vapply(yy, function(y) {
      o <- cp$obs[y, ] / sum(cp$obs[y, ]); p <- r$Lpred[[j]][y, ]
      mo <- sum(o * L); me <- sum(p * L); v <- (sum(p * L^2) - me^2) / (cp$ess[y] * va[j])
      (mo - me) / sqrt(v)
    }, 1)
    1 / stats::var(z)
  }, 1)
  stats::setNames(w, d$gears)
}

#' Iterative reweighting of length compositions
#'
#' Refits with the input sample sizes multiplied by [flacc_francis()] weights (SS3 `var_adj` for
#' length compositions), `iter` times, multiplying the weights of each iteration (as in r4ss
#' `tune_comps()`); weights above 1 are capped at 1 by default (input sample sizes are not raised).
#' @param data,settings as [fit_flacc()].
#' @param iter number of reweighting iterations.
#' @param cap upper limit of the multipliers.
#' @param ... passed to [fit_flacc()].
#' @return the last fit, with `tuning` (multipliers by iteration).
#' @export
tune_flacc <- function(data, settings = flacc_settings(), iter = 2, cap = 1, ...) {
  settings <- do.call(flacc_settings, settings)
  fit <- fit_flacc(data, settings, ...)
  hist <- list()
  for (i in seq_len(iter)) {
    w <- flacc_francis(fit)
    cur <- fit$setup$va_lfd
    new <- pmin(cur * ifelse(is.finite(w), w, 1), cap)
    hist[[i]] <- new
    va <- settings$var_adj %||% list(); va$lfd <- new; settings$var_adj <- va
    fit <- fit_flacc(data, settings, ...)
  }
  fit$tuning <- do.call(rbind, hist)
  fit
}

#' Bias-adjustment ramp suggested by a fit
#'
#' Methot and Taylor (2011), as `r4ss::SS_fitbiasramp()`: the bias adjustment of year y is
#' \eqn{b_y = 1 - SE(\varepsilon_y)^2 / \sigma_R^2}, so years with uninformed deviations (SE near
#' \eqn{\sigma_R}, the deviation shrunk to 0) get no lognormal correction and fully informed years the
#' full correction. Returns \eqn{b_y} and the five-parameter ramp of `flacc_settings(bias_adj = )` fitted
#' to it by least squares (last year without adjustment, first and last year of full adjustment, first
#' recent year without adjustment, maximum). Refit with the returned `ramp` (and repeat once if it
#' changed much). Penalised (fixed-effect) or random-effect deviations.
#' @param fit a `flacc_fit` with `sdrep` (standard errors of the deviations; `se = TRUE`).
#' @param start starting ramp of the least-squares fit (default: the fit's `bias_adj` ramp, else from the
#'   years where \eqn{b_y} exceeds half its maximum).
#' @return list with `b` (data frame `year`, `b`; 0 in years without deviations), `ramp` (5 numbers) and
#'   `table` (data frame of the years with deviations: `year`, `se`, `b_est` = \eqn{b_y}, `b_ramp` the fitted
#'   ramp, `b_used` the adjustment of the fit).
#' @examples
#' \dontrun{
#' br <- flacc_biasramp(fit)
#' fit2 <- fit_flacc(fit$data, settings = modifyList(fit$settings, list(bias_adj = br$ramp)), se = TRUE)
#' }
#' @export
flacc_biasramp <- function(fit, start = NULL) {
  if (is.null(fit$sdrep)) stop("the fit has no sdreport")
  yrs <- fit$data$years; on <- fit$setup$rec_on; yr_on <- yrs[on]
  sigR <- as.numeric(fit$report$sigR %||% fit$setup$sigR)
  nm <- names(fit$sdrep$par.fixed)
  se <- if (!is.null(fit$sdrep$diag.cov.random) && length(fit$sdrep$diag.cov.random))
    sqrt(fit$sdrep$diag.cov.random[names(fit$sdrep$par.random) == "rdev"]) else
    sqrt(pmax(diag(fit$sdrep$cov.fixed), 0))[nm == "rdev"]
  if (length(se) != sum(on)) stop("flacc_biasramp(): deviations do not match the active years (user map of rdev?)")
  bo <- pmin(pmax(1 - se^2 / sigR^2, 0), 1)
  b <- rep(0, length(yrs)); b[on] <- bo
  rampf <- function(p, y) { p[1:4] <- cummax(p[1:4])
    r <- ifelse(y <= p[1], 0, ifelse(y < p[2], (y - p[1]) / max(p[2] - p[1], 1e-6), ifelse(y <= p[3], 1,
         ifelse(y < p[4], 1 - (y - p[3]) / max(p[4] - p[3], 1e-6), 0))))
    p[5] * r }
  if (is.null(start)) {
    ba <- fit$settings$bias_adj
    start <- if (length(ba) == 5 && is.null(names(ba))) as.numeric(ba) else {
      hi <- yr_on[bo > 0.5 * max(bo)]; c(min(yr_on) - 1, min(hi), max(hi), max(yr_on) + 1, max(bo)) }
  }
  o <- stats::optim(start, function(p) sum((bo - rampf(p, yr_on))^2), method = "Nelder-Mead",
                    control = list(maxit = 5000, reltol = 1e-12))
  p <- o$par; p[1:4] <- cummax(pmin(pmax(p[1:4], min(yr_on) - 1), max(yr_on) + 1)); p[5] <- min(max(p[5], 0), 1)   # within the deviation years
  ramp <- c(round(p[1:4], 1), round(p[5], 3))
  list(b = data.frame(year = yrs, b = round(b, 3)), ramp = ramp,
       table = data.frame(year = yr_on, se = unname(se), b_est = bo, b_ramp = rampf(ramp, yr_on), b_used = fit$setup$badj[on]))
}

#' Checks of a FLacc fit in plain language
#'
#' Convergence and parameters that the data do not inform, after Monnahan et al. (2019): poorly
#' informed parameters (large standard errors, parameters at a flat limit), strong correlations
#' between parameters (e.g. adjacent recruitment deviations or selectivity parameters) and a
#' Hessian that is not positive definite make estimates unstable and Bayesian sampling slow. Each
#' finding comes with a suggestion (fix the parameter, add a prior, use a simpler selectivity).
#' @param fit a `flacc_fit`.
#' @param se_max standard error (log-scale parameters) above which a parameter is flagged.
#' @param cor_max absolute correlation above which a pair is flagged.
#' @return invisibly, a data frame of findings (`type`, `what`, `value`, `advice`).
#' @export
flacc_check <- function(fit, se_max = 2, cor_max = 0.95) {
  out <- list()
  add <- function(type, what, value, advice) out[[length(out) + 1]] <<- data.frame(type = type, what = what,
                                                                                    value = value, advice = advice)
  if (fit$opt$convergence != 0) add("convergence", "nlminb", fit$opt$convergence, "optimiser did not report convergence; try other start values")
  if (fit$maxgrad > 1e-3) add("convergence", "max gradient", signif(fit$maxgrad, 3), "gradient not near 0; refit with more Newton steps")
  sd <- fit$sdrep
  if (is.null(sd)) {
    add("hessian", "sdreport", NA, "standard errors not available")
  } else {
    if (!isTRUE(sd$pdHess)) add("hessian", "not positive definite", NA,
                                "some parameters are not estimable: fix them, add priors or simplify")
    V <- sd$cov.fixed; nm <- names(sd$par.fixed)
    se <- sqrt(pmax(diag(V), 0))
    lab <- make.unique(nm)
    big <- which(!is.finite(se) | se > se_max)
    for (i in big) add("weak parameter", lab[i], signif(se[i], 3),
                       if (grepl("^Sm", nm[i])) "selectivity parameter not informed: fix it (sel_fixed) or use a simpler curve (e.g. logistic for an asymptotic dome)"
                       else if (grepl("rdev", nm[i])) "recruitment deviation not informed: shorten rec_years"
                       else "fix it or give it a prior")
    if (all(is.finite(se)) && all(se > 0)) {
      C <- stats::cov2cor(V); C[lower.tri(C, diag = TRUE)] <- 0
      hi <- which(abs(C) > cor_max, arr.ind = TRUE)
      for (k in seq_len(nrow(hi))) add("correlation", paste(lab[hi[k, 1]], lab[hi[k, 2]], sep = " ~ "),
                                       round(C[hi[k, 1], hi[k, 2]], 3), "strongly confounded: fix one or add a prior")
    }
  }
  res <- if (length(out)) do.call(rbind, out) else data.frame(type = character(0), what = character(0),
                                                              value = numeric(0), advice = character(0))
  if (!nrow(res)) cat("FLacc checks: no problems found\n") else {
    cat("FLacc checks:", nrow(res), "finding(s)\n")
    for (i in seq_len(nrow(res))) cat(" -", res$type[i], ":", res$what[i], if (!is.na(res$value[i])) paste0("(", res$value[i], ")"),
                                      "->", res$advice[i], "\n")
  }
  invisible(res)
}

#' Bayesian sampling of a FLacc fit with NUTS
#'
#' Samples the posterior of the fitted model with the no-U-turn sampler of Stan through `tmbstan`
#' (as JABBA3 `engine = "nuts"`), started from the posterior mode, with the inverse Hessian as
#' the metric. Parameters without priors have flat priors on their internal (log) scale, so run
#' [flacc_check()] first and fix or regularise poorly informed parameters (Monnahan et al. 2019).
#' Random effects are sampled with the other parameters (`laplace = FALSE`).
#' @param fit a `flacc_fit`.
#' @param chains,iter,warmup,cores,seed passed to `tmbstan::tmbstan()`.
#' @param control passed to Stan (default `adapt_delta = 0.9`).
#' @param ndraws number of draws for which derived quantities (SSB, SSB/SSB0, F) are computed.
#' @return list with `stan` (the stanfit), `draws` (data frame of derived quantities by draw and year).
#' @export
flacc_nuts <- function(fit, chains = 3, iter = 2000, warmup = floor(iter / 2), cores = 1, seed = 1,
                       control = list(adapt_delta = 0.9), ndraws = 500) {
  if (!requireNamespace("tmbstan", quietly = TRUE)) stop("install tmbstan (and rstan) for NUTS")
  obj <- fit$obj
  init <- lapply(seq_len(chains), function(i) obj$env$last.par.best)
  st <- tmbstan::tmbstan(obj, chains = chains, iter = iter, warmup = warmup, cores = cores, seed = seed,
                         init = init, control = control, laplace = FALSE, silent = TRUE)
  pm <- as.matrix(st)
  pm <- pm[, colnames(pm) != "lp__", drop = FALSE]
  take <- unique(round(seq(1, nrow(pm), length.out = min(ndraws, nrow(pm)))))
  yrs <- fit$data$years
  dr <- do.call(rbind, lapply(take, function(i) {
    r <- obj$report(pm[i, ])
    data.frame(draw = i, year = yrs, SSB = r$SSB, SSB_SSB0 = r$SSB / r$SSB0, F = r$Ftot, R = r$R)
  }))
  list(stan = st, draws = dr)
}

#' Check recruitment deviations for trends, regimes and a non-zero mean
#'
#' Tests the fitted main recruitment deviations for patterns that indicate they are absorbing a
#' change in productivity (or a misfit) rather than random variation around one stock-recruit
#' curve: the mean (t-test), a linear trend (slope per decade), lag-1 autocorrelation, and a
#' Wald-Wolfowitz runs test on their signs (as the JABBA/ss3diags runs test). Long runs of
#' same-signed deviations suggest recruitment regimes (see `flacc_settings(rec_regimes = )`).
#'
#' @param fit a `flacc_fit`.
#' @param alpha significance level for the flags.
#' @return a one-row data frame with the statistics and flags (printed).
#' @export
flacc_recdev_check <- function(fit, alpha = 0.05) {
  s <- fit$setup %||% flacc_setup(fit$data, do.call(flacc_settings, fit$settings %||% list()))
  dev <- (fit$par %||% fit$obj$env$parList(fit$obj$env$last.par.best))$rdev[s$rec_on]
  yr <- fit$data$years[s$rec_on]; n <- length(dev)
  if (n < 5) stop("fewer than 5 active deviations")
  tt <- stats::t.test(dev); lm1 <- summary(stats::lm(dev ~ yr))$coefficients
  sg <- sign(dev); sg <- sg[sg != 0]; n1 <- sum(sg > 0); n2 <- sum(sg < 0); runs <- length(rle(sg)$lengths)
  mu <- 2 * n1 * n2 / (n1 + n2) + 1; v <- 2 * n1 * n2 * (2 * n1 * n2 - n1 - n2) / ((n1 + n2)^2 * (n1 + n2 - 1))
  p_runs <- stats::pnorm((runs - mu) / sqrt(v))   # one-sided: too few runs
  out <- data.frame(years = paste(range(yr), collapse = "-"), n = n, mean = round(mean(dev), 3), p_mean = signif(tt$p.value, 2),
                    slope_decade = round(10 * lm1[2, 1], 3), p_slope = signif(lm1[2, 4], 2),
                    acf1 = round(stats::acf(dev, plot = FALSE)$acf[2], 2), runs = runs, longest_run = max(rle(sg)$lengths),
                    p_runs = signif(p_runs, 2))
  out$flags <- paste(c(if (out$p_mean < alpha) "non-zero mean", if (out$p_slope < alpha) "trend",
                       if (out$p_runs < alpha) "too few runs (regimes?)"), collapse = "; ")
  if (!nzchar(out$flags)) out$flags <- "none"
  out
}
