# ---------------------------------------------------------------------------------------------------------------
# Stock-recruitment (FLSR), recruitment deviations and indices (FLIndices) from a fit, as ss3om's readFLSRss3() and
# readFLIBss3() do for Stock Synthesis.
# ---------------------------------------------------------------------------------------------------------------

#' Recruitment deviations of a fit (as SS3's recruitment table)
#'
#' One row per model year, with the recruitment and the stock-recruitment expectation behind it, and one row per
#' early deviation of the initial numbers at age (era `"init"`, labelled by year of birth, as SS3's `Early_InitAge`).
#' FLacc recruitment is
#' \deqn{R_y = f(S_y)\,\exp(\varepsilon_y - b_y\,\sigma_R^2 / 2)}
#' with \eqn{f} the stock-recruitment curve (with any regime multiplier), \eqn{\varepsilon_y} the estimated deviation
#' (`rdev`, \eqn{N(0, \sigma_R)}, or AR1 with `rho_R`) and \eqn{b_y} the bias adjustment of the year (`bias_adj`).
#' The columns follow SS3's `recruit` table: `exp_recr` = \eqn{f(S_y)} (the mean recruitment of the curve, SS3
#' `exp_recr`), `bias_adjusted` = \eqn{f(S_y) \exp(-b_y \sigma_R^2/2)} (the median, SS3 `bias_adjusted`), `pred_rec` =
#' \eqn{R_y} (SS3 `pred_recr`), `dev` = \eqn{\varepsilon_y} (SS3 `dev`) and `biasadjuster` = \eqn{b_y}.
#' So `log(pred_rec / bias_adjusted)` is the deviation, and `log(pred_rec / exp_recr)` = `dev - biasadjuster * sigmaR^2 / 2`.
#' @param fit a `flacc_fit`.
#' @param par parameter vector (default the estimates).
#' @return `data.frame` with `year`, `era` (`"init"`, `"fixed"` (no deviation), `"main"`), `SpawnBio`, `exp_recr`,
#'   `bias_adjusted`, `pred_rec`, `dev`, `biasadjuster`; attributes `sigmaR` and `rho`.
#' @examples
#' \dontrun{
#' rd <- flacc_rdevs(fit)
#' subset(rd, era == "main")$dev          # deviations, N(0, sigmaR)
#' }
#' @export
flacc_rdevs <- function(fit, par = NULL) {
  fit <- flacc_obj(fit); s <- fit$setup; yrs <- fit$data$years
  p <- par %||% fit$opt$par
  r <- fit$obj$report(p); pl <- fit$obj$env$parList(p)
  if (!is.null(par)) fit$obj$fn(fit$opt$par)
  sigR <- as.numeric(r$sigR %||% s$sigR); rho <- as.numeric(r$rhoR %||% 0)
  dev <- ifelse(s$rec_on, pl$rdev, 0); b <- ifelse(s$rec_on, s$badj, 0)
  R <- as.numeric(r$R); er <- R / exp(dev - 0.5 * b * sigR^2)            # the curve's recruitment, regimes included
  out <- data.frame(year = yrs, era = ifelse(s$rec_on, "main", "fixed"), SpawnBio = as.numeric(r$SSB),
                    exp_recr = er, bias_adjusted = er * exp(-0.5 * b * sigR^2), pred_rec = R, dev = dev, biasadjuster = b)
  if ((s$n_init %||% 0) > 0) {
    a <- seq_len(s$n_init); bi <- s$badj_init[a]; di <- pl$rdev_init[a]
    # initial numbers at age a carry the deviation of the cohort born in year y1 - a (the age-0 numbers of that year
    # are not in the model; the curve's recruitment is R0 x the equilibrium start)
    ini <- data.frame(year = yrs[1] - a, era = "init", SpawnBio = NA_real_, exp_recr = NA_real_, bias_adjusted = NA_real_,
                      pred_rec = NA_real_, dev = di, biasadjuster = bi)
    out <- rbind(ini[order(ini$year), ], out)
  }
  rownames(out) <- NULL
  attr(out, "sigmaR") <- sigR; attr(out, "rho") <- rho
  out
}

#' Stock-recruitment relationship as FLSR
#'
#' The fitted stock-recruitment relationship as an `FLSR`, as ss3om's `readFLSRss3()` does for SS3: `rec` the
#' recruitment of each year (age-0 numbers at the start of the year, as `rec()` of [flacc2FLStockR()]), `ssb` the
#' spawning biomass that produced it (same year; units as the FLStock), `fitted` the curve's mean recruitment
#' \eqn{f(S_y)} (SS3 `exp_recr`), and `residuals` = `log(rec / fitted)` (FLCore convention), so that
#' `rec = fitted * exp(residuals)`. These residuals include the bias adjustment, \eqn{\varepsilon_y - b_y \sigma_R^2/2},
#' as the deviations drawn by FLR projections with a lognormal bias correction (`ar1rlnorm()`, mean 1) do. The
#' estimated deviations themselves (\eqn{\varepsilon_y}, \eqn{N(0, \sigma_R)}, to estimate `sigmaR` and `rho` from)
#' are in the attribute `"rdev"` and in [flacc_rdevs()]. Years without deviations have residual 0.
#'
#' Models: Beverton-Holt as `bevholtss3` (params `s` = steepness, `R0`, `v` = SSB0); hockey stick as `segreg` (params
#' `a` = R0 / (bp SSB0), `b` = bp SSB0; FLacc's smoothing is in `fitted`, not in the formula). The params also hold
#' `sigmaR` and `rho`. Recruitment regimes are in `fitted` and `residuals`, the params are those of the base regime.
#' @param fit a `flacc_fit`.
#' @param nsim number of iterations: 1 = the estimates; more = draws from the multivariate normal of the estimates
#'   (as [flacc2FLStockR()], same `seed`).
#' @param seed seed of the draws.
#' @return `FLSR` (attribute `"rdev"`: `FLQuant` of the estimated deviations).
#' @examples
#' \dontrun{
#' sr <- flacc_sr(fit)
#' FLCore::params(sr); FLCore::residuals(sr)
#' FLCore::predict(sr, ssb = FLCore::ssb(sr))  # = fitted(sr) (BH; regimes aside)
#' }
#' @export
flacc_sr <- function(fit, nsim = 1, seed = 1) {
  if (!requireNamespace("FLCore", quietly = TRUE)) stop("flacc_sr() needs FLCore")
  fit <- flacc_obj(fit); s <- fit$setup; yrs <- fit$data$years
  sr <- fit$settings$sr %||% "bevholt"
  if (!sr %in% c("bevholt", "hockey", "ricker", "rickerSV")) stop("flacc_sr(): stock-recruitment '", sr, "' is not available as FLSR")
  pars <- flacc_par_draws(fit, nsim, seed)
  D <- lapply(pars, function(p) {
    r <- tryCatch(fit$obj$report(p), error = function(e) NULL)
    if (is.null(r) || !all(is.finite(r$SSB))) return(NULL)
    rd <- flacc_rdevs(fit, p); rd <- rd[rd$era != "init", ]
    list(rd = rd, R0 = as.numeric(r$R0), S0 = as.numeric(r$SSB0), h = as.numeric(r$h %||% fit$data$biol$h),
         bp = as.numeric(r$bp %||% NA), nll_r = as.numeric(r$nll_r %||% NA))
  })
  fit$obj$fn(fit$opt$par)
  D <- Filter(Negate(is.null), D); ni <- length(D)
  if (ni < length(pars)) message("flacc_sr: ", length(pars) - ni, " of ", length(pars), " draws dropped (invalid state)")
  a0 <- as.character(fit$data$biol$ages[1])
  q <- function(col, age, units) {
    x <- vapply(D, function(z) z$rd[[col]], numeric(length(yrs)))
    FLCore::FLQuant(array(x, c(1, length(yrs), 1, 1, 1, ni)), units = units,
                    dimnames = list(age = age, year = yrs, unit = "unique", season = "all", area = "unique", iter = seq_len(ni)))
  }
  rec <- q("pred_rec", a0, "1000"); ssb <- q("SpawnBio", "all", "t"); fitted <- q("exp_recr", a0, "1000")
  rdev <- q("dev", a0, "")
  pm <- switch(sr,
    bevholt = vapply(D, function(z) c(s = z$h, R0 = z$R0, v = z$S0), numeric(3)),
    hockey = vapply(D, function(z) c(a = z$R0 / (z$bp * z$S0), b = z$bp * z$S0), numeric(2)),
    rickerSV = vapply(D, function(z) c(s = z$h, v = z$S0, spr0 = z$S0 / z$R0), numeric(3)),   # FLCore rickerSV (abPars)
    ricker = vapply(D, function(z) { b <- z$h / z$S0; c(a = z$R0 / z$S0 * exp(b * z$S0), b = b) }, numeric(2)))
  pm <- rbind(pm, sigmaR = vapply(D, function(z) attr(z$rd, "sigmaR") %||% NA_real_, 0),
                  rho = vapply(D, function(z) attr(z$rd, "rho") %||% NA_real_, 0))
  params <- FLCore::FLPar(array(pm, dim = dim(pm), dimnames = list(params = rownames(pm), iter = seq_len(ni))))
  model <- switch(sr, bevholt = "bevholtss3", hockey = "segreg", rickerSV = "rickerSV", ricker = "ricker")
  out <- FLCore::FLSR(model = model, rec = rec, ssb = ssb, fitted = fitted, residuals = log(rec / fitted))
  FLCore::params(out) <- params
  out@name <- fit$data$name %||% "FLacc"
  out@desc <- paste("FLacc fit converted with flacc_sr()", format(Sys.Date()))
  ll <- -D[[1]]$nll_r; class(ll) <- "logLik"; attr(ll, "df") <- sum(s$rec_on)
  FLCore::logLik(out) <- ll
  FLCore::distribution(out) <- "lnorm"
  attr(out, "rdev") <- rdev
  out
}

#' Indices as FLIndices for FLR
#'
#' The observed indices with what the fit estimated for them, as ss3om's `readFLIBss3()` does for SS3: one
#' `FLIndexBiomass` per index, over its observed years, with `index` the observations, `index.q` the catchability
#' (constant over years), `index.var` the SD of the log index used in the fit (input SE and any estimated additional
#' SD), `sel.pattern` the selectivity at age of the index's fleet at its sampling time (numbers-weighted over growth
#' groups and sexes, scaled to a maximum of 1 in each year), `distribution` `"lnorm"`, and `range` `startf` / `endf`
#' the sampling time. The residuals `log(obs) - log(expected)` are in the attribute `"index.res"` of each index (as
#' ss3om's `index.res`). For the model's expected index in every year, see [flacc_index()] with `type = "exp"`.
#' @param fit a `flacc_fit`.
#' @return `FLIndices`.
#' @examples
#' \dontrun{
#' idx <- flacc2FLIndices(fit)
#' FLCore::index.q(idx[[1]]); FLCore::sel.pattern(idx[[1]])
#' }
#' @export
flacc2FLIndices <- function(fit) {
  if (!requireNamespace("FLCore", quietly = TRUE)) stop("flacc2FLIndices() needs FLCore")
  fit <- flacc_obj(fit); s <- fit$setup; d <- fit$data
  if (!s$ni) stop("the fit has no indices")
  fit$report <- flacc_full_report(fit)
  io <- flacc_index(fit, "obs"); tb <- index_df_flacc(fit)
  ages <- d$biol$ages
  for (i in seq_len(s$ni)) {
    ix <- s$idx[[i]]; nm <- ix$name; fi <- io[[nm]]
    yy <- as.numeric(dimnames(fi@index)$year)
    z <- tb[tb$index == nm & tb$year %in% yy, ]
    res <- FLCore::FLQuant(z$residual, dimnames = list(age = "all", year = yy))
    sp <- flacc_index_sel_age(fit, i, yy)
    args <- list(name = fi@name, desc = fi@desc, distribution = "lnorm", index = fi@index, index.var = fi@index.var,
                 index.q = fi@index.q)
    if (!is.null(sp)) args$sel.pattern <- FLCore::FLQuant(sp, dimnames = list(age = ages, year = yy))
    fo <- do.call(FLCore::FLIndexBiomass, args)            # the constructor sizes the age-based slots consistently
    fo@range[c("startf", "endf")] <- fi@range[c("startf", "endf")]
    attr(fo, "index.res") <- res
    io[[nm]] <- fo
  }
  io
}

# selectivity at age of index i in years yy (ages x years, max 1 each year): the index's selectivity (at length
# through the length key at its sampling time, or at age), weighted by numbers over growth groups and sexes; NULL for
# indices of SSB, B or R
flacc_index_sel_age <- function(fit, i, yy) {
  s <- fit$setup; d <- fit$data; r <- fit$report; ix <- s$idx[[i]]
  j <- match(ix$sel, d$gears); if (is.na(j)) return(NULL)
  P <- r$PL[[s$key(ix$tau %||% 0.5)]]
  na <- s$na; nr <- length(r$Nall[[1]] %||% r$Nse[[1]][[1]])
  out <- vapply(yy, function(y) {
    k <- match(y, d$years); sv_y <- sel_at(r, j, k)
    v_y <- if (s$sel_age[j]) rep_len(sv_y, nr) else as.numeric(P %*% sv_y)
    n <- as.numeric(r$Nall[[k]] %||% r$Nse[[k]][[1]])
    a <- rowsum(n * v_y, s$row_age)[, 1] / pmax(rowsum(n, s$row_age)[, 1], 1e-300)
    a / max(a)
  }, numeric(na))
  matrix(out, na)
}

