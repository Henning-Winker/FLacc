# Stochastic forward projections of a FLacc fit (short-term forecasts), set up as JABBA3's jb3_fwd() / jb3_project():
# forecast controls data.frame(year, value, quant), parameter draws from the fit's covariance (multivariate normal at
# the MLE), recruitment from the stock-recruitment curve or the geometric mean with AR(1), iid or no deviations, and
# common random numbers across scenarios. The projection uses the model's own state at the end of the last assessment
# year (numbers by age, growth group and sex), so nothing is refitted: SS3 forecasts rerun the whole model for every
# scenario, here each scenario takes seconds.

# ---------------------------------------------------------------------------------------------------------------------
# objective function of a saved fit (saved fits drop it: it holds pointers)
# ---------------------------------------------------------------------------------------------------------------------

#' Objective function of a fit
#'
#' Saved fits (`saveRDS`) lose their RTMB objective. This rebuilds it at the fitted parameters without optimising,
#' for draws, forecasts and reports.
#' @param fit a `flacc_fit`.
#' @return the fit with `obj` restored.
#' @export
flacc_obj <- function(fit) {
  RTMB::TapeConfig(atomic = "enable")   # as fit_flacc(): a saved or cached object retapes with FLacc's tape settings
  ok <- function(o) !is.null(tryCatch({ o$fn(fit$opt$par); o$report(fit$opt$par) }, error = function(e) NULL))
  if (!is.null(fit$obj) && ok(fit$obj)) return(fit)
  st <- fit$settings
  if (is.null(st$F_method)) st$F_method <- "parameter"          # fits made before F_method existed
  st$Finit_phase <- FALSE                                          # rebuilt at the fit's estimates: no first phase
  g <- suppressWarnings(suppressMessages(fit_flacc(fit$data, st, start = fit$par %||% fit$obj$env$parList(fit$opt$par),
              map = fit$args$map, sel_fixed = fit$args$sel_fixed, control = list(iter.max = 1, eval.max = 2), newton = 0, se = FALSE)))
  if (length(g$obj$par) != length(fit$opt$par)) stop("rebuilt objective has ", length(g$obj$par), " parameters, the fit ", length(fit$opt$par))
  fit$obj <- g$obj
  fit
}

# ---------------------------------------------------------------------------------------------------------------------
# state, biology, selectivity and reference points of one parameter draw
# ---------------------------------------------------------------------------------------------------------------------

# one parameter draw: model report, then fwd_draw() (internal)
fwd_one_draw <- function(p, fit, re, sel.years, rec.years, shares, target) {
  obj <- fit$obj
  r <- tryCatch(obj$report(p), error = function(e) NULL)
  if (is.null(r) || !all(is.finite(r$SSB))) return(NULL)
  pl <- if (re) obj$env$parList(par = p) else obj$env$parList(p)
  d <- tryCatch(fwd_draw(fit, r, sel.years, rec.years, shares, pl$rdev, target), error = function(e) NULL)
  if (!is.null(d) && !fwd_draw_ok(d)) d <- NULL
  d
}

# a draw can be projected: finite numbers, biology, selectivity, stock-recruitment and reference points (a draw with a
# finite SSB can still have, e.g., non-finite numbers at age or catch weights, which stop the catch solver)
fwd_draw_ok <- function(d) {
  v <- c(d$N1, d$vz, d$M, d$wt, d$mat, d$cwt, d$yw, d$wb, d$R0, d$S0, d$mR, d$gm, d$sigR, d$rp)
  if (d$sr == "bevholt") v <- c(v, d$h)
  length(v) > 0 && all(is.finite(v))
}

# per-recruit equilibrium for combined selectivity vz (per unit of summed apical F)
fwd_eq <- function(F, d) {
  if (!is.null(d$eqs)) { e <- flacc_eq_seasonal(F, d$s, d$eqs, d$sh, d$pat, d$wt * d$mat, d$wb); return(c(YPR = e$YPR, SBPR = e$SBPR)) }
  Z <- d$M + F * d$vz; n <- eq_npr_num(Z, d$na, d$nb, d$wb, d$sc)
  c(YPR = if (is.null(d$yw)) sum(F * d$vz / Z * n * (1 - exp(-Z)) * d$cwt) else sum(F * d$yw / Z * n * (1 - exp(-Z))),
    SBPR = sum(n * d$wt * d$mat))
}

# MSY reference points of a draw for the forecast selectivity (Beverton-Holt or hockey stick as fitted)
fwd_refpts <- function(d) {
  y <- function(F) { e <- fwd_eq(F, d); eq_recruit(e[["SBPR"]], d$sr, d$R0e, d$S0e, d$h, d$bp, d$gamma, d$zfrac, d$sbeta, d$srpars) * c(e[["YPR"]], e[["SBPR"]]) }
  Fg <- c(seq(0, 1, by = 0.02), seq(1.1, 5, by = 0.1)); Yg <- vapply(Fg, function(F) y(F)[1], 0)
  i <- which.max(Yg)
  Fmsy <- if (i > 1 && i < length(Fg)) stats::optimize(function(F) -y(F)[1], Fg[c(i - 1, i + 1)], tol = 1e-6)$minimum else Fg[i]
  e <- y(Fmsy)
  c(Fmsy = Fmsy, MSY = e[1], SSBmsy = e[2], SSB0 = d$S0e, R0 = d$R0e)
}

# SSB/SSB0 proxy target of a draw (e.g. SSB35): Ftgt is the F giving SSB = btgt x SSB0 at equilibrium; returned under the
# MSY names (Fmsy = Ftgt, MSY = yield at Ftgt, SSBmsy = Btgt) so the projection code is unchanged, with the MSY values
# kept as Fmsy0, MSY0, SSBmsy0
fwd_refpts_proxy <- function(d, btgt, rp = d$rp) {
  eqS <- function(F) { e <- fwd_eq(F, d); R <- eq_recruit(e[["SBPR"]], d$sr, d$R0e, d$S0e, d$h, d$bp, d$gamma, d$zfrac, d$sbeta, d$srpars)
    c(SSB = R * e[["SBPR"]], Y = R * e[["YPR"]]) }
  Fh <- 0.1; while (Fh < 50 && eqS(Fh)[["SSB"]] / d$S0e > btgt) Fh <- Fh * 1.5
  Ft <- stats::uniroot(function(F) eqS(F)[["SSB"]] / d$S0e - btgt, c(0, Fh), tol = 1e-8)$root
  e <- eqS(Ft)
  c(Fmsy = Ft, MSY = e[["Y"]], SSBmsy = btgt * d$S0e, SSB0 = d$S0e, R0 = d$R0e,
    Fmsy0 = rp[["Fmsy"]], MSY0 = rp[["MSY"]], SSBmsy0 = rp[["SSBmsy"]])
}

# everything the projection needs from one report; target: NULL (MSY) or a fraction of SSB0 (e.g. 0.35 for SSB35)
fwd_draw <- function(fit, r, sel.years, rec.years, shares, rdev = NULL, target = NULL) {
  s <- fit$setup; ny <- s$ny; nf <- s$nf; st <- fit$settings
  yy <- match(sel.years, fit$data$years); ry <- match(rec.years, fit$data$years)
  Fm <- r$Fyear
  sh <- if (!is.null(shares)) shares[fit$data$fleets] else colMeans(Fm[yy, , drop = FALSE])
  sh <- sh / sum(sh)
  vzf <- lapply(seq_len(nf), function(f) Reduce(`+`, lapply(yy, function(y) vz_at(r, f, y))) / length(yy))
  vz <- Reduce(`+`, Map(`*`, vzf, sh))
  surv <- if ((s$nse %||% 1) > 1 && !is.null(r$Nse)) {     # seasons: survivors of the last season
    dl <- (s$sdur %||% rep(1 / s$nse, s$nse))[s$nse]; r$Nse[[ny]][[s$nse]] * exp(-r$Zse[[ny]][[s$nse]] * dl)
  } else r$Nall[[ny]] * exp(-r$Zall[[ny]])
  N1 <- surv[s$src]; N1[s$plus_pos] <- N1[s$plus_pos] + surv[s$plus_pos]; N1 <- sc_apply(N1, s$sc); N1[s$age0] <- 0
  # stock-recruitment of the last regime (R0 x multiplier, or the curve scaled)
  mR <- if (!is.null(r$rmult_y)) r$rmult_y[ny] else 1
  rtype <- st$rec_regime_type %||% "R0"
  d <- list(N1 = N1, vz = vz, vzf = vzf, sh = sh, M = as.numeric(r$M_v %||% s$M_v), wt = as.numeric(r$wt_v %||% s$wt_v),
            mat = as.numeric(r$mat_v %||% s$mat_v), cwt = as.numeric(r$cwt_v %||% s$cwt_v),
            na = s$na, nb = s$nb %||% s$ng, wb = s$wb %||% s$wg, age0 = s$age0, src = s$src, plus_pos = s$plus_pos, sc = s$sc,
            sr = st$sr %||% "bevholt", h = r$h %||% fit$data$biol$h, R0 = r$R0, S0 = r$SSB0, mR = mR, rtype = rtype,
            gamma = st$hs.gamma %||% 0.1, zfrac = st$sr.zfrac, sbeta = st$sr.beta, srpars = list(c = st$sr.c, gamma = st$sr.gamma), sigR = r$sigR %||% s$sigR, rho = as.numeric(r$rhoR %||% 0), rdev = as.numeric(rdev %||% 0),
            R = as.numeric(r$R), SSB = as.numeric(r$SSB), Fyear = Fm, Cpred = r$Cpred)
  d$bp <- r$bp %||% (0.2 / d$h)
  if (!is.null(r$yv)) d$yw <- Reduce(`+`, Map(`*`, lapply(r$yv, as.numeric), sh))   # retention: catch = landings
  if ((s$nse %||% 1) > 1 && !is.null(r$eqs)) {   # seasons: equilibria and projections walk the seasons
    d$eqs <- r$eqs; d$s <- s; d$pat <- flacc_season_pattern(r, s, yy)
  }
  d$R0e <- d$R0 * mR; d$S0e <- d$S0 * mR                      # equilibrium of the current regime
  d$gm <- exp(mean(log(d$R[ry])))
  d$rp <- fwd_refpts(d)
  if (!is.null(target)) d$rp <- fwd_refpts_proxy(d, target)
  d
}

# recruitment from SSB (curve of the current regime), as in the model
fwd_srf <- function(S, d) {
  if (d$sr == "survival") {
    R0 <- if (d$rtype == "R0") d$R0e else d$R0; S0 <- if (d$rtype == "R0") d$S0e else d$S0
    return((if (d$rtype == "R0") 1 else d$mR) * sr_survival(S, R0, S0, d$zfrac, d$sbeta))
  }
  if (d$sr %in% c("ricker", "rickerSV", "shepherd", "ricker_power", "none", "bh_flat")) {
    R0 <- if (d$rtype == "R0") d$R0e else d$R0; S0 <- if (d$rtype == "R0") d$S0e else d$S0
    R <- sr_curve(S, R0, S0, d$sr, d$h, d$srpars %||% list())
    return(if (d$rtype != "R0") d$mR * R else R)
  }
  if (d$sr == "bevholt") {
    R0 <- if (d$rtype == "R0") d$R0e else d$R0; S0 <- if (d$rtype == "R0") d$S0e else d$S0
    R <- 4 * d$h * R0 * S / (S0 * (1 - d$h) + S * (5 * d$h - 1))
    if (d$rtype != "R0") R <- d$mR * R
    return(R)
  }
  R0 <- if (d$rtype == "R0") d$R0e else d$R0; S0 <- if (d$rtype == "R0") d$S0e else d$S0
  Sb <- d$bp * S0; gm2 <- (d$gamma * Sb)^2 / 4                     # smoothed hockey stick: R0 g(S) / g(S0)
  g <- function(x) x + sqrt(Sb^2 + gm2) - sqrt((x - Sb)^2 + gm2)
  (if (d$rtype == "R0") 1 else d$mR) * R0 * g(S) / g(S0)
}

# catch, Fbar and next numbers for summed apical F = F applied to N
fwd_step <- function(F, N, d, ia, ra, ages) {
  if (!is.null(d$eqs)) return(fwd_step_seasonal(F, N, d, ia, ra, ages))
  Z <- d$M + F * d$vz; cn <- F * d$vz / Z * N * (1 - exp(-Z))
  fbar_u <- mean(f_at_age(d$vz, N, ra, ages)[ia])
  surv <- N * exp(-Z); nxt <- surv[d$src]; nxt[d$plus_pos] <- nxt[d$plus_pos] + surv[d$plus_pos]; nxt <- sc_apply(nxt, d$sc); nxt[d$age0] <- 0
  C <- if (is.null(d$yw)) sum(cn * d$cwt) else sum(F * d$yw / Z * N * (1 - exp(-Z)))
  list(C = C, Fbar = F * fbar_u, fbar_u = fbar_u, next_N = nxt)
}

fwd_solveC <- function(C, N, d, ia, ra, ages, Fmax = 10) {
  if (!is.finite(C)) return(NA_real_)
  if (C <= 0) return(0)
  f <- function(F) fwd_step(F, N, d, ia, ra, ages)$C - C
  fmax <- f(Fmax)
  if (!is.finite(fmax)) return(NA_real_)     # non-finite state of this draw: the projection stops the draw
  if (fmax < 0) return(Fmax)
  stats::uniroot(f, c(0, Fmax), tol = 1e-8)$root
}

# ---------------------------------------------------------------------------------------------------------------------
# controls
# ---------------------------------------------------------------------------------------------------------------------

fwd_quants <- c("Catch", "F", "Fbar", "Fmsy", "Ftgt", "Fsq", "Csq", "HCR", "Fadv")

fwd_check_ctrl <- function(cc, y0) {
  cc <- as.data.frame(cc, stringsAsFactors = FALSE)
  if (!all(c("year", "value", "quant") %in% names(cc))) stop("a control needs columns year, value, quant")
  cc$quant[cc$quant == "F/Fmsy"] <- "Fmsy"
  bad <- setdiff(cc$quant, fwd_quants)
  if (length(bad)) stop("quant must be one of ", paste(fwd_quants, collapse = ", "), "; not ", paste(bad, collapse = ", "))
  cc <- cc[order(cc$year), ]
  if (cc$year[1] != y0 + 1 || any(diff(cc$year) != 1)) stop("control years must run on from ", y0 + 1, " without gaps")
  cc
}

fwd_label <- function(cc) {
  z <- cc[nrow(cc), ]
  switch(z$quant, Catch = paste("Catch", format(z$value, big.mark = ",")), Fmsy = paste0(z$value, " Fmsy"), Ftgt = paste0(z$value, " Ftgt"),
         Fsq = paste0(z$value, " Fsq"), Csq = paste0(z$value, " Csq"), F = paste("F =", z$value), Fbar = paste("Fbar =", z$value),
         HCR = paste0("HCR (", z$value, " Fmsy)"), Fadv = if (z$value == 1) "Fadv" else paste0(z$value, " Fadv"))
}

# ---------------------------------------------------------------------------------------------------------------------
# main function
# ---------------------------------------------------------------------------------------------------------------------

#' Stochastic forecasts of a FLacc fit
#'
#' Short-term forecasts from the fitted state at the end of the last assessment year, set up as JABBA3's `jb3_fwd()`.
#' A forecast control is a `data.frame(year, value, quant)` with one row per projection year, from the year after the
#' last assessment year; `quant` is one of
#' * `"Catch"`: catch (weight, as the catch data), F solved from the Baranov equation;
#' * `"F"`: summed apical F of the fleets (FLacc's F, the unit of `Fmsy` in [flacc_refpts()]);
#' * `"Fbar"`: total Fbar over [flacc_fbar_ages()] (numbers-weighted over growth groups and sexes at the start of the
#'   year), converted to apical F year by year: Fbar is linear in the F multiplier for a fixed selectivity and fleet mix;
#' * `"Fmsy"` (or `"F/Fmsy"`): multiplier of Fmsy of the draw;
#' * `"Ftgt"`: multiplier of the target F of the MLE, an absolute apical F as in GFCM and ICES F options (so
#'   P(F < Ftgt) is the probability over draws that the option is below each draw's target);
#' * `"Fsq"`, `"Csq"`: multipliers of the status quo F or catch (mean of the last `nsq` years; catch as observed);
#' * `"HCR"`: hockey-stick rule F = value x Fmsy x min(1, SSB / (btrigger x SSBmsy)), on the start-of-year SSB of each
#'   draw, every year (feedback);
#' * `"Fadv"`: the GFCM advice rule (FLRef's `applyAR()` with bmin = 0): Fadv = value x Ftgt x min(1, SSB / Btrigger),
#'   an absolute F from the MLE target (as GFCM's point estimate),
#'   with SSB the median over draws at the start of the first `"Fadv"` year (projected under the controls of the years
#'   before, e.g. Fsq or a catch in the intermediate year) and Btrigger = `hcr$btrigger` x SSBmsy (default 0.5, Bpa
#'   in GFCM's convention); Fadv is then kept for the following years. The multiplier, SSB and Fadv as Fbar are in
#'   `$fadv`.
#'
#' Selectivity, fleet F shares and biology are the means of `sel.years` (default the last `nsq` years); biology is not
#' time-varying in FLacc (growth, M and maturity are fixed over years), so it needs no years of its own. Reference
#' points are computed for each draw with the same selectivity and fleet mix, so F/Fmsy and SSB/SSBmsy are consistent
#' with the projection. With `target` (a fraction of SSB0, e.g. 0.35), the target is the SSB/SSB0 proxy instead of MSY:
#' Btgt = target x SSB0 and Ftgt the F giving Btgt at equilibrium, for each draw; all "Fmsy" and "SSBmsy" quantities
#' (controls, `F/Fmsy`, `SSB/SSBmsy`, HCR, Fadv, tables) then refer to Ftgt and Btgt, and the MSY values are kept in
#' `refpts` as `Fmsy0`, `MSY0`, `SSBmsy0`. Tables and plots label them Ftgt and Btgt.
#'
#' Recruitment (`rec`): `"sr"` the fitted stock-recruitment curve (of the last regime) of the projected SSB, or
#' `"geomean"` the geometric mean recruitment of `rec.years`. Deviations (`recdev`): `"ar1"` continues each draw's last
#' estimated deviation, d_t+1 = rho d_t + e, e ~ N(0, sigR^2 (1 - rho^2)); `"iid"` draws N(0, sigR^2) (rho = 0);
#' `"none"` sets deviations to zero. With the curve, deviations carry the model's bias correction (-0.5 sigR^2); the
#' geometric mean is a median and takes none.
#'
#' rho (`rho`): by default the model's rho where it is estimated (`settings$est_rho`, each draw its own) or fixed at a
#' value other than 0 (`settings$rho_R`); otherwise the lag-1 autocorrelation of the informative MLE deviations
#' ([flacc_rho()]; of `rec.years` if given), the "external" estimator that Johnson et al. (2016) found nearly unbiased.
#' `rho = "draws"` takes the external estimate of each draw's deviations, so that its uncertainty enters the forecast; a
#' number fixes it. The value used is in `$settings$rho` (median) and `$settings$rho.draws`.
#'
#' Uncertainty: `ndraws` parameter draws from the multivariate normal at the MLE (draw 1 is the MLE), each giving its own
#' state, selectivity, stock-recruitment curve, sigR, rho and reference points. With penalised deviations (fixed
#' effects) the draws come from `sdrep$cov.fixed`; with random-effect deviations (`rec_devs = "random"`) from the joint
#' precision of the fixed and random effects, so that the past deviations, and the last one that the AR1 continues, are
#' drawn too. `impl.cv` adds implementation error: lognormal multipliers with mean 1 and this CV on the catch (catch
#' controls) or F (all other controls) of each draw and year. All scenarios use the same draws, recruitment innovations
#' and implementation errors (common random numbers), so they differ only by their controls.
#' @param fit a `flacc_fit` with `sdrep` (for draws; otherwise MLE only).
#' @param fwdctrl a control data.frame or a (named) list of them, one per scenario.
#' @param ndraws number of draws (1: MLE only).
#' @param rec "sr" or "geomean".
#' @param recdev "ar1", "iid" or "none".
#' @param nsq years for the status quo and default years of selectivity and fleet mix.
#' @param sel.years years of selectivity and fleet F shares (default the last `nsq`).
#' @param rec.years years of the geometric mean and of rho (default all years with estimated deviations).
#' @param shares optional fleet F shares (named by fleet) instead of the mean of `sel.years`.
#' @param sigR recruitment SD (default the fitted value of each draw).
#' @param rho autocorrelation of the projected deviations: `NULL` (default, see Details), `"draws"` or a number.
#' @param impl.cv CV of the implementation error on catch or F (default 0: none).
#' @param hcr `list(btrigger = 0.5)`: Btrigger as a fraction of SSBmsy for `"HCR"` and `"Fadv"` (GFCM: Btrigger = Bpa =
#'   0.5 Btgt).
#' @param target `NULL` (MSY) or the SSB/SSB0 proxy of the target, e.g. 0.35 (see [flacc_eqcurves()]).
#' @param seed random seed.
#' @param parallel compute the draws (state, biology and reference points of each, the costly step) in parallel with
#'   `foreach` and `%dofuture%` (packages future, doFuture, foreach) under the current `future::plan()`, e.g.
#'   `future::plan(future::multisession, workers = 4)`; works on every OS and gives the same results as sequential.
#' @return object of class `flacc_proj`: `ts` (scenario, year, quant, est, lci, uci, p.above), `iter` (draw x year
#'   matrices by scenario), `hist` (the assessment years with intervals from the same draws), `scenarios`, `status`,
#'   `refpts` (draw medians), `ctrl` and settings.
#' @seealso [flacc_project()], [plot_flacc_projection()], [flacc_fwdtable()]
#' @export
flacc_fwd <- function(fit, fwdctrl, ndraws = 500, rec = c("sr", "geomean"), recdev = c("ar1", "iid", "none"), nsq = 3,
                      sel.years = NULL, rec.years = NULL, shares = NULL, sigR = NULL, rho = NULL, impl.cv = 0,
                      hcr = list(btrigger = 0.5), target = NULL, seed = 123, parallel = FALSE) {
  rec <- match.arg(rec); recdev <- match.arg(recdev)
  fit <- flacc_obj(fit); obj <- fit$obj; s <- fit$setup; yrs <- fit$data$years; y0 <- max(yrs)
  if (is.data.frame(fwdctrl)) fwdctrl <- list(fwdctrl)
  ctrl <- lapply(fwdctrl, fwd_check_ctrl, y0 = y0)
  lab <- names(ctrl); if (is.null(lab)) lab <- rep("", length(ctrl))
  lab[lab == ""] <- vapply(ctrl[lab == ""], fwd_label, ""); lab <- make.unique(lab); names(ctrl) <- lab
  py <- ctrl[[1]]$year; np <- length(py)
  if (any(vapply(ctrl, function(cc) !identical(cc$year, py), TRUE))) stop("all controls must cover the same years")
  sel.years <- sel.years %||% utils::tail(yrs, nsq)
  ron <- s$rec_on %||% rep(TRUE, length(yrs))
  rho.years <- rec.years                     # rho from these years if given, else from the informative deviations
  rec.years <- rec.years %||% yrs[ron]
  # draws
  set.seed(seed)
  # fixed effects only, or (random-effect deviations) the joint fixed and random effects
  re <- length(obj$env$random) > 0; joint <- re
  full <- obj$env$last.par.best                        # with random effects, draws are full parameter vectors
  mu <- if (re) full else fit$opt$par
  pars <- list(mu)
  if (ndraws > 1) {
    if (is.null(fit$sdrep)) { warning("no sdreport: MLE only"); ndraws <- 1 }
    else {
      V <- if (re) tryCatch({
        sj <- RTMB::sdreport(obj, fit$opt$par, getJointPrecision = TRUE)
        Q <- as.matrix(sj$jointPrecision); if (nrow(Q) != length(mu)) stop("joint precision size"); solve(Q)   # same order as last.par
      }, error = function(e) { warning("joint precision failed (", conditionMessage(e), "): random effects at their modes",
                                       call. = FALSE); NULL }) else fit$sdrep$cov.fixed
      if (re && is.null(V)) { joint <- FALSE; V <- fit$sdrep$cov.fixed }
      fx <- if (re && !joint) setdiff(seq_along(full), obj$env$random) else seq_along(mu)
      L <- tryCatch(chol_draws(V), error = function(e) NULL)
      if (is.null(L)) {
        warning("no finite covariance (Hessian): parameters at the MLE in every draw; only recruitment varies",
                call. = FALSE)
        pars <- rep(list(mu), ndraws)
      } else {
        Z <- matrix(stats::rnorm(length(fx) * (ndraws - 1)), ndraws - 1)
        for (i in 2:ndraws) { pi <- mu; pi[fx] <- as.numeric(mu[fx] + crossprod(L, Z[i - 1, ])); pars[[i]] <- pi }
      }
    }
  }
  # state, biology and reference points of each draw: the costly step, in parallel chunks with parallel = TRUE (each
  # worker rebuilds the RTMB object once; the draws are made above, so the results equal the sequential ones)
  dr <- if (isTRUE(parallel) && length(pars) > 1) {
    flacc_need_future()
    `%dofuture%` <- doFuture::`%dofuture%`
    lean <- fit; lean$obj <- NULL
    nw <- max(1, min(length(pars), future::nbrOfWorkers()))
    chunks <- split(seq_along(pars), cut(seq_along(pars), nw, labels = FALSE))
    rs <- get(".Random.seed", envir = globalenv())       # the draws use no random numbers: keep the main stream as
    on.exit(assign(".Random.seed", rs, envir = globalenv()), add = TRUE)   # sequential (same recruitment, same results)
    res <- foreach::foreach(ii = chunks, .options.future = list(seed = TRUE, packages = "FLacc")) %dofuture% {
      g <- flacc_obj(lean)
      lapply(pars[ii], fwd_one_draw, fit = g, re = re, sel.years = sel.years, rec.years = rec.years, shares = shares,
             target = target)
    }
    assign(".Random.seed", rs, envir = globalenv())
    unlist(res, recursive = FALSE)
  } else lapply(pars, fwd_one_draw, fit = fit, re = re, sel.years = sel.years, rec.years = rec.years, shares = shares,
                target = target)
  ok <- !vapply(dr, is.null, TRUE)
  if (!ok[1]) stop("the MLE draw failed")
  if (any(!ok)) message("flacc_fwd: ", sum(!ok), " of ", length(dr), " draws dropped (invalid state)")
  dr <- dr[ok]; nd <- length(dr)
  # autocorrelation of the deviations: rho = NULL takes the model's rho when it is estimated (each draw its own) or fixed
  # at a non-zero value, otherwise the external estimate of the informative MLE deviations (flacc_rho(), Johnson et al.
  # 2016); "draws" the external estimate of each draw's deviations (its uncertainty carried into the forecast); or a
  # number. Innovations are shared by all scenarios (common random numbers).
  d1 <- dr[[1]]
  st0 <- fit$settings; model_rho <- isTRUE(st0$est_rho) || (st0$rho_R %||% 0) != 0
  rho_src <- if (recdev != "ar1") "none" else if (is.numeric(rho)) "given" else if (identical(rho, "draws")) "draws" else
    if (model_rho) "model" else "external"
  rho_ext <- if (rho_src %in% c("external", "draws")) flacc_rho(fit, years = rho.years) else NULL
  rho_v <- switch(rho_src, none = rep(0, nd), given = rep(rho[1], nd), model = vapply(dr, function(d) d$rho, 0),
                  external = rep(rho_ext$rho, nd),
                  draws = vapply(dr, function(d) { dv <- d$rdev; if (length(dv) != length(yrs)) return(rho_ext$rho)
                    flacc_rho(fit, years = rho_ext$years, rdev = dv)$rho }, 0))
  rho_v <- pmax(pmin(rho_v, 0.99), -0.99)
  sg_v <- if (!is.null(sigR)) rep(sigR, nd) else vapply(dr, function(d) d$sigR, 0)
  sg <- sg_v[1]
  eps <- matrix(stats::rnorm(nd * np), nd, np)
  last_dev <- vapply(dr, function(d) { v <- d$rdev; if (length(v) == length(yrs)) { k <- max(which(ron)); v[k] } else utils::tail(v, 1) }, 0)
  devs <- matrix(0, nd, np)
  if (recdev != "none") {
    prev <- if (recdev == "ar1") last_dev else rep(0, nd)
    for (t in seq_len(np)) { devs[, t] <- rho_v * prev + sqrt(1 - rho_v^2) * sg_v * eps[, t]; prev <- devs[, t] }
  }
  bias_v <- if (rec == "sr" && recdev != "none") 0.5 * sg_v^2 else rep(0, nd)
  # implementation error: lognormal multipliers (mean 1) on the catch or F of each draw and year, shared by the scenarios
  impl <- if (impl.cv > 0) exp(impl.cv * matrix(stats::rnorm(nd * np), nd, np) - impl.cv^2 / 2) else matrix(1, nd, np)
  ages <- fit$data$biol$ages; ra <- row_ages(fit); fr <- flacc_fbar_ages(fit); ia <- ages >= fr[1] & ages <= fr[2]
  Csq_obs <- mean(utils::tail(rowSums(fit$data$C), nsq))
  # one scenario
  btr <- hcr$btrigger %||% 0.5
  # GFCM advice rule (FLRef applyAR(), bmin = 0): Fadv = Fmsy x min(1, SSB / Btrigger), with SSB the median over draws
  # at the start of the first Fadv year (projected under the controls of the years before), Btrigger as a fraction of
  # SSBmsy (MLE), and Fadv then fixed for the following years
  run <- function(cc, upto = NULL, fadv = NULL) {
    if (is.null(fadv) && is.null(upto) && any(cc$quant == "Fadv")) {
      t1 <- which(cc$quant == "Fadv")[1]
      S1 <- run(cc, upto = t1)
      fadv <- min(1, stats::median(S1) / (btr * dr[[1]]$rp[["SSBmsy"]]))
      attr(fadv, "ssb") <- stats::median(S1); attr(fadv, "year") <- py[t1]
    }
    q <- c("SSB", "SSB/SSB0", "SSB/SSBmsy", "Rec", "Catch", "F", "Fbar", "F/Fmsy", "B")
    out <- stats::setNames(lapply(q, function(k) matrix(NA_real_, nd, np, dimnames = list(NULL, py))), q)
    Sup <- numeric(nd); nstop <- 0L
    for (i in seq_len(nd)) {
      d <- dr[[i]]; N <- d$N1; rp <- d$rp
      Fsq <- mean(utils::tail(rowSums(d$Fyear), nsq))
      for (t in seq_len(np)) {
        S <- sum(N * d$wt * d$mat)
        Rt <- (if (rec == "sr") fwd_srf(S, d) else d$gm) * exp(devs[i, t] - bias_v[i])
        N[d$age0] <- Rt * d$wb; S <- sum(N * d$wt * d$mat)
        if (!is.finite(S)) { nstop <- nstop + 1L; break }   # non-finite state: the rest of this draw stays NA
        if (!is.null(upto) && t == upto) { Sup[i] <- S; break }
        v <- cc$value[t]
        st0 <- fwd_step(1, N, d, ia, ra, ages)
        F <- switch(cc$quant[t], F = v, Fbar = v / st0$fbar_u, Fmsy = v * rp[["Fmsy"]], Ftgt = v * d1$rp[["Fmsy"]], Fsq = v * Fsq,
                    HCR = v * rp[["Fmsy"]] * min(1, S / (btr * rp[["SSBmsy"]])), Fadv = v * fadv * d1$rp[["Fmsy"]],
                    Catch = fwd_solveC(v * impl[i, t], N, d, ia, ra, ages), Csq = fwd_solveC(v * Csq_obs * impl[i, t], N, d, ia, ra, ages))
        if (!cc$quant[t] %in% c("Catch", "Csq")) F <- F * impl[i, t]
        if (!is.finite(F)) { nstop <- nstop + 1L; break }
        stp <- fwd_step(F, N, d, ia, ra, ages)
        out$SSB[i, t] <- S; out$`SSB/SSB0`[i, t] <- S / rp[["SSB0"]]; out$`SSB/SSBmsy`[i, t] <- S / rp[["SSBmsy"]]
        out$Rec[i, t] <- Rt; out$Catch[i, t] <- stp$C; out$F[i, t] <- F; out$Fbar[i, t] <- stp$Fbar
        out$`F/Fmsy`[i, t] <- F / rp[["Fmsy"]]; out$B[i, t] <- sum(N * d$wt)
        N <- stp$next_N
      }
    }
    if (!is.null(upto)) return(Sup)
    if (nstop) message("flacc_fwd: ", nstop, " of ", nd, " draws stopped early (non-finite state); their later years are NA")
    attr(out, "fadv") <- fadv
    out
  }
  iter <- lapply(ctrl, run)
  # assessment years from the same draws (F/Fmsy and SSB/SSBmsy with each draw's reference points)
  hq <- list(SSB = t(vapply(dr, function(d) d$SSB, numeric(length(yrs)))),
             Rec = t(vapply(dr, function(d) d$R, numeric(length(yrs)))),
             F = t(vapply(dr, function(d) rowSums(d$Fyear), numeric(length(yrs)))),
             Catch = t(vapply(dr, function(d) rowSums(d$Cpred), numeric(length(yrs)))))
  hq$`SSB/SSB0` <- hq$SSB / vapply(dr, function(d) d$rp[["SSB0"]], 0)
  hq$`SSB/SSBmsy` <- hq$SSB / vapply(dr, function(d) d$rp[["SSBmsy"]], 0)
  hq$`F/Fmsy` <- hq$F / vapply(dr, function(d) d$rp[["Fmsy"]], 0)
  fbh <- flacc_fbar(fit); hq$Fbar <- matrix(fbh$Fbar, 1)   # MLE only
  # history: est = MLE; projections: est = median of the draws (the MLE draw has its own random recruitment)
  qs <- function(m, yy, mle) { m <- matrix(m, ncol = length(yy)); z <- apply(m, 2, stats::quantile, c(0.025, 0.5, 0.975), na.rm = TRUE)
    if (nrow(m) == 1) z[] <- rep(m[1, ], each = 3); if (mle) z[2, ] <- m[1, ]; z }
  mk <- function(lst, yy, scen) do.call(rbind, lapply(names(lst), function(k) { z <- qs(lst[[k]], yy, scen == "history")
    data.frame(scenario = scen, year = yy, quant = k, est = z[2, ], lci = z[1, ], uci = z[3, ],
               p.above = if (k %in% c("SSB/SSBmsy", "F/Fmsy")) colMeans(matrix(lst[[k]], ncol = length(yy)) > 1, na.rm = TRUE) else NA) }))
  ts <- do.call(rbind, lapply(names(iter), function(sc) mk(iter[[sc]], py, sc)))
  hist <- mk(hq, yrs, "history")
  rpm <- apply(do.call(rbind, lapply(dr, function(d) d$rp)), 2, stats::median)
  last <- lapply(ctrl, function(cc) cc[nrow(cc), ])
  sc <- data.frame(label = lab, quant = vapply(last, function(z) z$quant, ""), value = vapply(last, function(z) z$value, 0), row.names = NULL)
  tac <- vapply(ctrl, function(cc) { k <- which(cc$quant != cc$quant[1] | cc$value != cc$value[1]); if (length(k)) cc$year[k[1]] else NA }, 0)
  tac <- if (all(is.na(tac))) py[1] else min(tac, na.rm = TRUE)
  fadv <- Filter(Negate(is.null), lapply(iter, function(x) { a <- attr(x, "fadv"); if (is.null(a)) NULL else
    c(mult = as.numeric(a), SSB = attr(a, "ssb"), year = attr(a, "year"), Btrigger = btr * d1$rp[["SSBmsy"]],
      Fadv_Fbar = as.numeric(a) * flacc_eq_fbar_flr(fit, d1, d1$rp[["Fmsy"]])) }))
  structure(list(ts = ts, hist = hist, iter = iter, scenarios = sc, fadv = fadv, ctrl = ctrl, tac.year = tac, last.year = y0,
                 target = target,
                 refpts = c(rpm, Fmsy_MLE = d1$rp[["Fmsy"]], SSBmsy_MLE = d1$rp[["SSBmsy"]]),
                 status = list(year = y0, `SSB/SSBmsy` = hq$`SSB/SSBmsy`[, length(yrs)], `F/Fmsy` = hq$`F/Fmsy`[, length(yrs)]),
                 settings = list(ndraws = nd, rec = rec, recdev = recdev, rho = stats::median(rho_v), rho.source = rho_src,
                                 rho.draws = if (stats::sd(rho_v) > 0) rho_v, rho.years = rho_ext$years, joint = joint,
                                 impl.cv = impl.cv, sigR = sg, nsq = nsq, sel.years = sel.years,
                                 rec.years = rec.years, shares = d1$sh, fbar_ages = fr, Csq = Csq_obs,
                                 Fsq = mean(utils::tail(rowSums(d1$Fyear), nsq)), hcr = hcr)),
            class = "flacc_proj")
}

#' Forecast scenarios of a FLacc fit
#'
#' Constant F/Fmsy (default) or constant catch scenarios, optionally after intermediate years at status quo F or catch,
#' as JABBA3's `jb3_project()`; a wrapper around [flacc_fwd()].
#' @param fit a `flacc_fit`.
#' @param fmsy F/Fmsy multipliers, one scenario each.
#' @param catch alternatively, constant catches.
#' @param scenarios alternatively, a named list of `c(quant = value)`, e.g. `list(Fmsy = c(Fmsy = 1), Fsq = c(Fsq = 1),
#'   "TAC 2000" = c(Catch = 2000))`.
#' @param nyears projection years (including intermediate years).
#' @param imp.years intermediate years before the scenarios.
#' @param imp "Fsq" or "Csq" in the intermediate years; `imp.value` its multiplier (or catch for "Catch").
#' @param ... further arguments of [flacc_fwd()].
#' @return a `flacc_proj`.
#' @export
flacc_project <- function(fit, fmsy = c(0, 0.5, 0.75, 1, 1.25), catch = NULL, scenarios = NULL, nyears = 10,
                          imp.years = 0, imp = c("Fsq", "Csq", "Catch"), imp.value = 1, ...) {
  imp <- match.arg(imp); y0 <- max(fit$data$years); py <- y0 + seq_len(nyears)
  if (is.null(scenarios)) {
    scenarios <- if (!is.null(catch)) lapply(catch, function(v) c(Catch = v)) else lapply(fmsy, function(v) c(Fmsy = v))
    names(scenarios) <- if (!is.null(names(catch %||% fmsy))) names(catch %||% fmsy) else
      if (!is.null(catch)) paste("Catch", format(catch, big.mark = ",")) else paste0(fmsy, " Fmsy")
  }
  ctrl <- lapply(scenarios, function(z) data.frame(year = py, value = c(rep(imp.value, imp.years), rep(z[[1]], nyears - imp.years)),
                                                    quant = c(rep(imp, imp.years), rep(names(z)[1], nyears - imp.years))))
  flacc_fwd(fit, ctrl, ...)
}

#' Forecast table
#'
#' One row per scenario, as JABBA3's `jb3_fwdtable()` (medians over draws): catch, F/Fmsy and Fbar in the evaluation year, SSB/SSBmsy and
#' SSB/SSB0 at the start of the following year, the change in SSB, and the probabilities of SSB above limit, threshold
#' and target.
#' @param proj a `flacc_proj`.
#' @param eval.yr evaluation (TAC) year (default the TAC year of the projection).
#' @param blim,bthr limit and threshold as fractions of SSBmsy (defaults 0.3 and 0.5, as JABBA3; give
#'   `blim = c(SSB0 = 0.2)` for a fraction of SSB0).
#' @param digits rounding.
#' @param type `"jabba3"` (default) or `"gfcm"`: the GFCM Type 1 fishing-opportunities table (FLRef `fwd2type1()`).
#' @return data frame.
#' @export
flacc_fwdtable <- function(proj, eval.yr = NULL, blim = 0.3, bthr = 0.5, digits = 3, type = c("jabba3", "gfcm")) {
  type <- match.arg(type)
  py <- as.numeric(colnames(proj$iter[[1]]$SSB)); eval.yr <- eval.yr %||% proj$tac.year; evalB <- eval.yr + 1
  if (!evalB %in% py) stop("projection too short: SSB in ", evalB, " needed")
  j <- match(eval.yr, py); jb <- match(evalB, py)
  rel <- function(it, b) if (!is.null(names(b)) && names(b)[1] == "SSB0") it$`SSB/SSB0`[, jb] / b[[1]] else it$`SSB/SSBmsy`[, jb] / b[[1]]
  df <- do.call(rbind, lapply(names(proj$iter), function(sc) { it <- proj$iter[[sc]]
    md <- function(x) stats::median(x, na.rm = TRUE)
    data.frame(Basis = sc, C = round(md(it$Catch[, j]), max(0, digits - 3)), Ff = round(md(it$`F/Fmsy`[, j]), digits),
               Fbar = round(md(it$Fbar[, j]), digits), B = round(md(it$`SSB/SSBmsy`[, jb]), digits), B0 = round(md(it$`SSB/SSB0`[, jb]), digits),
               dB = round(100 * (md(it$SSB[, jb]) / md(it$SSB[, j]) - 1), 1),
               PBlim = round(100 * mean(rel(it, blim) > 1), 1), PBpa = round(100 * mean(rel(it, bthr) > 1), 1),
               PBtgt = round(100 * mean(it$`SSB/SSBmsy`[, jb] > 1), 1)) }))
  names(df) <- c("Basis", paste("Catch", eval.yr), paste("F/Fmsy", eval.yr), paste("Fbar", eval.yr), paste("SSB/SSBmsy", evalB),
                 paste("SSB/SSB0", evalB), "SSB change %", "P(SSB>Blim) %", "P(SSB>Bpa) %", "P(SSB>SSBmsy) %")
  names(df) <- fwd_tgtlab(names(df), proj)
  rownames(df) <- NULL
  if (type == "gfcm") {
    # FLRef fwd2type1(): Basis, catch and Fbar in the advice year, SSB at the start of the next, change, P(SSB < Blim)
    df <- data.frame(df[[1]], df[[2]], df[[4]], round(vapply(names(proj$iter), function(sc) stats::median(proj$iter[[sc]]$SSB[, jb]), 0)),
                     df[[7]], round(100 - df[[8]], 1))
    names(df) <- c("Basis", paste0("C_", eval.yr), paste0("Fbar_", eval.yr), paste0("SSB_", evalB), "SSB_change %", "P(SSB<Blim) %")
    rownames(df) <- NULL
  }
  df
}

#' Plot forecasts
#'
#' History (grey, MLE with 95% interval from the same draws) and scenarios (coloured, medians and 95% intervals of the draws), with reference lines, as
#' JABBA3's `jbplot_projection()`.
#' @param proj a `flacc_proj`.
#' @param type panels, any of "SSB/SSBmsy", "F/Fmsy", "Catch", "SSB", "SSB/SSB0", "Rec", "F", "Fbar", "B".
#' @param nyears assessment years shown.
#' @param bthr,blim threshold and limit lines as fractions of SSBmsy (NULL to omit).
#' @return a ggplot.
#' @export
plot_flacc_projection <- function(proj, type = c("SSB/SSBmsy", "F/Fmsy", "Catch", "Rec"), nyears = 15, bthr = c(Bpa = 0.5),
                                  blim = c(Blim = 0.3)) {
  y0 <- proj$last.year
  ft <- proj$hist[proj$hist$quant %in% type & proj$hist$year > y0 - nyears, ]
  pr <- proj$ts[proj$ts$quant %in% type, ]
  sc <- unique(pr$scenario)
  cols <- stats::setNames(flacc_sscol(length(sc)), sc)
  last <- do.call(rbind, lapply(sc, function(s) { x <- ft[ft$year == y0, ]; x$scenario <- s; x }))
  pr <- rbind(last[, names(pr)], pr); pr$scenario <- factor(pr$scenario, levels = sc)
  # guard against exploding intervals (catch scenarios in draws with little biomass), as JABBA3
  mx <- stats::ave(c(ft$est, pr$est), c(as.character(ft$quant), as.character(pr$quant)), FUN = function(x) max(abs(x), na.rm = TRUE))
  pr$uci <- pmin(pr$uci, 3 * mx[nrow(ft) + seq_len(nrow(pr))])
  ft$quant <- factor(ft$quant, levels = type); pr$quant <- factor(pr$quant, levels = type)
  refs <- data.frame(quant = c("SSB/SSBmsy", "F/Fmsy", "SSB/SSB0"), value = c(1, 1, proj$refpts[["SSBmsy"]] / proj$refpts[["SSB0"]]),
                     name = c("SSBmsy", "Fmsy", "SSBmsy"), col = "darkgreen")
  if (!is.null(bthr)) refs <- rbind(refs, data.frame(quant = "SSB/SSBmsy", value = bthr[[1]], name = names(bthr)[1] %||% "Bpa", col = "darkorange"))
  if (!is.null(blim)) refs <- rbind(refs, data.frame(quant = "SSB/SSBmsy", value = blim[[1]], name = names(blim)[1] %||% "Blim", col = "red"))
  refs <- rbind(refs, data.frame(quant = c("Catch", "SSB", "F"), value = proj$refpts[c("MSY", "SSBmsy", "Fmsy")],
                                 name = c("MSY", "SSBmsy", "Fmsy"), col = "darkgreen"))
  refs <- refs[refs$quant %in% type, ]; refs$quant <- factor(refs$quant, levels = type)
  # SSB/SSB0 proxy target: Btgt and Ftgt in the labels
  lv <- fwd_tgtlab(type, proj); refs$name <- fwd_tgtlab(refs$name, proj)
  if (!is.null(proj$target)) refs$name[refs$name == "MSY"] <- "Y(Ftgt)"
  ft$quant <- factor(fwd_tgtlab(as.character(ft$quant), proj), levels = lv)
  pr$quant <- factor(fwd_tgtlab(as.character(pr$quant), proj), levels = lv)
  refs$quant <- factor(fwd_tgtlab(as.character(refs$quant), proj), levels = lv)
  ggplot2::ggplot(mapping = ggplot2::aes(.data$year, .data$est)) +
    ggplot2::geom_ribbon(data = ft, ggplot2::aes(ymin = .data$lci, ymax = .data$uci), fill = "grey80") +
    ggplot2::geom_line(data = ft, linewidth = 0.7) +
    ggplot2::geom_ribbon(data = pr, ggplot2::aes(ymin = .data$lci, ymax = .data$uci, fill = .data$scenario), alpha = 0.1) +
    ggplot2::geom_line(data = pr, ggplot2::aes(colour = .data$scenario), linewidth = 0.7) +
    ggplot2::geom_hline(data = refs, ggplot2::aes(yintercept = .data$value), colour = refs$col, linetype = 2, linewidth = 0.4) +
    ggplot2::geom_text(data = refs, ggplot2::aes(x = y0 - nyears + 1, y = .data$value, label = .data$name), colour = refs$col,
                       hjust = 0, vjust = -0.3, size = 2.5, inherit.aes = FALSE) +
    ggplot2::geom_vline(xintercept = c(y0, if (proj$tac.year > y0 + 1) proj$tac.year - 1), linetype = 3) +
    ggplot2::scale_colour_manual(values = cols) + ggplot2::scale_fill_manual(values = cols) +
    ggplot2::facet_wrap(~quant, scales = "free_y", ncol = 1) + ggplot2::expand_limits(y = 0) +
    ggplot2::labs(x = "Year", y = NULL, colour = NULL, fill = NULL) + ggplot2::theme_bw() +
    ggplot2::theme(legend.position = "bottom", strip.background = ggplot2::element_blank())
}

#' @export
print.flacc_proj <- function(x, ...) {
  st <- x$settings
  cat("FLacc forecast:", length(x$iter), "scenarios,", st$ndraws, "draws, years", paste(range(as.numeric(colnames(x$iter[[1]]$SSB))), collapse = "-"), "\n")
  cat("recruitment:", st$rec, "with", st$recdev, "deviations (rho", round(st$rho, 2), ", sigR", round(st$sigR, 2), ")\n")
  cat("selectivity and fleet shares: mean of", paste(range(st$sel.years), collapse = "-"), "; Fbar ages", paste(st$fbar_ages, collapse = "-"), "\n")
  print(flacc_fwdtable(x))
  invisible(x)
}

# labels for a proxy target: SSBmsy -> Btgt, Fmsy -> Ftgt
fwd_tgtlab <- function(x, proj) if (is.null(proj$target)) x else gsub("Fmsy", "Ftgt", gsub("SSBmsy", "Btgt", x))

#' Kobe II strategy matrix of a FLacc forecast
#'
#' Probabilities by scenario (rows) and projection year (columns), as JABBA3's `jb3_kobematrix_gfcm()` and
#' `jb3_kobematrix()`. GFCM format (`type = "gfcm"`): (a) P(F < Ftgt and SSB > Btgt), the green Kobe quadrant,
#' (b) P(SSB > Bthr) and (c) the risk P(SSB < Blim). ICCAT format (`type = "iccat"`): P(F < Ftgt), P(SSB > Btgt) and both.
#' Each draw is compared with its own reference points (Fmsy and SSBmsy, or Ftgt and Btgt with `target` in
#' [flacc_fwd()]); SSB is at the start of the year and F is the F of the year. Use absolute F options (`"Ftgt"`,
#' `"F"`, `"Fbar"`, `"Fsq"`, `"Fadv"`) rather than `"Fmsy"` multipliers, which make P(F < Ftgt) 0 or 100%.
#' @param proj a `flacc_proj`.
#' @param years projection years (default all).
#' @param btgt,ftgt,bthr,blim reference points as multiples of the target (Btgt, Ftgt).
#' @param type `"gfcm"` or `"iccat"`.
#' @param percent probabilities in percent (integers).
#' @return a list of data.frames (scenario, one column per year), class `flacc_k2sm`.
#' @export
flacc_kobematrix <- function(proj, years = NULL, btgt = 1, ftgt = 1, bthr = 0.5, blim = 0.25, type = c("gfcm", "iccat"),
                             percent = TRUE) {
  type <- match.arg(type)
  py <- as.numeric(colnames(proj$iter[[1]]$SSB)); years <- years %||% py; j <- match(years, py)
  if (anyNA(j)) stop("years not in the projection: ", paste(years[is.na(j)], collapse = ", "))
  B <- if (is.null(proj$target)) "SSBmsy" else "Btgt"; Fn <- if (is.null(proj$target)) "Fmsy" else "Ftgt"
  one <- function(f) {
    m <- t(vapply(proj$iter, function(it) colMeans(f(it$`SSB/SSBmsy`[, j, drop = FALSE], it$`F/Fmsy`[, j, drop = FALSE] - 1e-8), na.rm = TRUE),
                  numeric(length(j))))
    m <- if (percent) round(100 * m) else round(m, 3)
    out <- data.frame(scenario = names(proj$iter), matrix(m, nrow = length(proj$iter)), check.names = FALSE)
    names(out) <- c("scenario", years)
    out
  }
  bl <- function(x, n) if (x == 1) n else paste0(x, " ", n)
  if (type == "gfcm") {
    out <- list(one(function(b, f) b > btgt & f < ftgt), one(function(b, f) b > bthr), one(function(b, f) b < blim))
    names(out) <- c(sprintf("F < %s and SSB > %s", bl(ftgt, Fn), bl(btgt, B)), sprintf("SSB > Bthr (%s)", bl(bthr, B)),
                    sprintf("SSB < Blim (%s)", bl(blim, B)))
    rk <- c(FALSE, FALSE, TRUE)
  } else {
    out <- list(one(function(b, f) f < ftgt), one(function(b, f) b > btgt), one(function(b, f) b > btgt & f < ftgt))
    names(out) <- c(sprintf("F < %s", bl(ftgt, Fn)), sprintf("SSB > %s", bl(btgt, B)), sprintf("F < %s and SSB > %s", bl(ftgt, Fn), bl(btgt, B)))
    rk <- c(FALSE, FALSE, FALSE)
  }
  structure(out, class = c("flacc_k2sm", "list"), risk = rk, percent = percent)
}

#' @export
print.flacc_k2sm <- function(x, ...) {
  for (i in seq_along(x)) {
    cat(letters[i], ") Probability that ", names(x)[i], if (isTRUE(attr(x, "percent"))) " (%)", "\n", sep = "")
    print(as.data.frame(x[[i]]), row.names = FALSE); cat("\n")
  }
  invisible(x)
}

#' Plot a Kobe II strategy matrix
#'
#' Tiles by scenario and year with the probabilities printed, as JABBA3's `jbplot_kobematrix()`. With
#' `colours = "kobe"` probabilities are shaded red (below 50%) to green (90% or more) and risks the other way round
#' (green below 5%, red 50% or more); `"grey"` shades darker for higher values.
#' @param x output of [flacc_kobematrix()] or a `flacc_proj` (then passed to it with `...`).
#' @param colours `"kobe"` or `"grey"`.
#' @param size text size.
#' @param ... passed to [flacc_kobematrix()].
#' @return a ggplot.
#' @export
plot_flacc_kobematrix <- function(x, colours = c("kobe", "grey"), size = 3, ...) {
  colours <- match.arg(colours)
  k <- if (inherits(x, "flacc_k2sm")) x else flacc_kobematrix(x, ...)
  pc <- isTRUE(attr(k, "percent")); rk <- attr(k, "risk")
  df <- do.call(rbind, lapply(seq_along(k), function(i) {
    d <- k[[i]]; yr <- names(d)[-1]; v <- unlist(d[-1]); if (!pc) v <- 100 * v
    data.frame(row = rep(d$scenario, length(yr)), year = rep(yr, each = nrow(d)), p = as.numeric(v),
               panel = paste0(letters[i], ") P(", names(k)[i], ")"), risk = rk[i])
  }))
  df$row <- factor(df$row, levels = rev(k[[1]]$scenario)); df$year <- factor(df$year, levels = names(k[[1]])[-1])
  df$panel <- factor(df$panel, levels = unique(df$panel))
  # classes as JABBA3: probabilities 0-50-60-70-80-90-100, risks 0-5-10-20-30-40-50-100
  br <- c(0, 50, 60, 70, 80, 90, Inf); rbr <- c(0, 5, 10, 20, 30, 40, 50, Inf)
  df$cls <- ifelse(df$risk, (as.numeric(cut(df$p, rbr, right = FALSE)) - 1) / (length(rbr) - 2),
                   (as.numeric(cut(df$p, br, right = FALSE)) - 1) / (length(br) - 2))
  kc <- grDevices::colorRampPalette(c("#d7191c", "#fdae61", "#ffffbf", "#a6d96a", "#1a9641"))(101)
  gr <- grDevices::grey(seq(1, 0.35, length.out = 101))
  good <- ifelse(df$risk, 1 - df$cls, df$cls)
  fill <- if (colours == "kobe") kc[1 + round(100 * good)] else gr[1 + round(100 * df$cls)]
  txt <- if (colours == "grey") ifelse(df$cls > 0.6, "white", "black") else "black"
  ggplot2::ggplot(df, ggplot2::aes(.data$year, .data$row)) +
    ggplot2::geom_tile(fill = fill, colour = "grey60") +
    ggplot2::geom_text(ggplot2::aes(label = paste0(round(.data$p), "%")), colour = txt, size = size) +
    ggplot2::facet_wrap(~panel, ncol = 1, scales = "free_y") +
    ggplot2::scale_x_discrete(position = "top", expand = c(0, 0)) + ggplot2::scale_y_discrete(expand = c(0, 0)) +
    ggplot2::labs(x = NULL, y = NULL) + ggplot2::theme_bw() +
    ggplot2::theme(panel.grid = ggplot2::element_blank(), strip.background = ggplot2::element_blank(),
                   strip.text = ggplot2::element_text(hjust = 0, face = "bold"))
}

# one projected year of a seasonal model: F x fleet share x seasonal pattern, catch (yield) over the seasons, sex change
# at the start of each season and on ageing (as the model's dynamics)
fwd_step_seasonal <- function(F, N, d, ia, ra, ages) {
  s <- d$s; nse <- s$nse; dur <- s$sdur %||% rep(1 / nse, nse); nf <- length(d$sh)
  C <- 0; nn <- N
  for (q in seq_len(nse)) {
    Z <- as.numeric(d$eqs$M[[q]]); for (f in seq_len(nf)) Z <- Z + F * d$sh[f] * d$pat[q, f] * as.numeric(d$eqs$vz[[q]][[f]])
    for (f in seq_len(nf)) C <- C + sum(F * d$sh[f] * d$pat[q, f] * as.numeric(d$eqs$yv[[q]][[f]]) / Z * nn * (1 - exp(-Z * dur[q])))
    nn <- nn * exp(-Z * dur[q])
    if (q < nse && !is.null(d$sc) && isTRUE(d$sc$seasonal)) nn <- sc_apply(nn, d$sc)
  }
  fbar_u <- mean(f_at_age(d$vz, N, ra, ages)[ia])
  nxt <- nn[d$src]; nxt[d$plus_pos] <- nxt[d$plus_pos] + nn[d$plus_pos]; nxt <- sc_apply(nxt, d$sc); nxt[d$age0] <- 0
  list(C = C, Fbar = F * fbar_u, fbar_u = fbar_u, next_N = nxt)
}
