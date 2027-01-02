# Equilibrium per-recruit and reference points (FLicc conventions) and FLR outputs.

# numeric equilibrium numbers per recruit (plain R, same as eq_npr)
eq_npr_num <- function(Z, na, nb, wb, sc = NULL, Zs = NULL) {
  if (!is.null(sc)) return(as.numeric(eq_npr_sc(as.numeric(Z), na, wb, sc, if (is.null(Zs)) NULL else lapply(Zs, as.numeric))))
  n <- numeric(length(Z))
  for (g in seq_len(nb)) {
    r <- (g - 1) * na
    n[r + 1] <- wb[g]
    for (a in 2:na) n[r + a] <- n[r + a - 1] * exp(-Z[r + a - 1])
    n[r + na] <- n[r + na] / (1 - exp(-Z[r + na]))
  }
  n
}

#' Per-recruit curves of a FLacc fit (FLicc `prbrp_flicc()` form)
#'
#' Yield and spawning biomass per recruit over F, with the selectivity of all growth groups and
#' the fleets' F shares averaged over the last `nyears` years. F is the sum of the fleet F's (each
#' at full selectivity at length), as `fit$report$Ftot`.
#'
#' @param fit a `flacc_fit`.
#' @param nyears years over which fleet F shares are averaged.
#' @param Fseq F values.
#' @param fbar also return the total and partial Fbar (by fleet) at the first F of `Fseq`.
#' @return list with `Fseq`, `YPR`, `SBPR`, `spr0` (as FLicc `prbrp_flicc()`; plain numbers).
#' @export
flacc_prbrp <- function(fit, nyears = 3, Fseq = seq(0, 3, by = 0.01), fbar = FALSE) {
  s <- fit$setup; b <- fit$data$biol; r <- fit$report
  ny <- s$ny; yy <- (ny - nyears + 1):ny
  Fm <- if (!is.null(r$Fyear)) r$Fyear else exp(matrix((fit$par %||% fit$obj$env$parList(fit$opt$par))$log_F, ny, s$nf))
  sh <- colMeans(Fm[yy, , drop = FALSE]); sh <- sh / sum(sh)
  vz <- Reduce(`+`, Map(function(v, w) v * w, r$vz, sh))
  M_v <- s$M_v; wt_v <- r$wt_v %||% s$wt_v; mat_v <- r$mat_v %||% s$mat_v; cwt_v <- r$cwt_v %||% s$cwt_v
  if ((s$nse %||% 1) > 1 && !is.null(r$eqs) && !fbar) {
    # seasonal models: the equilibrium year walked season by season (seasonal M, F pattern, sex change)
    pat <- flacc_season_pattern(r, s, yy); fec <- as.numeric((r$wt_v %||% s$wt_v) * (r$mat_v %||% s$mat_v))
    wb <- s$wb %||% s$wg
    pr <- t(vapply(Fseq, function(F) { e <- flacc_eq_seasonal(F, s, r$eqs, sh, pat, fec, wb); c(YPR = e$YPR, SBPR = e$SBPR) }, numeric(2)))
    return(list(Fseq = Fseq, YPR = pr[, "YPR"], SBPR = pr[, "SBPR"], spr0 = pr[1, "SBPR"], vz = vz, shares = sh, pattern = pat))
  }
  # with retention (r$yv): yield = retained catch (landings); Z takes the dead catch (vz)
  yvc <- if (!is.null(r$yv)) Reduce(`+`, Map(function(v, w) v * w, r$yv, sh)) else NULL
  pr <- t(vapply(Fseq, function(F) {
    Z <- M_v + F * vz; n <- eq_npr_num(Z, s$na, s$nb %||% s$ng, s$wb %||% s$wg, s$sc)
    c(YPR = if (is.null(yvc)) sum(F * vz / Z * n * (1 - exp(-Z)) * cwt_v) else sum(F * yvc / Z * n * (1 - exp(-Z))),
      SBPR = sum(n * wt_v * mat_v))
  }, numeric(2)))
  out <- list(Fseq = Fseq, YPR = pr[, "YPR"], SBPR = pr[, "SBPR"], spr0 = pr[1, "SBPR"], vz = vz, shares = sh)
  if (fbar) {   # total and partial Fbar at the (first) F, numbers-weighted at that F's equilibrium
    F <- Fseq[1]; Z <- M_v + F * vz; n <- eq_npr_num(Z, s$na, s$nb %||% s$ng, s$wb %||% s$wg, s$sc)
    ages <- fit$data$biol$ages; ra <- row_ages(fit); fr <- flacc_fbar_ages(fit); ia <- ages >= fr[1] & ages <= fr[2]
    part <- vapply(seq_along(r$vz), function(f) mean(f_at_age(F * sh[f] * r$vz[[f]], n, ra, ages)[ia]), 0)
    out$fbar <- c(sum(part), part)
  }
  out
}

# FLR outputs stored in every fit as fit$flr (time series, catch, indices and length compositions as FLQuants,
# numbers and F at age, an FLStock), as FLicc's FLRreport. Internal: fit_flacc() and flacc_om(); the exported list of
# FLR objects is flacc_flr().
flacc_flr_basic <- function(fit) {
  if (!requireNamespace("FLCore", quietly = TRUE)) stop("FLCore is needed for FLR outputs")
  d <- fit$data; r <- fit$report; s <- fit$setup; b <- d$biol
  yrs <- d$years; ny <- length(yrs); ages <- b$ages; na <- s$na; ns <- s$ns %||% 1
  unames <- if (ns == 2) c("F", "M") else "unique"
  yq <- function(v, units = "NA") FLCore::FLQuant(as.numeric(v), dimnames = list(age = "all", year = yrs), units = units)
  Fm <- if (!is.null(r$Fyear)) r$Fyear else exp(matrix((fit$par %||% fit$obj$env$parList(fit$opt$par))$log_F, ny, s$nf))
  # sum over growth groups by age and sex: array [age, sex]
  sumg <- function(v) apply(array(v, c(na, s$ng, ns)), c(1, 3), sum)
  wt_v <- r$wt_v %||% s$wt_v; cwt_v <- r$cwt_v %||% s$cwt_v; mat_v <- r$mat_v %||% s$mat_v
  arr <- function(f) { a <- array(0, c(na, ny, ns)); for (y in seq_len(ny)) a[, y, ] <- f(y); a }
  Naa <- arr(function(y) sumg(r$Nall[[y]]))
  Faa <- arr(function(y) {
    Fv <- Reduce(`+`, lapply(seq_len(s$nf), function(f) vz_at(r, f, y) * Fm[y, f])); w <- r$Nall[[y]]
    sumg(Fv * w) / pmax(sumg(w), 1e-30)
  })
  nw <- function(v) arr(function(y) { n <- r$Nall[[y]]; sumg(v * n) / pmax(sumg(n), 1e-30) })
  aq <- function(a, units = "NA") FLCore::FLQuant(array(a, c(na, ny, ns, 1, 1, 1)),
                                                  dimnames = list(age = ages, year = yrs, unit = unames), units = units)
  Mq <- array(0, c(na, ny, ns)); for (i in seq_len(ns)) Mq[, , i] <- s$M_v[(i - 1) * na * s$ng + seq_len(na)]
  out <- list(
    ssb = yq(r$SSB), rec = yq(r$R), F = yq(r$Ftot, "f"), ssb_ssb0 = yq(r$SSB / r$SSB0),
    catch.obs = FLCore::FLQuants(stats::setNames(lapply(seq_len(s$nf), function(f) yq(d$C[, f])), d$fleets)),
    catch.pred = FLCore::FLQuants(stats::setNames(lapply(seq_len(s$nf), function(f) yq(r$Cpred[, f])), d$fleets)),
    harvest.fleet = FLCore::FLQuants(stats::setNames(lapply(seq_len(s$nf), function(f) yq(Fm[, f], "f")), d$fleets)),
    index.obs = FLCore::FLQuants(lapply(d$indices, function(x) yq(x$obs))),
    index.pred = FLCore::FLQuants(stats::setNames(lapply(r$Ilog, function(x) yq(exp(x))), names(d$indices))),
    lfd.obs = FLCore::FLQuants(lapply(d$comps, function(x)
      FLCore::FLQuant(t(x$obs), dimnames = list(len = d$LB, year = yrs), units = "cm"))),
    lfd.pred = FLCore::FLQuants(stats::setNames(lapply(seq_along(d$gears), function(j)
      FLCore::FLQuant(t(r$Lpred[[j]]) * rep(d$comps[[j]]$n, each = s$nl), dimnames = list(len = d$LB, year = yrs),
                      units = "cm")), d$gears)),
    stock.n = aq(Naa), harvest = aq(Faa, "f"))
  if (ns == 2) out$lfd.pred.sex <- FLCore::FLQuants(stats::setNames(lapply(seq_along(d$gears), function(j) {
    a <- array(0, c(s$nl, ny, 2, 1, 1, 1))
    a[, , 1, , , ] <- t(r$LpredF[[j]]) * rep(d$comps[[j]]$n, each = s$nl)
    a[, , 2, , , ] <- t(r$LpredM[[j]]) * rep(d$comps[[j]]$n, each = s$nl)
    FLCore::FLQuant(a, dimnames = list(len = d$LB, year = yrs, unit = c("F", "M")), units = "cm")
  }), d$gears))
  stk <- FLCore::FLStock(stock.n = out$stock.n, harvest = out$harvest, m = aq(Mq),
                         mat = aq(nw(mat_v)), stock.wt = aq(nw(wt_v)), catch.wt = aq(nw(cwt_v)),
                         landings.wt = aq(nw(cwt_v)), discards.wt = aq(nw(cwt_v)))
  FLCore::harvest.spwn(stk)[] <- 0; FLCore::m.spwn(stk)[] <- 0
  z <- out$harvest + FLCore::m(stk)
  FLCore::catch.n(stk) <- out$harvest / z * (1 - exp(-z)) * out$stock.n
  FLCore::landings.n(stk) <- FLCore::catch.n(stk); FLCore::discards.n(stk)[] <- 0
  FLCore::catch(stk) <- FLCore::computeCatch(stk); FLCore::landings(stk) <- FLCore::computeLandings(stk)
  FLCore::discards(stk) <- FLCore::computeDiscards(stk); FLCore::stock(stk) <- FLCore::computeStock(stk)
  FLCore::range(stk, c("minfbar", "maxfbar")) <- flacc_fbar_ages(fit)
  # the stock as flacc2FLStockR() builds it (annual, unit = sex): SSB, catch, recruitment and survival as in the model
  stk2 <- tryCatch(flacc_stock_from_arrays(list(flacc_stock_arrays(fit, r, "sex", seasons = FALSE)), fit), error = function(e) NULL)
  if (!is.null(stk2)) { stk <- stk2; out$stock.n <- FLCore::stock.n(stk); out$harvest <- FLCore::harvest(stk) }
  out$stock <- stk
  if (!is.null(fit$refpts)) out$refpts <- FLCore::FLPar(fit$refpts)
  out
}

#' Multivariate lognormal draws of status (JABBA3 / ss3diags delta-MVLN principle)
#'
#' Draws log(SSB/SSBmsy) and log(F/Fmsy) for a year from the joint normal distribution of
#' log SSB and log F (`sdreport` covariance), with Fmsy and SSBmsy at their point estimates.
#' @param fit a `flacc_fit` with `sdrep`.
#' @param year year (default the last).
#' @param n number of draws.
#' @return data frame with `SSB_SSBmsy`, `F_Fmsy`, `SSB_SSB0`.
#' @export
flacc_mvln <- function(fit, year = max(fit$data$years), n = 1000) {
  if (is.null(fit$sdrep)) stop("fit has no sdreport (fit_flacc(se = TRUE))")
  y <- match(year, fit$data$years)
  nm <- names(fit$sdrep$value)
  i_s <- which(nm == "log_SSB")[y]; i_f <- which(nm == "log_F")[y]; i_d <- which(nm == "log_dep")[y]
  ii <- c(i_s, i_f, i_d)
  mu <- fit$sdrep$value[ii]; V <- fit$sdrep$cov[ii, ii]
  if (any(!is.finite(V))) {
    warning("flacc_mvln: covariance of SSB, F and depletion not available (Hessian not positive definite); point estimate only")
    V <- matrix(0, 3, 3)
  }
  L <- tryCatch(chol(V + diag(1e-12, 3)), error = function(e) {
    # not positive definite (e.g. a ridge in the likelihood): nearest positive definite matrix, eigenvalues floored
    warning("flacc_mvln: covariance not positive definite (pdHess ", isTRUE(fit$sdrep$pdHess), "); eigenvalues floored")
    ev <- eigen((V + t(V)) / 2, symmetric = TRUE)
    chol(ev$vectors %*% diag(pmax(ev$values, 1e-10 * max(abs(ev$values), 1e-12)), 3) %*% t(ev$vectors) + diag(1e-12, 3))
  })
  x <- matrix(stats::rnorm(n * 3), n) %*% L + rep(mu, each = n)
  fb <- flacc_F(fit)   # F/Fmsy in the reporting basis: the apical F draws scaled by that year's ratio
  data.frame(SSB_SSBmsy = exp(x[, 1]) / fit$refpts[["SSBmsy"]], F_Fmsy = exp(x[, 2]) * fb$scale[y] / attr(fb, "Fmsy"),
             SSB_SSB0 = exp(x[, 3]))
}

# Seasonal per-recruit equilibrium (models with seasons): F x fleet share x the fleet's seasonal F pattern, Z by season
# with M by season, catch (yield) over the seasons and sex change at the start of each season; exact for the model's
# dynamics. eqs: the fit's report$eqs; pat: seasons x fleets relative F (sum over seasons of pat x duration = 1).
# Returns start-of-year numbers per recruit n, yield per recruit and SBPR (spawning at the start of the year).
flacc_eq_seasonal <- function(F, s, eqs, sh, pat, fec, wb) {
  nse <- s$nse; dur <- s$sdur %||% rep(1 / nse, nse); nf <- length(sh)
  Zs <- lapply(seq_len(nse), function(q) { z <- as.numeric(eqs$M[[q]])
    for (f in seq_len(nf)) z <- z + F * sh[f] * pat[q, f] * as.numeric(eqs$vz[[q]][[f]]); z })
  Za <- Reduce(`+`, Map(`*`, Zs, dur))
  n <- eq_npr_num(Za, s$na, s$nb %||% s$ng, wb, s$sc, Zs)
  y <- 0; nn <- n
  for (q in seq_len(nse)) {
    for (f in seq_len(nf)) y <- y + sum(F * sh[f] * pat[q, f] * as.numeric(eqs$yv[[q]][[f]]) / Zs[[q]] * nn * (1 - exp(-Zs[[q]] * dur[q])))
    nn <- nn * exp(-Zs[[q]] * dur[q])
    if (q < nse && !is.null(s$sc) && isTRUE(s$sc$seasonal)) nn <- sc_apply(nn, s$sc, s$sc$hw)
  }
  list(n = n, YPR = y, SBPR = sum(n * fec), Zs = Zs)
}

# relative seasonal F pattern by fleet over the last nyears (seasons x fleets; sum over seasons of pattern x duration = 1)
flacc_season_pattern <- function(r, s, yy) {
  nse <- s$nse; dur <- s$sdur %||% rep(1 / nse, nse); nf <- length(r$Fse[[1]][[1]])
  P <- matrix(0, nse, nf)
  for (y in yy) for (q in seq_len(nse)) P[q, ] <- P[q, ] + as.numeric(r$Fse[[y]][[q]])
  for (f in seq_len(nf)) { tot <- sum(P[, f] * dur); P[, f] <- if (tot > 0) P[, f] / tot else 1 }
  P
}
