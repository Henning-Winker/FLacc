# Equilibrium per-recruit and reference points (FLicc conventions) and FLR outputs.

# numeric equilibrium numbers per recruit (plain R, same as eq_npr)
eq_npr_num <- function(Z, na, nb, wb) {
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
#' @return list with `Fseq`, `YPR`, `SBPR`, `spr0` (as FLicc `prbrp_flicc()`; plain numbers).
#' @export
flacc_prbrp <- function(fit, nyears = 3, Fseq = seq(0, 3, by = 0.01)) {
  s <- fit$setup; b <- fit$data$biol; r <- fit$report
  ny <- s$ny; yy <- (ny - nyears + 1):ny
  Fm <- if (!is.null(r$Fyear)) r$Fyear else exp(matrix(fit$obj$env$parList(fit$opt$par)$log_F, ny, s$nf))
  sh <- colMeans(Fm[yy, , drop = FALSE]); sh <- sh / sum(sh)
  vz <- Reduce(`+`, Map(function(v, w) v * w, r$vz, sh))
  M_v <- s$M_v; wt_v <- r$wt_v %||% s$wt_v; mat_v <- r$mat_v %||% s$mat_v; cwt_v <- r$cwt_v %||% s$cwt_v
  pr <- t(vapply(Fseq, function(F) {
    Z <- M_v + F * vz; n <- eq_npr_num(Z, s$na, s$nb %||% s$ng, s$wb %||% s$wg)
    c(YPR = sum(F * vz / Z * n * (1 - exp(-Z)) * cwt_v), SBPR = sum(n * wt_v * mat_v))
  }, numeric(2)))
  list(Fseq = Fseq, YPR = pr[, "YPR"], SBPR = pr[, "SBPR"], spr0 = pr[1, "SBPR"], vz = vz, shares = sh)
}

#' Reference points of a FLacc fit
#'
#' Beverton-Holt equilibrium with steepness `h` (FLicc `rr0_bh()`: R/R0 = (4 h SPR - (1 - h)) /
#' ((5 h - 1) SPR)), yield = YPR x R; Fmsy maximises yield; Fspr at `settings$spr_ref`.
#' @param fit a `flacc_fit`.
#' @param prbrp optional output of [flacc_prbrp()].
#' @return named numeric: Fmsy, MSY, SSBmsy, SSB0, Fspr, B0 (= SSB0), SPRmsy.
#' @export
flacc_refpts <- function(fit, prbrp = fit$prbrp %||% flacc_prbrp(fit)) {
  h <- fit$report$h %||% fit$data$biol$h; R0 <- fit$report$R0
  spr <- prbrp$SBPR / prbrp$spr0
  rr0 <- pmax((4 * h * spr - (1 - h)) / ((5 * h - 1) * spr), 0)
  Y <- prbrp$YPR * rr0 * R0
  i <- which.max(Y)
  f <- stats::splinefun(prbrp$Fseq, -Y)
  lo <- prbrp$Fseq[max(1, i - 1)]; hi <- prbrp$Fseq[min(length(Y), i + 1)]
  o <- if (hi > lo) stats::optimize(f, c(lo, hi)) else list(minimum = prbrp$Fseq[i], objective = -Y[i])
  Fmsy <- o$minimum
  sf <- stats::splinefun(prbrp$Fseq, spr)
  sprmsy <- sf(Fmsy)
  ssbmsy <- R0 * pmax((4 * h * sprmsy - (1 - h)) / ((5 * h - 1) * sprmsy), 0) * sprmsy * prbrp$spr0
  ref <- fit$settings$spr_ref / 100
  Fspr <- if (min(spr) < ref) stats::uniroot(function(x) sf(x) - ref, range(prbrp$Fseq))$root else NA
  c(Fmsy = unname(Fmsy), MSY = unname(-o$objective), SSBmsy = unname(ssbmsy), SSB0 = unname(fit$report$SSB0),
    Fspr = unname(Fspr), SPRmsy = unname(sprmsy))
}

#' FLR outputs of a FLacc fit
#'
#' Ready-made FLR objects, as FLicc's `FLRreport`: time series as `FLQuant`, observed and
#' predicted catch, indices and length compositions as `FLQuants`, numbers and F at age (summed
#' over growth groups) and an `FLStock`.
#' @param fit a `flacc_fit`.
#' @return a list of FLR objects.
#' @export
flacc_flr <- function(fit) {
  if (!requireNamespace("FLCore", quietly = TRUE)) stop("FLCore is needed for FLR outputs")
  d <- fit$data; r <- fit$report; s <- fit$setup; b <- d$biol
  yrs <- d$years; ny <- length(yrs); ages <- b$ages; na <- s$na; ns <- s$ns %||% 1
  unames <- if (ns == 2) c("F", "M") else "unique"
  yq <- function(v, units = "NA") FLCore::FLQuant(as.numeric(v), dimnames = list(age = "all", year = yrs), units = units)
  Fm <- if (!is.null(r$Fyear)) r$Fyear else exp(matrix(fit$obj$env$parList(fit$opt$par)$log_F, ny, s$nf))
  # sum over growth groups by age and sex: array [age, sex]
  sumg <- function(v) apply(array(v, c(na, s$ng, ns)), c(1, 3), sum)
  wt_v <- r$wt_v %||% s$wt_v; cwt_v <- r$cwt_v %||% s$cwt_v; mat_v <- r$mat_v %||% s$mat_v
  arr <- function(f) { a <- array(0, c(na, ny, ns)); for (y in seq_len(ny)) a[, y, ] <- f(y); a }
  Naa <- arr(function(y) sumg(r$Nall[[y]]))
  Faa <- arr(function(y) {
    Fv <- Reduce(`+`, Map(function(v, f) v * f, r$vz, Fm[y, ])); w <- r$Nall[[y]]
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
  FLCore::range(stk, c("minfbar", "maxfbar")) <- range(ages[ages >= 1 & ages <= max(ages) - 1])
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
  L <- chol(V + diag(1e-12, 3))
  x <- matrix(stats::rnorm(n * 3), n) %*% L + rep(mu, each = n)
  data.frame(SSB_SSBmsy = exp(x[, 1]) / fit$refpts[["SSBmsy"]], F_Fmsy = exp(x[, 2]) / fit$refpts[["Fmsy"]],
             SSB_SSB0 = exp(x[, 3]))
}
