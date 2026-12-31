# FLacc fit -> FLR operating model (FLStock, FLSR, recruitment deviations, reference points), with
# iterations from the estimation uncertainty.

#' FLR operating model from a FLacc fit
#'
#' Conditions an FLR operating model on a FLacc fit, as `RCM2MOM()` does for MSEtool and as
#' FLOSS needs for an MSE that starts from the assessed history: an `FLStock` (age x year x unit =
#' sex x iter) with numbers, F, natural mortality, maturity and weights at age (summed over growth
#' groups, weights and maturity numbers-weighted), the stock-recruitment `FLSR` as fitted
#' (a, b: `bevholt`, or `segreg` for the hockey stick, without FLacc's smoothing; `NULL` with a warning for
#' other curves; FLasher keeps only a, b), the recruitment deviations (multipliers, year x iter) and the
#' reference points. Iterations: the first is the maximum likelihood fit; the others are draws of
#' the fixed effects from their joint normal distribution (`sdreport` covariance), with random
#' effects at their conditional modes for each draw (delta-MVLN principle of JABBA3 and ss3diags). With the
#' same `seed`, iteration i is the same draw as in [flacc2FLStockR()] and [flacc_sr()], unless those drop invalid draws.
#'
#' @param fit a `flacc_fit`.
#' @param nsim number of iterations (1 = the fit only).
#' @param seed random seed for the draws.
#' @return list with `stock` (`FLStock`), `sr` (`FLSR`), `deviances` (`FLQuant`), `refpts`
#'   (`FLPar`, by iteration), `sel_fleet` (`FLQuants` of fleet selectivity at age by sex, iteration 1).
#' @export
flacc2flr <- function(fit, nsim = 1, seed = 1) {
  if (!requireNamespace("FLCore", quietly = TRUE)) stop("FLCore is needed")
  obj <- fit$obj; best <- obj$env$last.par.best
  pars <- flacc_par_draws(fit, nsim, seed)      # the draws of flacc2FLStockR() and flacc_sr()
  one <- function(x) {
    obj$fn(x); r <- obj$report(obj$env$last.par)
    f <- fit; f$report <- r; f$opt$par <- x
    # M of the draw (estimated, Lorenzen or yearly M) for the reference points, as fit_flacc() does at the estimates
    if ((isTRUE(f$setup$est_Mm) || isTRUE(f$setup$lor) || !is.null(r$M_y)) && !is.null(r$M_v)) f$setup$M_v <- as.numeric(r$M_v)
    f$prbrp <- tryCatch(flacc_prbrp(f), error = function(e) NULL)
    f$refpts <- tryCatch(flacc_refpts(f), error = function(e) NULL)
    list(flr = flacc_flr_basic(f), report = r, refpts = f$refpts, par = obj$env$parList(x))
  }
  sims <- lapply(pars, one)
  obj$fn(fit$opt$par); obj$env$last.par.best <- best
  stk <- sims[[1]]$flr$stock
  if (nsim > 1) {
    stk <- FLCore::propagate(stk, nsim)
    for (sl in c("stock.n", "harvest", "m", "mat", "stock.wt", "catch.wt", "landings.wt", "discards.wt", "catch.n",
                 "landings.n", "discards.n")) {
      q <- methods::slot(stk, sl)
      for (i in seq_len(nsim)) q[, , , , , i] <- methods::slot(sims[[i]]$flr$stock, sl)
      methods::slot(stk, sl) <- q
    }
    FLCore::catch(stk) <- FLCore::computeCatch(stk); FLCore::landings(stk) <- FLCore::computeLandings(stk)
    FLCore::discards(stk) <- FLCore::computeDiscards(stk); FLCore::stock(stk) <- FLCore::computeStock(stk)
  }
  yrs <- fit$data$years; b <- fit$data$biol; s <- fit$setup
  h <- fit$report$h %||% b$h
  ab <- flacc_sr_ab(lapply(sims, function(z) {
    hz <- z$report$h %||% h
    list(sr = fit$settings$sr %||% "bevholt", h = hz, bp = z$report$bp %||% (0.2 / hz), R0e = z$report$R0, S0e = z$report$SSB0)
  }))
  sr <- NULL
  if (is.null(ab)) warning("flacc2flr(): stock-recruitment '", fit$settings$sr, "' is not available as FLSR; sr is NULL") else {
    sr <- FLCore::FLSR(model = ab$model)
    FLCore::params(sr) <- ab$params
  }
  dev <- FLCore::FLQuant(1, dimnames = list(age = "all", year = yrs, iter = seq_len(nsim)))
  for (i in seq_len(nsim)) {
    p <- sims[[i]]$par; sigR <- sims[[i]]$report$sigR %||% s$sigR
    dv <- ifelse(s$rec_on, exp(p$rdev - 0.5 * s$badj * sigR^2), 1)
    dev[, , , , , i] <- dv
  }
  rp <- do.call(rbind, lapply(sims, function(z) z$refpts))
  refpts <- FLCore::FLPar(array(t(rp), dim = c(ncol(rp), nsim), dimnames = list(params = colnames(rp), iter = seq_len(nsim))))
  sel <- FLCore::FLQuants(stats::setNames(lapply(seq_len(s$nf), function(f) {
    v <- sims[[1]]$report$vz[[f]]; n0 <- eq_npr_num(s$M_v, s$na, s$nb, s$wb, s$sc)
    a <- apply(array(v * n0, c(s$na, s$ng, s$ns)), c(1, 3), sum) / apply(array(n0, c(s$na, s$ng, s$ns)), c(1, 3), sum)
    FLCore::FLQuant(array(a, c(s$na, 1, s$ns, 1, 1, 1)),
                    dimnames = list(age = b$ages, year = max(yrs), unit = if (s$ns == 2) c("F", "M") else "unique"))
  }), fit$data$fleets))
  list(stock = stk, sr = sr, deviances = dev, refpts = refpts, sel_fleet = sel)
}
