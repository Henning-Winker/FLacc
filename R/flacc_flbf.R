# ---------------------------------------------------------------------------------------------------------------
# FLacc fit -> FLBiol and FLFisheries (FLFishery), the inputs of FLasher and mse, as ss3om's buildFLBFss330() for SS3
# ---------------------------------------------------------------------------------------------------------------

# landings and discards by fleet and row, per year and season (internal): reports of a model object taped with
# options(flacc.report_fleet = TRUE); fit_flacc() itself does not keep them (no cost while fitting)
flacc_fleet_obj <- function(fit) {
  op <- options(flacc.report_fleet = TRUE); on.exit(options(op))
  g <- fit; g$obj <- NULL; g <- flacc_obj(g)
  if (is.null(g$obj$report(fit$opt$par)$LDf)) stop("no landings by fleet in the model report")
  g
}
flacc_fleet_report <- function(g, par) {
  op <- options(flacc.report_fleet = TRUE); on.exit(options(op))
  tryCatch(g$obj$report(par), error = function(e) NULL)
}

# landings and discards by fleet in FLR cells (internal): list by fleet of arrays [age, year, unit, season]
flacc_fleet_arrays <- function(fit, r, units, seasons) {
  s <- fit$setup; ny <- s$ny; nse <- s$nse %||% 1; nq <- if (seasons) nse else 1
  k <- flacc_flr_keys(s, units)
  lapply(seq_len(s$nf), function(f) {
    A <- lapply(c(ln = "ln", lb = "lb", dn = "dn", db = "db"), function(x) array(0, c(s$na, ny, k$nu, nq)))
    for (y in seq_len(ny)) for (q in seq_len(nse)) {
      L <- r$LDf[[y]][[q]][[f]]; qi <- if (seasons) q else 1
      for (x in names(A)) A[[x]][, y, , qi] <- A[[x]][, y, , qi] + array(flacc_flr_sum(as.numeric(L[[x]]), k), c(s$na, k$nu))
    }
    list(landings.n = A$ln, landings.wt = ifelse(A$ln > 0, A$lb / A$ln, 0),
         discards.n = A$dn, discards.wt = ifelse(A$dn > 0, A$db / A$dn, 0))
  })
}

#' FLFisheries from a FLacc fit
#'
#' Converts a FLacc fit to `FLFisheries` (package FLFishery), one `FLFishery` per fleet with one `FLCatch` of the
#' stock, as ss3om's `buildFLBFss330()` does for Stock Synthesis, for projections with FLasher and MSE with mse
#' (together with [flacc2FLBiol()]):
#'
#' * `landings.n`, `landings.wt`, `discards.n`, `discards.wt` at age by fleet, exactly the model's (retention at
#'   length, catch weights by fleet and season; summed over growth-type groups, weights = biomass / numbers);
#' * `catch.sel`: the fleet's F at age divided by its apical F, where the fleet's F at age is the stock's `harvest`
#'   of [flacc2FLStockR()] split by the fleets' catch numbers (as [flacc_fa()]); `effort` = the apical F and
#'   `catch.q` = (alpha 1, beta 0), so that effort x q x catch.sel is the fleet's F at age, and the fleets' F add up
#'   to `harvest`.
#'
#' Dimensions as [flacc2FLStockR()]: age x year x unit (`"unique"`, or sex) x season (the model's seasons, or annual)
#' x iter. Iterations: `nsim` > 1 draws the fixed parameters (iteration 1 = the MLE) with the same `seed` as
#' [flacc2FLStockR()] and [flacc2FLBiol()], so iteration i is the same draw in all three. Areas: fleets keep their
#' own catch (each fleet fishes one area); the stock objects are summed over areas.
#' @param fit a `flacc_fit` (with `sdrep` for `nsim` > 1).
#' @param nsim iterations.
#' @param units `"combined"` or `"sex"`.
#' @param seasons keep the model's seasons.
#' @param seed seed of the draws.
#' @param name name of the catches (the stock).
#' @return `FLFisheries`, named by fleet.
#' @examples
#' \dontrun{
#' fis <- flacc2FLFisheries(fit)
#' biol <- flacc2FLBiol(fit)
#' FLFishery::landings(fis[[1]][[1]])
#' }
#' @export
flacc2FLFisheries <- function(fit, nsim = 1, units = c("combined", "sex"), seasons = TRUE, seed = 1, name = "stock") {
  for (p in c("FLCore", "FLFishery")) if (!requireNamespace(p, quietly = TRUE)) stop("flacc2FLFisheries() needs ", p)
  units <- match.arg(units)
  fit <- flacc_obj(fit); s <- fit$setup; d <- fit$data
  pars <- flacc_par_draws(fit, nsim, seed)
  g <- flacc_fleet_obj(fit)
  FA <- list(); ST <- list()
  for (i in seq_along(pars)) {
    r <- flacc_fleet_report(g, pars[[i]])
    if (is.null(r) || !all(is.finite(r$SSB)) || is.null(r$LDf)) next
    ST[[length(ST) + 1]] <- flacc_stock_arrays(fit, r, units, seasons)
    FA[[length(FA) + 1]] <- flacc_fleet_arrays(fit, r, units, seasons)
  }
  if (length(FA) < length(pars)) message("flacc2FLFisheries: ", length(pars) - length(FA), " of ", length(pars), " draws dropped (invalid state)")
  ni <- length(FA); dn <- c(ST[[1]]$dimnames, list(iter = seq_len(ni)))
  q6 <- function(get, units) {
    a <- array(0, lengths(dn)); for (i in seq_len(ni)) a[, , , , 1, i] <- get(i)
    FLCore::FLQuant(a, dimnames = dn, units = units)
  }
  fis <- lapply(seq_len(s$nf), function(f) {
    ln <- q6(function(i) FA[[i]][[f]]$landings.n, "1000"); dnq <- q6(function(i) FA[[i]][[f]]$discards.n, "1000")
    lw <- q6(function(i) FA[[i]][[f]]$landings.wt, "kg"); dw <- q6(function(i) FA[[i]][[f]]$discards.wt, "kg")
    # the fleet's F at age: harvest x (fleet's catch numbers / all catch numbers)
    Ff <- q6(function(i) { cn <- ST[[i]]$catch.n; cf <- FA[[i]][[f]]$landings.n + FA[[i]][[f]]$discards.n
                           ifelse(cn > 0, ST[[i]]$harvest * cf / cn, 0) }, "f")
    ap <- apply(Ff, c(2, 4, 5, 6), max)                      # apical F by year, season, area, iter (over ages and units)
    dna <- dimnames(Ff); dna$age <- "all"; dna$unit <- "unique"
    apq <- FLCore::FLQuant(array(ap, lengths(dna)), dimnames = dna, units = "f")
    sel <- Ff %/% apq; sel[!is.finite(sel)] <- 0
    ca <- FLFishery::FLCatch(landings.n = ln, discards.n = dnq, landings.wt = lw, discards.wt = dw, catch.sel = sel,
                          name = name, desc = paste0("FLacc fleet ", d$fleets[f]))
    fi <- FLFishery::FLFishery(stats::setNames(list(ca), name), effort = apq)
    fi@name <- d$fleets[f]; fi@desc <- paste("FLacc fit converted with flacc2FLFisheries()", format(Sys.Date()))
    fi
  })
  FLFishery::FLFisheries(stats::setNames(fis, d$fleets))
}

#' FLBiol from a FLacc fit
#'
#' Converts a FLacc fit to an `FLBiol` (FLCore) for FLasher and mse, with [flacc2FLFisheries()]: numbers, natural
#' mortality, weight, maturity and spawning time from [flacc2FLStockR()] (same dimensions and iterations), and the
#' stock-recruitment relationship as the `rec` predictModel by iteration: Beverton-Holt (`bevholt`, a and b from R0,
#' h and SSB0), the hockey stick as `segreg` (a = R0 / Sb, b = Sb = bp x SSB0; FLacc's smoothing ignored), and the
#' survival-based curve as the geometric mean of the estimated recruitment (`geomean`). The recruitment deviations
#' (multipliers by year and iteration, bias-corrected as in the model) are attached as attribute `"deviances"`.
#' Recruitment regimes (time-varying R0) are not carried into the predictModel.
#' @inheritParams flacc2FLFisheries
#' @return an `FLBiol` (attribute `"deviances"`: `FLQuant`).
#' @export
flacc2FLBiol <- function(fit, nsim = 1, units = c("combined", "sex"), seasons = TRUE, seed = 1, name = "stock") {
  if (!requireNamespace("FLCore", quietly = TRUE)) stop("flacc2FLBiol() needs FLCore")
  units <- match.arg(units)
  fit <- flacc_obj(fit); s <- fit$setup; d <- fit$data; yrs <- d$years; st <- fit$settings
  stk <- flacc2FLStockR(fit, nsim = nsim, units = units, seasons = seasons, seed = seed, name = name)
  biol <- methods::as(methods::as(stk, "FLStock"), "FLBiol")
  pars <- flacc_par_draws(fit, nsim, seed)
  sr <- st$sr %||% "bevholt"
  PR <- lapply(pars, function(p) { r <- tryCatch(fit$obj$report(p), error = function(e) NULL)
    if (is.null(r) || !all(is.finite(r$SSB))) return(NULL)
    pl <- fit$obj$env$parList(p); sigR <- r$sigR %||% s$sigR
    list(R0 = r$R0, S0 = r$SSB0, h = r$h %||% d$biol$h, bp = r$bp, R = r$R,
         dev = ifelse(s$rec_on, exp(pl$rdev - 0.5 * s$badj * sigR^2), 1)) })
  fit$obj$fn(fit$opt$par)
  PR <- Filter(Negate(is.null), PR); ni <- length(PR)
  ab <- t(vapply(PR, function(z) switch(sr,
    bevholt = c(a = 4 * z$h * z$R0 / (5 * z$h - 1), b = z$S0 * (1 - z$h) / (5 * z$h - 1)),
    hockey = c(a = z$R0 / (z$bp * z$S0), b = z$bp * z$S0),
    rickerSV = { b <- log(5 * z$h) / (0.8 * z$S0); c(a = z$R0 / z$S0 * exp(b * z$S0), b = b) },
    ricker = { b <- z$h / z$S0; c(a = z$R0 / z$S0 * exp(b * z$S0), b = b) },
    c(a = exp(mean(log(z$R))), b = NA_real_)), numeric(2)))
  model <- switch(sr, bevholt = FLCore::bevholt()$model, hockey = FLCore::segreg()$model,
                  ricker = , rickerSV = FLCore::ricker()$model, FLCore::geomean()$model)
  pn <- if (sr %in% c("bevholt", "hockey", "ricker", "rickerSV")) c("a", "b") else "a"
  par <- FLCore::FLPar(array(t(ab[, pn, drop = FALSE]), dim = c(length(pn), ni), dimnames = list(params = pn, iter = seq_len(ni))))
  FLCore::rec(biol) <- FLCore::predictModel(model = model, params = par)
  biol@name <- name; biol@desc <- paste("FLacc fit converted with flacc2FLBiol()", format(Sys.Date()))
  dev <- FLCore::FLQuant(1, dimnames = list(age = "all", year = yrs, iter = seq_len(ni)))
  for (i in seq_len(ni)) dev[, , , , , i] <- PR[[i]]$dev
  attr(biol, "deviances") <- dev
  biol
}
