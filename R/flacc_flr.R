# FLacc fit -> FLStock / FLStockR (age x year x unit (sex) x season x area x iter), with iterations from the
# estimation uncertainty. Cross-checked with ss3om's buildFLSss330(): stock.n at the start of each season, catch.n
# summed over fleets, catch.wt catch-weighted, mat from the spawning season, harvest from catch.n, stock.n and m.
#
# FLacc's numbers live in rows (age, growth-type group, sex); FLR has one value per age (and sex). The aggregation is
# chosen so that FLR reproduces the model exactly:
#   stock.n   = sum of numbers over groups (start of season)
#   Z         = -log(survivors / stock.n)            -> stock.n(a+1, y+1) = stock.n(a, y) exp(-Z) as in the model
#   harvest   = Z x catch.n / (stock.n (1 - exp(-Z))) -> Baranov with (harvest, m) gives the model's catch.n
#   m         = Z - harvest                          (the share of deaths that are natural; equals the input M when
#                                                     the groups of an age share F and M)
#   catch.wt  = catch biomass / catch.n;  stock.wt = numbers-weighted;  mat = biomass-weighted (so that
#   ssb() = sum(stock.n stock.wt mat) is the model's SSB)
# With `split = "m"`, m keeps the numbers-weighted input M and harvest = Z - m (survival exact, catch approximate).

# rows -> FLR cells: key of age (and sex), sum by key
flacc_flr_keys <- function(s, units = c("sex", "combined")) {
  units <- match.arg(units); ns <- s$ns %||% 1
  age_r <- rep(seq_len(s$na), s$ng * ns); sex_r <- rep(seq_len(ns), each = s$na * s$ng)
  sexu <- units == "sex" && ns == 2
  key <- if (sexu) (sex_r - 1) * s$na + age_r else age_r
  list(key = key, nk = s$na * (if (sexu) 2 else 1), nu = if (sexu) 2 else 1,
       unames = if (sexu) c("F", "M") else "unique")
}

flacc_flr_sum <- function(v, k) { out <- numeric(k$nk); t <- rowsum(as.numeric(v), k$key); out[as.integer(rownames(t))] <- t; out }

# aggregate one time step: rows N (start), S (survivors), CN / CB (catch numbers / biomass), Md (M x duration)
flacc_flr_agg <- function(N, S, CN, CB, Md, wt, mat, k, split = "catch") {
  sk <- function(v) flacc_flr_sum(v, k)
  Nk <- sk(N); Sk <- sk(S); Ck <- sk(CN); Bk <- sk(CB)
  pos <- Nk > 0
  Mn <- ifelse(pos, sk(N * Md) / pmax(Nk, 1e-300), stats::median(Md))
  Zk <- ifelse(pos, -log(pmax(Sk, 1e-300) / pmax(Nk, 1e-300)), Mn)
  if (split == "catch") {
    dead <- Nk - Sk
    Fk <- ifelse(pos & dead > 0, Zk * Ck / pmax(dead, 1e-300), 0); Mk <- Zk - Fk
  } else { Mk <- Mn; Fk <- pmax(Zk - Mk, 0) }
  wtk <- ifelse(pos, sk(N * wt) / pmax(Nk, 1e-300), 0)
  bw <- sk(N * wt)
  list(n = Nk, harvest = Fk, m = Mk, m_input = Mn, catch.n = Ck, catch.wt = ifelse(Ck > 0, Bk / pmax(Ck, 1e-300), wtk),
       stock.wt = wtk, mat = ifelse(bw > 0, sk(N * wt * mat) / pmax(bw, 1e-300), 0))
}

# a full report (saved fits may lack the length keys and seasonal numbers that the converter and plots need)
flacc_full_report <- function(fit, par = NULL) {
  r <- fit$report
  if (is.null(par) && !is.null(r$PL) && !is.null(r$Nse)) return(r)
  fit <- flacc_obj(fit)
  fit$obj$report(par %||% fit$opt$par)
}

#' Arrays of an FLStock from a FLacc report
#'
#' Aggregates the model's numbers, mortality, catch and biology (rows by age, growth-type group and sex) to FLR cells
#' (age x year x unit x season) so that FLR reproduces the model exactly: SSB, catch, recruitment and survival.
#' Internal; see [flacc2FLStockR()].
#' @param fit a `flacc_fit`.
#' @param r its report (default: the fit's, rebuilt if needed).
#' @param units `"sex"` (unit F and M for two-sex models) or `"combined"`.
#' @param seasons keep the model's seasons (default) or aggregate to annual values.
#' @param split `"catch"` (catch and survival exact; m is the natural share of deaths) or `"m"` (m = input M).
#' @return list of arrays [age, year, unit, season] and their dimnames.
#' @keywords internal
flacc_stock_arrays <- function(fit, r = NULL, units = c("sex", "combined"), seasons = TRUE, split = c("catch", "m")) {
  units <- match.arg(units); split <- match.arg(split)
  r <- r %||% flacc_full_report(fit)
  s <- fit$setup; d <- fit$data; ny <- s$ny; nse <- s$nse %||% 1
  dur <- s$sdur %||% rep(1 / nse, nse); ms <- s$mseas %||% rep(1, nse)
  k <- flacc_flr_keys(s, units)
  M <- as.numeric(r$M_v %||% s$M_v); wt <- as.numeric(r$wt_v %||% s$wt_v); mat <- as.numeric(r$mat_v %||% s$mat_v)
  cwt <- as.numeric(r$cwt_v %||% s$cwt_v)
  nq <- if (seasons) nse else 1
  sl <- c("n", "harvest", "m", "m_input", "catch.n", "catch.wt", "stock.wt", "mat", "landings.n", "landings.wt", "discards.n", "discards.wt")
  ld <- r$LDse                                    # landings and discards by row (retention models)
  Mq <- function(q) if (!is.null(s$Mrows)) as.numeric(s$Mrows[[q]]) else M * ms[q]
  # landings and discards in FLR cells: numbers summed, weights = biomass / numbers
  ldput <- function(g, L) {
    if (is.null(L)) { g$landings.n <- g$catch.n; g$landings.wt <- g$catch.wt; g$discards.n <- 0 * g$catch.n; g$discards.wt <- g$catch.wt; return(g) }
    agg <- function(v) flacc_flr_sum(as.numeric(v), k)
    ln <- agg(L$ln); lb <- agg(L$lb); dn <- agg(L$dn); db <- agg(L$db)
    g$landings.n <- ln; g$landings.wt <- ifelse(ln > 0, lb / ln, 0); g$discards.n <- dn; g$discards.wt <- ifelse(dn > 0, db / dn, 0)
    g$catch.n <- ln + dn; g$catch.wt <- ifelse(ln + dn > 0, (lb + db) / (ln + dn), 0)
    g
  }
  sumL <- function(Ls) if (is.null(Ls)) NULL else Reduce(function(a, b) Map(`+`, a, b), Ls)
  A <- stats::setNames(lapply(sl, function(x) array(0, c(s$na, ny, k$nu, nq))), sl)
  put <- function(y, q, g) for (x in sl) A[[x]][, y, , q] <<- array(g[[x]], c(s$na, k$nu))
  M0 <- M
  for (y in seq_len(ny)) {
    M <- if (!is.null(r$M_y)) as.numeric(r$M_y[y, ]) else M0   # M at age by year (wtatage M)
    if (nse == 1 || !seasons) {
      N <- as.numeric(r$Nall[[y]]); Z <- as.numeric(r$Zall[[y]])
      wty <- wt; maty <- mat
      if (nse == 1 && !is.null(r$cwt_y)) {
        # empirical weight at age: the year's stock weight, spawning output and catch weight by fleet (or the
        # selected catch weight by fleet, settings$catch_wt = "selected")
        if (!is.null(r$wt_y)) { wty <- as.numeric(r$wt_y[y, ]); maty <- ifelse(wty > 0, as.numeric(r$fec_y[y, ]) / wty, 0) }
        CN <- (Z - M) / Z * N * (1 - exp(-Z))
        CB <- Reduce(`+`, lapply(seq_along(r$cwt_y), function(f)
          as.numeric(r$Fyear[y, f] * vz_at(r, f, y)) / Z * N * (1 - exp(-Z)) * as.numeric(r$cwt_y[[f]][y, ])))
      } else if (nse == 1) { CN <- (Z - M) / Z * N * (1 - exp(-Z)); CB <- CN * cwt }
      else {
        CN <- CB <- 0
        for (q in seq_len(nse)) {
          Nq <- as.numeric(r$Nse[[y]][[q]]); Zq <- as.numeric(r$Zse[[y]][[q]])
          cq <- (Zq - Mq(q)) / Zq * Nq * (1 - exp(-Zq * dur[q])); CN <- CN + cq; CB <- CB + cq * as.numeric(r$cwts[[q]])
        }
      }
      put(y, 1, ldput(flacc_flr_agg(N, N * exp(-Z), CN, CB, M, wty, maty, k, split), if (is.null(ld)) NULL else sumL(ld[[y]])))
    } else {
      for (q in seq_len(nse)) {
        Nq <- as.numeric(r$Nse[[y]][[q]]); Zq <- as.numeric(r$Zse[[y]][[q]])
        cq <- (Zq - Mq(q)) / Zq * Nq * (1 - exp(-Zq * dur[q]))
        g <- flacc_flr_agg(Nq, Nq * exp(-Zq * dur[q]), cq, cq * as.numeric(r$cwts[[q]]), Mq(q) * dur[q], wt, mat, k, split)
        g <- ldput(g, if (is.null(ld)) NULL else ld[[y]][[q]])
        if (q > 1) g$mat[] <- 0                       # spawning at the start of the year (season 1)
        put(y, q, g)
      }
    }
  }
  A$dimnames <- list(age = d$biol$ages, year = d$years, unit = k$unames,
                     season = if (nq > 1) seq_len(nq) else "all", area = "unique")
  A
}

# FLStock from arrays (iterations along the 6th dimension)
flacc_stock_from_arrays <- function(AA, fit, name = NULL) {
  dn <- AA[[1]]$dimnames; ni <- length(AA)
  q6 <- function(x, units) {
    a <- array(0, c(lengths(dn), ni))
    for (i in seq_len(ni)) a[, , , , 1, i] <- AA[[i]][[x]]
    FLCore::FLQuant(a, dimnames = c(dn, list(iter = seq_len(ni))), units = units)
  }
  n <- q6("n", "1000"); cn <- q6("catch.n", "1000"); cw <- q6("catch.wt", "kg")
  lnq <- if (!is.null(AA[[1]]$landings.n)) q6("landings.n", "1000") else cn
  dnq <- if (!is.null(AA[[1]]$discards.n)) q6("discards.n", "1000") else cn * 0
  lw <- if (!is.null(AA[[1]]$landings.wt)) q6("landings.wt", "kg") else cw
  dw <- if (!is.null(AA[[1]]$discards.wt)) q6("discards.wt", "kg") else cw
  stk <- FLCore::FLStock(stock.n = n, catch.n = cn, landings.n = lnq, discards.n = dnq,
                         catch.wt = cw, landings.wt = lw, discards.wt = dw, stock.wt = q6("stock.wt", "kg"),
                         m = q6("m", "m"), mat = q6("mat", ""), harvest = q6("harvest", "f"),
                         name = name %||% "FLacc", desc = paste("FLacc fit converted with flacc2FLStockR()", format(Sys.Date())))
  # spawning at the start of the year; one value per iteration (FLCore's ssb() needs the iterations of harvest)
  sp <- q6("mat", ""); sp[] <- 0
  FLCore::m.spwn(stk) <- sp; FLCore::harvest.spwn(stk) <- sp
  FLCore::catch(stk) <- FLCore::computeCatch(stk); FLCore::landings(stk) <- FLCore::computeLandings(stk)
  FLCore::discards(stk) <- FLCore::computeDiscards(stk); FLCore::stock(stk) <- FLCore::computeStock(stk)
  FLCore::range(stk, c("minfbar", "maxfbar")) <- flacc_fbar_ages(fit)
  stk
}

# equilibrium Fbar (FLR definition: catch-consistent F at age, sexes combined) at summed apical F, for refpts
flacc_eq_fbar_flr <- function(fit, d, F) {
  s <- fit$setup; k <- flacc_flr_keys(s, "combined")
  Z <- d$M + F * d$vz; n <- eq_npr_num(Z, d$na, d$nb, d$wb, d$sc)
  CN <- F * d$vz / Z * n * (1 - exp(-Z))
  g <- flacc_flr_agg(n, n * exp(-Z), CN, CN * d$cwt, d$M, d$wt, d$mat, k)
  fr <- flacc_fbar_ages(fit); ia <- fit$data$biol$ages >= fr[1] & fit$data$biol$ages <= fr[2]
  mean(g$harvest[ia])
}

# parameter draws: MLE first, then the multivariate normal of the fixed effects (sdreport covariance)
flacc_par_draws <- function(fit, nsim, seed = 1) {
  pars <- list(fit$opt$par)
  if (nsim > 1) {
    if (is.null(fit$sdrep)) stop("draws need a fit with sdreport (se = TRUE)")
    set.seed(seed)
    V <- fit$sdrep$cov.fixed
    L <- chol_draws(V)
    Z <- matrix(stats::rnorm(length(fit$opt$par) * (nsim - 1)), nsim - 1)
    for (i in 2:nsim) pars[[i]] <- as.numeric(fit$opt$par + crossprod(L, Z[i - 1, ]))
  }
  pars
}

# stock-recruitment parameters of the draws for FLR: list of the FLCore model name and the FLPar (a, b by iteration),
# or NULL for a curve without an FLCore model here. D: list by draw with sr, h, bp, R0e, S0e (R0 and SSB0).
# Beverton-Holt as bevholt (a, b): FLBRP's solver does not take bevholtss3. Hockey stick as segreg.
flacc_sr_ab <- function(D) {
  sr <- D[[1]]$sr
  if (!sr %in% c("bevholt", "hockey", "ricker", "rickerSV")) return(NULL)
  num <- function(x) as.numeric(x)[1]
  # Ricker R = a S exp(-b S): b = log(5 h) / (0.8 SSB0) (rickerSV) or h / SSB0 (SS3's form), a = R0 / SSB0 exp(b SSB0)
  rk <- function(d, b) c(a = num(d$R0e) / num(d$S0e) * exp(b * num(d$S0e)), b = b)
  pm <- switch(sr,
    rickerSV = vapply(D, function(d) rk(d, log(5 * num(d$h)) / (0.8 * num(d$S0e))), numeric(2)),
    ricker = vapply(D, function(d) rk(d, num(d$h) / num(d$S0e)), numeric(2)),
    bevholt = vapply(D, function(d) { h <- num(d$h); c(a = 4 * h * num(d$R0e), b = num(d$S0e) * (1 - h)) / (5 * h - 1) }, numeric(2)),
    hockey = vapply(D, function(d) c(a = num(d$R0e) / (num(d$bp) * num(d$S0e)), b = num(d$bp) * num(d$S0e)), numeric(2)))
  params <- FLCore::FLPar(array(pm, dim = dim(pm), dimnames = list(params = rownames(pm), iter = seq_len(ncol(pm)))))
  list(model = switch(sr, bevholt = "bevholt", hockey = "segreg", ricker = , rickerSV = "ricker"), params = params)
}

# the same as predictModel (slot sr of FLStockR), from the fwd_draw() lists that also give the reference points: R0 and
# SSB0 are those of the last recruitment regime, as in refpts
flacc_sr_model <- function(D) {
  x <- flacc_sr_ab(D)
  if (is.null(x)) return(NULL)
  FLCore::predictModel(model = switch(x$model, bevholt = FLCore::bevholt()$model, segreg = FLCore::segreg()$model, ricker = FLCore::ricker()$model), params = x$params)
}

#' FLStockR from a FLacc fit
#'
#' Converts a FLacc fit to an `FLStockR` (an `FLStock` with reference points, FLCore), as `ss2FLStockR()` in FLRef
#' and `buildFLSss330()` in ss3om do for Stock Synthesis: age x year x unit (sex: `"F"`, `"M"`, or `"unique"`) x
#' season (the model's seasons, or annual) x iter.
#'
#' **Everything matches the model.** FLacc's numbers are by age, growth-type group and sex; the FLR cells sum the
#' groups so that `ssb()`, `catch()`, recruitment (`stock.n` at age 0) and survival
#' (`stock.n[a+1, y+1] = stock.n[a, y] exp(-harvest - m)`) reproduce the model, and the Baranov equation with
#' `harvest` and `m` gives the model's `catch.n` (`split = "catch"`). For that, `m` is the share of the deaths that are
#' natural, which equals the input M unless F (or M) differs among the growth groups of an age (length-based
#' selectivity or M); `split = "m"` keeps the input M instead (survival exact, catch approximate).
#' [flacc_flr_check()] reports the differences.
#'
#' **Iterations.** `nsim` > 1 draws the fixed parameters from their joint normal distribution at the MLE
#' (`sdreport` covariance; iteration 1 is the MLE) and runs the model for each draw, so numbers, F at age, selectivity,
#' recruitment and reference points come from the same parameters in every iteration. This propagates the estimation
#' uncertainty to the numbers and F at age exactly, where an MVLN of derived quantities (ss3diags, `ssmvln()`) cannot.
#'
#' **Reference points** (`refpts`, by iteration, FLRef names): `Ftgt` (Fmsy as Fbar over the Fbar ages, with the
#' FLR definition of F at age, sexes combined), `Btgt` (SSBmsy), `MSY`, `B0` (SSB0), `R0`, `Blim` and `Bthr` (fractions
#' of SSBmsy), and `Fmsy_apical` (FLacc's F, the sum of the fleets' apical F), for the mean selectivity and fleet mix of
#' the last `nyears` years. With sex units, `fbar()` is by sex; `Ftgt` refers to both sexes together, as `fbar()` of
#' `units = "combined"`. With seasons, `harvest` and `m` are per season (they add up to the annual rates), so the
#' annual Fbar to compare with `Ftgt` is `seasonSums(fbar(stk))`; spawning (`mat`) is in season 1, at its start.
#'
#' **Stock-recruitment** (`sr`, by iteration): the relationship of the same draw as the numbers and reference points, so
#' that `FLBRP(stk)` uses matching parameters: Beverton-Holt as `bevholt` (`a`, `b`; [flacc_sr()] has the same curve
#' in steepness, R0 and SSB0, which FLBRP does not take) or hockey stick as `segreg` (`a`, `b`; FLacc's smoothing of
#' the breakpoint is not in the formula). With recruitment
#' regimes, the parameters are those of the last regime, as `refpts` ([flacc_sr()] gives the base regime). The
#' other curves (`settings$sr`) leave the slot empty.
#' @param fit a `flacc_fit` (with `sdrep` for `nsim` > 1).
#' @param nsim number of iterations (1: the MLE only).
#' @param units `"combined"` (default) or `"sex"` (unit F / M in two-sex models).
#' @param seasons keep the model's seasons (default `TRUE`); `FALSE` aggregates to annual values.
#' @param split `"catch"` or `"m"`, see above.
#' @param blim,bthr Blim and Bthr as fractions of Btgt.
#' @param target `NULL` (Btgt = SSBmsy, Ftgt = Fmsy) or an SSB/SSB0 proxy, e.g. 0.35: Btgt = 0.35 SSB0 and Ftgt the
#'   Fbar that gives it at equilibrium (see [flacc_eqcurves()]); the MSY values are then kept as `Fmsy`, `Bmsy`, `MSY`.
#' @param nyears years of the selectivity and fleet mix of the reference points.
#' @param seed random seed of the draws.
#' @param name stock name.
#' @return an `FLStockR`.
#' @seealso [flacc_flr_check()], [flacc2flr()]
#' @export
flacc2FLStockR <- function(fit, nsim = 1, units = c("combined", "sex"), seasons = TRUE, split = c("catch", "m"),
                           blim = 0.3, bthr = 0.5, nyears = 3, target = NULL, seed = 1, name = NULL) {
  if (!requireNamespace("FLCore", quietly = TRUE)) stop("flacc2FLStockR() needs FLCore")
  units <- match.arg(units); split <- match.arg(split)
  fit <- flacc_obj(fit); s <- fit$setup; yrs <- fit$data$years
  pars <- flacc_par_draws(fit, nsim, seed)
  sel.years <- utils::tail(yrs, nyears)
  AA <- list(); RP <- list(); SR <- list()
  for (i in seq_along(pars)) {
    r <- tryCatch(fit$obj$report(pars[[i]]), error = function(e) NULL)
    if (is.null(r) || !all(is.finite(r$SSB))) next
    a <- flacc_stock_arrays(fit, r, units, seasons, split)
    dr <- tryCatch(fwd_draw(fit, r, sel.years, yrs, NULL, fit$obj$env$parList(pars[[i]])$rdev, target), error = function(e) NULL)
    if (is.null(dr)) next
    rp <- dr$rp
    AA[[length(AA) + 1]] <- a
    SR[[length(SR) + 1]] <- dr[c("sr", "h", "R0e", "S0e", "bp")]
    RP[[length(RP) + 1]] <- c(Ftgt = flacc_eq_fbar_flr(fit, dr, rp[["Fmsy"]]), Btgt = rp[["SSBmsy"]],
                              MSY = if (is.null(target)) rp[["MSY"]] else rp[["MSY0"]],
                              B0 = rp[["SSB0"]], R0 = rp[["R0"]], Blim = blim * rp[["SSBmsy"]], Bthr = bthr * rp[["SSBmsy"]],
                              Fmsy_apical = if (is.null(target)) rp[["Fmsy"]] else rp[["Fmsy0"]],
                              if (!is.null(target)) c(Ytgt = rp[["MSY"]], Ftgt_apical = rp[["Fmsy"]],
                                                      Fmsy = flacc_eq_fbar_flr(fit, dr, rp[["Fmsy0"]]), Bmsy = rp[["SSBmsy0"]]))
  }
  if (length(AA) < length(pars)) message("flacc2FLStockR: ", length(pars) - length(AA), " of ", length(pars), " draws dropped (invalid state)")
  fit$obj$fn(fit$opt$par)
  stk <- flacc_stock_from_arrays(AA, fit, name)
  rp <- do.call(rbind, RP)
  refpts <- FLCore::FLPar(array(t(rp), dim = c(ncol(rp), nrow(rp)), dimnames = list(params = colnames(rp), iter = seq_len(nrow(rp)))))
  srm <- flacc_sr_model(SR)
  out <- if (is.null(srm)) FLCore::FLStockR(stk, refpts = refpts) else FLCore::FLStockR(stk, refpts = refpts, sr = srm)
  attr(out, "m_input") <- AA[[1]]$m_input
  out
}

#' Check an FLStock from FLacc against the model
#'
#' Compares the FLR quantities of a converted stock (iteration 1) with the model: SSB, catch, recruitment, survival
#' (next year's numbers from `exp(-harvest - m)`), the Baranov catch from `harvest` and `m`, m against the input M, and
#' Fbar against FLacc's own Fbar (numbers-weighted F at age, a slightly different definition).
#' @param stk an `FLStock` / `FLStockR` from [flacc2FLStockR()].
#' @param fit the `flacc_fit`.
#' @return data frame of maximum absolute relative differences (Fbar: mean).
#' @export
flacc_flr_check <- function(stk, fit) {
  r <- flacc_full_report(fit); stk <- FLCore::iter(stk, 1)
  ns <- dim(stk)[4]; rel <- function(a, b) max(abs(a / b - 1), na.rm = TRUE)
  ssb <- as.numeric(FLCore::unitSums(FLCore::ssb(stk))[, , , 1])
  # with retention the model's catch data are landings: FLR landings against them, FLR discards against the discards
  ret <- !is.null(r$Dpred)
  ct <- as.numeric(FLCore::seasonSums(FLCore::unitSums(if (ret) FLCore::landings(stk) else FLCore::catch(stk))))
  rec <- as.numeric(FLCore::unitSums(FLCore::stock.n(stk)[1, , , 1]))
  n <- FLCore::stock.n(stk)@.Data; z <- (FLCore::harvest(stk) + FLCore::m(stk))@.Data
  na <- dim(n)[1]; ny <- dim(n)[2]; pred <- obs <- numeric(0)
  for (y in seq_len(ny)) for (u in seq_len(dim(n)[3])) for (q in seq_len(ns)) {
    sv <- n[, y, u, q, 1, 1] * exp(-z[, y, u, q, 1, 1])
    if (q < ns) { obs <- c(obs, n[, y, u, q + 1, 1, 1]); pred <- c(pred, sv) }
    else if (y < ny) { obs <- c(obs, n[-1, y + 1, u, 1, 1, 1]); pred <- c(pred, sv[seq_len(na - 2)], sv[na - 1] + sv[na]) }
  }
  h <- FLCore::harvest(stk); m <- FLCore::m(stk); zz <- h + m
  bc <- h / zz * (1 - exp(-zz)) * FLCore::stock.n(stk); cn <- FLCore::catch.n(stk); ok <- cn@.Data > 1e-6 * max(cn@.Data)
  mi <- attr(stk, "m_input")
  fbar_flr <- as.numeric(FLCore::seasonSums(FLCore::unitMeans(FLCore::fbar(stk))))   # seasonal F rates add up to the annual
  out <- data.frame(quantity = c("SSB", if (ret) "landings" else "catch", "recruitment", "survival", "Baranov catch.n", "m vs input M", "Fbar vs flacc_fbar (mean)"),
             max_rel_diff = c(rel(ssb, r$SSB), rel(ct, rowSums(r$Cpred)), rel(rec, r$R), rel(obs[obs > 0], pred[obs > 0]),
                              max(abs(bc@.Data[ok] / cn@.Data[ok] - 1)),
                              if (is.null(mi)) NA else max(abs(as.numeric(m@.Data[, , , , 1, 1]) / as.numeric(mi) - 1), na.rm = TRUE),
                              mean(abs(fbar_flr / flacc_fbar(fit)$Fbar - 1))))
  if (ret) {
    ds <- as.numeric(FLCore::seasonSums(FLCore::unitSums(FLCore::discards(stk)))); dp <- rowSums(r$Dpred)
    out <- rbind(out, data.frame(quantity = "discards", max_rel_diff = rel(ds[dp > 0], dp[dp > 0])))
  }
  out
}

# Upper Cholesky factor for multivariate normal draws, crossprod(L, z) ~ N(0, V). When V is not positive definite (a
# parameter at a bound, a flat direction), the nearest positive definite covariance: negative eigenvalues set to a
# small positive value, with a warning.
chol_draws <- function(V) {
  if (any(!is.finite(V))) stop("draws need a finite covariance (sdreport failed)")
  tryCatch(chol(V), error = function(e) tryCatch(chol(V + diag(1e-8, nrow(V))), error = function(e2) {
    ev <- eigen((V + t(V)) / 2, symmetric = TRUE); dv <- pmax(ev$values, 1e-10 * max(abs(ev$values)))
    warning(sum(ev$values <= 0), " non-positive eigenvalue(s) of the covariance set to small positive values for the draws",
            call. = FALSE)
    t(ev$vectors %*% diag(sqrt(dv), length(dv)))
  }))
}
