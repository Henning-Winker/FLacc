# Input data: FLR objects (FLQuants as FLicc, FLIndices as JABBA3) or csv files, plus life history.

`%||%` <- function(a, b) if (is.null(a)) b else a

#' Life history for FLacc (FLicc `lhpar` names)
#'
#' Takes an FLicc-style `lhpar` (`FLPar` or named list/vector with `linf`, `k`, `t0`, `M` or
#' `Mk`, `L50`, `L95`, `a`, `b`, `s` = steepness, `sigR`, `tmax`), as returned by
#' `FLicc::lhpar_flicc()` or FLOSS `as_flr()$lhpar`, and optional biology at age (e.g. from an
#' FLStock with [flacc_biol_stock()]), which then replaces weight and maturity from the length
#' parameters.
#'
#' @param lhpar life-history parameters (FLicc names).
#' @param at_age optional list with `M`, `wt`, `mat`, `cwt` at age 0:tmax. Without it, weight
#'   (a L^b; catch weight at mid-year) and maturity (logistic in length, L50, L95) are computed by
#'   growth group from each group's length at age, so fast growers are heavier and mature earlier
#'   (as FLOSS growth-group OMs).
#' @param s,sigR,tmax override `lhpar` (defaults if missing: s 0.8, sigR 0.6, tmax from 99% of
#'   Linf).
#' @return a list of class `flacc_biol`.
#' @export
flacc_biol <- function(lhpar, at_age = NULL, s = NULL, sigR = NULL, tmax = NULL) {
  p <- if (methods::is(lhpar, "FLPar")) stats::setNames(as.numeric(lhpar), dimnames(lhpar)$params) else unlist(lhpar)
  g <- function(x, d = NA_real_) if (x %in% names(p) && is.finite(p[[x]])) p[[x]] else d
  linf <- g("linf"); k <- g("k"); t0 <- g("t0", 0)
  M <- g("M", g("Mk") * k)
  tmax <- tmax %||% g("tmax", ceiling(t0 - log(0.01) / k))
  ages <- 0:tmax
  la <- pmax(linf * (1 - exp(-k * (ages - t0))), 0)
  gtg_bio <- is.null(at_age) && all(is.finite(c(g("a"), g("b"), g("L50"), g("L95"))))
  if (!is.null(at_age)) {
    M_a <- at_age$M; wt_a <- at_age$wt; mat_a <- at_age$mat; cwt_a <- at_age$cwt %||% at_age$wt
  } else {
    M_a <- rep(M, length(ages)); wt_a <- g("a") * la^g("b")
    mat_a <- 1 / (1 + exp(-log(19) * (la - g("L50")) / (g("L95") - g("L50")))); mat_a[1] <- 0
    cwt_a <- wt_a
  }
  stopifnot(length(M_a) == length(ages), length(wt_a) == length(ages), length(mat_a) == length(ages))
  structure(list(linf = linf, k = k, t0 = t0, M_a = as.numeric(M_a), h = s %||% g("s", g("h", 0.8)),
                 sigR = sigR %||% g("sigR", 0.6), ages = ages, wt_a = as.numeric(wt_a),
                 mat_a = as.numeric(mat_a), cwt_a = as.numeric(cwt_a),
                 L50 = g("L50"), L95 = g("L95"), a = g("a"), b = g("b"), gtg_bio = gtg_bio),
            class = "flacc_biol")
}

#' Biology at age from an FLStock
#'
#' M, maturity, stock and catch weight at age (first iteration, mean over `years`), for
#' `flacc_biol(at_age = )`.
#' @param stk an FLStock.
#' @param years years to average (default the last 3).
#' @export
flacc_biol_stock <- function(stk, years = NULL) {
  yr <- dimnames(stk@m)$year
  years <- as.character(years %||% utils::tail(yr, 3))
  g <- function(x) rowMeans(matrix(x@.Data[, years, 1, 1, 1, 1], ncol = length(years)))
  list(M = g(stk@m), wt = g(stk@stock.wt), mat = g(stk@mat), cwt = g(stk@catch.wt))
}

# FLQuant (or plain matrix) -> matrix [len, year] with numeric dimnames, units (sexes) summed
flq_mat <- function(x) {
  if (methods::is(x, "FLQuant")) {
    d <- x@.Data
    m <- apply(d[, , , 1, 1, 1, drop = FALSE], c(1, 2), sum, na.rm = TRUE)
    dimnames(m) <- dimnames(d)[1:2]
    return(m)
  }
  as.matrix(x)
}

#' Read FLacc inputs from csv files
#'
#' @param lfd csv path or data frame, long format: `gear, year, len, n` (`len` = lower class limit,
#'   cm; aliases as FLicc `lfd_flicc()`: `fleet`/`source`/`qname` for gear, `len_mm` divided by 10;
#'   `data`/`count`/`freq` for n).
#' @param catch csv path or data frame: `fleet, year, catch`.
#' @param index csv path or data frame: `index, year, value[, se]` (se = SD of the log index).
#' @return list with `lfd`, `catch` and `indices`, to pass to [flacc_data()].
#' @export
read_flacc_csv <- function(lfd = NULL, catch = NULL, index = NULL) {
  rd <- function(x) if (is.character(x)) utils::read.csv(x, stringsAsFactors = FALSE) else x
  out <- list()
  if (!is.null(lfd)) {
    l <- rd(lfd); nm <- names(l)
    gcol <- intersect(c("gear", "fleet", "source", "qname"), nm)[1]
    if (!"len" %in% nm && "len_mm" %in% nm) l$len <- l$len_mm / 10
    ncol <- intersect(c("n", "data", "count", "freq"), nm)[1]
    lens <- sort(unique(l$len))
    out$lfd <- lapply(split(l, l[[gcol]]), function(d) {
      yrs <- sort(unique(d$year))
      m <- matrix(0, length(lens), length(yrs), dimnames = list(lens, yrs))
      agg <- stats::aggregate(d[[ncol]], list(len = d$len, year = d$year), sum)
      m[cbind(match(agg$len, lens), match(agg$year, yrs))] <- agg$x
      m
    })
  }
  if (!is.null(catch)) {
    ct <- rd(catch)
    out$catch <- lapply(split(ct, ct$fleet), function(d) stats::setNames(d$catch, d$year))
  }
  if (!is.null(index)) {
    ix <- rd(index)
    out$indices <- lapply(split(ix, ix$index), function(d) d[order(d$year), ])
  }
  out
}

#' Assemble FLacc data
#'
#' @param catch catch by fleet: `FLQuants` (one `FLQuant` per fleet) or named list of named
#'   numeric vectors (names = years).
#' @param lfd length frequencies by gear: `FLQuants` (len x year [x unit = sex], as FLicc) or named
#'   list of matrices [len, year]; lengths are lower class limits.
#' @param indices abundance indices: `FLIndices` (as JABBA3 `jb3_data()`; `index.var()` holds the
#'   SE of the log index) or named list of data frames `year, value[, se]`.
#' @param lhpar life history: [flacc_biol()], or an FLicc `lhpar` (then `at_age` may be given).
#' @param at_age optional biology at age (see [flacc_biol()]).
#' @param sel_fun named character: FLicc selectivity function of each gear with lengths.
#' @param surveys gears without catch (selectivity only, no F); default: gears not in `catch`
#'   (FLicc `settings$surveys`).
#' @param timing named list: within-year timing of each gear's length samples
#'   ([flacc_timing()]); default `"continuous"` for fleets, `0` for surveys.
#' @param index.sel named character: gear whose selectivity each index uses, or `"B"`, `"SSB"`
#'   (default: a gear of the same name, else the first fleet).
#' @param index.units named character: `"biomass"` (default) or `"numbers"`.
#' @param index.time named numeric: within-year timing of each index (JABBA3 `index.time`;
#'   default 0.5).
#' @param ess effective sample size cap for the length samples: number or named by gear
#'   (default 200; the input sample is min(n, ess)).
#' @param years model years (default: the catch years).
#' @return an object of class `flacc_data`.
#' @export
flacc_data <- function(catch, lfd, indices = NULL, lhpar, at_age = NULL, sel_fun, surveys = NULL,
                       timing = NULL, index.sel = NULL, index.units = NULL, index.time = NULL,
                       ess = 200, years = NULL) {
  biol <- if (inherits(lhpar, "flacc_biol")) lhpar else flacc_biol(lhpar, at_age)
  cl <- if (methods::is(catch, "FLQuants") || (is.list(catch) && methods::is(catch[[1]], "FLQuant")))
    lapply(catch, function(x) stats::setNames(as.numeric(x@.Data[1, , 1, 1, 1, 1]), dimnames(x)$year)) else catch
  fleets <- names(cl)
  years <- years %||% sort(unique(as.numeric(unlist(lapply(cl, names)))))
  ny <- length(years)
  C <- vapply(fleets, function(f) { v <- cl[[f]][as.character(years)]; v[is.na(v)] <- 0; as.numeric(v) }, numeric(ny))
  C <- matrix(C, ny, length(fleets), dimnames = list(years, fleets))
  lm <- lapply(if (methods::is(lfd, "FLQuants")) as.list(lfd) else lfd, flq_mat)
  gears <- names(lm)
  if (is.null(names(sel_fun))) names(sel_fun) <- gears
  miss <- setdiff(gears, names(sel_fun))
  if (length(miss)) stop("sel_fun needs a function for gear(s): ", paste(miss, collapse = ", "))
  invisible(sel_npar(sel_fun[gears]))
  surveys <- surveys %||% setdiff(gears, fleets)
  if (any(!setdiff(gears, surveys) %in% fleets))
    stop("gears ", paste(setdiff(setdiff(gears, surveys), fleets), collapse = ", "), " have no catch; list them in surveys")
  lens <- sort(unique(as.numeric(unlist(lapply(lm, rownames)))))
  bw <- stats::median(diff(lens))
  LB <- seq(min(lens), max(lens), by = bw)
  timing <- timing %||% list()
  comps <- lapply(gears, function(g) {
    m <- lm[[g]]
    O <- matrix(0, ny, length(LB), dimnames = list(years, LB))
    yy <- match(as.numeric(colnames(m)), years); ll <- match(as.numeric(rownames(m)), LB)
    ok <- !is.na(yy)
    O[yy[ok], ll] <- t(m[, ok, drop = FALSE])
    N <- rowSums(O)
    cap <- if (length(ess) == 1 && is.null(names(ess))) ess else ess[[g]]
    tm <- timing[[g]] %||% (if (g %in% surveys) 0 else "continuous")
    list(gear = g, obs = O, n = N, ess = ifelse(N > 0, pmin(N, cap), 0), timing = flacc_timing(tm),
         survey = g %in% surveys)
  })
  names(comps) <- gears
  il <- NULL
  if (!is.null(indices)) {
    il <- lapply(names(indices), function(nm) {
      x <- indices[[nm]]
      if (methods::is(x, "FLIndex") || methods::is(x, "FLIndexBiomass")) {
        v <- as.numeric(x@index@.Data[1, , 1, 1, 1, 1]); y <- as.numeric(dimnames(x@index)$year)
        se <- as.numeric(x@index.var@.Data[1, , 1, 1, 1, 1])
      } else { v <- x$value; y <- x$year; se <- x$se %||% rep(NA_real_, length(v)) }
      I <- SE <- rep(NA_real_, ny)
      k <- match(y, years); ok <- !is.na(k) & is.finite(v) & v > 0
      I[k[ok]] <- v[ok]; SE[k[ok]] <- se[ok]
      sel <- index.sel[[nm]] %||% (if (nm %in% gears) nm else fleets[1])
      if (!sel %in% c(gears, "B", "SSB")) stop("index.sel of ", nm, " must be a gear with lengths, 'B' or 'SSB'")
      list(name = nm, obs = I, se = SE, sel = sel, units = index.units[[nm]] %||% "biomass",
           tau = index.time[[nm]] %||% 0.5)
    })
    names(il) <- names(indices)
  }
  structure(list(years = years, fleets = fleets, gears = gears, surveys = surveys, C = C,
                 LB = LB, Lmid = LB + bw / 2, comps = comps, indices = il,
                 sel_fun = sel_fun[gears], biol = biol),
            class = "flacc_data")
}

#' @export
print.flacc_data <- function(x, ...) {
  cat("FLacc data:", min(x$years), "-", max(x$years), "|", length(x$fleets), "fleet(s):",
      paste(x$fleets, collapse = ", "), "\n")
  for (g in x$comps) cat("  lengths", g$gear, if (g$survey) "(survey)" else "(fleet)", "-", sum(g$ess > 0),
                         "years, sel_fun", x$sel_fun[[g$gear]], ", timing", g$timing$type,
                         if (g$timing$type == "point") g$timing$tau else "", "\n")
  for (i in x$indices) cat("  index", i$name, "-", sum(!is.na(i$obs)), "years, sel", i$sel, ",", i$units,
                           ", time", i$tau, "\n")
  cat("  ages 0-", max(x$biol$ages), ", ", length(x$LB), " length bins\n", sep = "")
  invisible(x)
}
