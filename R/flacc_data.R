# Input data: FLR objects (FLQuants as FLicc, FLIndices as JABBA3) or csv files, plus life history.

`%||%` <- function(a, b) if (is.null(a)) b else a

#' Life history for FLacc (FLicc `lhpar` names)
#'
#' Takes an FLicc-style `lhpar` (`FLPar` or named list/vector with `linf`, `k`, `t0`, `M` or
#' `Mk`, `L50`, `L95`, `a`, `b`, `s` = steepness, `sigR`, `tmax`, optional `cvl` and `cvl_old` (CV of length at
#' age young and old, see `cvl_ages` in [flacc_settings()])), as returned by
#' `FLicc::lhpar_flicc()` or FLOSS `as_flr()$lhpar`, and optional biology at age (e.g. from an
#' FLStock with [flacc_biol_stock()]), which then replaces weight and maturity from the length
#' parameters.
#'
#' **Two sexes.** Give the life history by sex: an `FLPar` with a `unit` dimension holding `"F"`
#' and `"M"` (as FLicc `stocklen_sex()` and `ss3diags2::ss3_lhpar()`), a list `list(F = , M = )` of
#' `FLPar`s or named lists, or a FLOSS [FLOSS::lh_sex()] object. Females come first; spawning
#' biomass is female, recruits are split by `sex_ratio` (proportion female). Steepness and
#' `sigR` are taken from the females. Biology at age by sex: `at_age = list(F = , M = )`.
#'
#' @param lhpar life-history parameters (FLicc names), for one sex or by sex; or an FLicc `FLStockLen`
#'   (`stocklen()`, or `stocklen_sex()` for two sexes): its `lhpar` attribute, and M at length when
#'   `m_model` is not constant.
#' @param at_age optional list with `M`, `wt`, `mat`, `cwt` at age 0:tmax (by sex for two sexes).
#'   Without it, weight (a L^b; catch weight at mid-year) and maturity (logistic in length, L50,
#'   L95) are computed by growth group from each group's length at age, so fast growers are
#'   heavier and mature earlier (as FLOSS growth-group OMs).
#' @param s,sigR,tmax override `lhpar` (defaults if missing: s 0.8, sigR 0.6, tmax from 99% of
#'   Linf of the slower-growing sex).
#' @param sex_ratio proportion of females at recruitment (two sexes; default 0.5).
#' @return a list of class `flacc_biol`: the female (or only) life history at the top level and
#'   `bs`, a list by sex.
#' @export
flacc_biol <- function(lhpar, at_age = NULL, s = NULL, sigR = NULL, tmax = NULL, sex_ratio = 0.5) {
  # FLicc FLStockLen (stocklen()) or list(F, M) of them (stocklen_sex()): parameters from attr "lhpar",
  # M at length kept (a length-dependent M becomes M at age by each sex's mean length at age)
  stk <- stklen_by_sex(lhpar)
  if (!is.null(stk)) lhpar <- if (length(stk) == 2) lapply(stk, function(x) attr(x, "lhpar")) else attr(stk[[1]], "lhpar")
  ps <- lhpar_by_sex(lhpar)
  sexes <- names(ps)
  if (length(sexes) == 2 && !is.null(at_age) && !all(c("F", "M") %in% names(at_age)))
    stop("at_age for two sexes must be a list with elements F and M")
  num <- function(p, x, d = NA_real_) if (x %in% names(p) && is.finite(p[[x]])) p[[x]] else d
  tm <- vapply(ps, function(p) { k <- num(p, "k"); ceiling(num(p, "t0", 0) - log(0.01) / k) }, 1)
  tmax <- tmax %||% num(ps[[1]], "tmax", max(tm))
  ages <- 0:tmax
  bs <- lapply(sexes, function(sx) {
    p <- ps[[sx]]; aa <- if (length(sexes) == 2) at_age[[sx]] else at_age
    linf <- num(p, "linf"); k <- num(p, "k"); t0 <- num(p, "t0", 0)
    M <- num(p, "M", num(p, "Mk") * k)
    la <- pmax(linf * (1 - exp(-k * (ages - t0))), 0)
    gtg_bio <- is.null(aa) && all(is.finite(c(num(p, "a"), num(p, "b"), num(p, "L50"))))
    L50 <- num(p, "L50"); L95 <- num(p, "L95", L50 + 0.2 * linf)
    if (!is.null(aa)) {
      M_a <- aa$M; wt_a <- aa$wt; mat_a <- aa$mat; cwt_a <- aa$cwt %||% aa$wt
    } else {
      M_a <- rep(M, length(ages)); wt_a <- num(p, "a") * la^num(p, "b")
      sk <- if (is.null(stk)) NULL else stk[[if (length(stk) == 2) sx else 1]]
      if (!is.null(sk) && !identical(attr(sk, "m_model"), "constant")) {
        ml <- stklen_m(sk); M_a <- stats::approx(ml$L, ml$m, xout = pmax(la, min(ml$L)), rule = 2)$y
      }
      mat_a <- 1 / (1 + exp(-log(19) * (la - L50) / (L95 - L50))); mat_a[1] <- 0
      cwt_a <- wt_a
    }
    stopifnot(length(M_a) == length(ages), length(wt_a) == length(ages), length(mat_a) == length(ages))
    list(linf = linf, k = k, t0 = t0, M_a = as.numeric(M_a), wt_a = as.numeric(wt_a),
         mat_a = as.numeric(mat_a), cwt_a = as.numeric(cwt_a), L50 = L50, L95 = L95,
         a = num(p, "a"), b = num(p, "b"), cvl = num(p, "cvl", num(p, "CVL")), cvl_old = num(p, "cvl_old", NA), gtg_bio = gtg_bio,
         laa = aa$laa)
  })
  names(bs) <- sexes
  f <- bs[[1]]; p1 <- ps[[1]]
  structure(c(f[c("linf", "k", "t0", "M_a")],
              list(h = s %||% num(p1, "s", num(p1, "h", 0.8)), sigR = sigR %||% num(p1, "sigR", 0.6), ages = ages),
              f[c("wt_a", "mat_a", "cwt_a", "L50", "L95", "a", "b", "gtg_bio")],
              list(sexes = sexes, nsex = length(sexes), bs = bs,
                   sex_ratio = if (length(sexes) == 2) c(sex_ratio, 1 - sex_ratio) else 1)),
            class = "flacc_biol")
}

# FLicc FLStockLen input: list of FLStockLen (one, or F and M), NULL otherwise
stklen_by_sex <- function(x) {
  isl <- function(z) methods::is(z, "FLStockLen") && !is.null(attr(z, "lhpar"))
  if (isl(x)) return(list(U = x))
  if (is.list(x) && all(c("F", "M") %in% names(x)) && isl(x$F) && isl(x$M)) return(list(F = x$F, M = x$M))
  NULL
}

# add or replace life-history parameters of an FLicc FLStockLen (or stocklen_sex() list): FLicc stocklen() keeps
# only linf, k, M, Mk, L50, L95, a, b and sets s = 0.7, so t0, s, sigR, cvl, tmax can be given here
stklen_update <- function(stklen, lhpar) {
  sk <- stklen_by_sex(stklen); if (is.null(sk)) stop("stklen must be an FLicc FLStockLen or a stocklen_sex() list")
  up <- lhpar_by_sex(lhpar)
  for (sx in names(sk)) {
    u <- up[[if (sx %in% names(up)) sx else 1]]; old <- lhpar_by_sex(attr(sk[[sx]], "lhpar"))[[1]]
    old[names(u)] <- u
    attr(sk[[sx]], "lhpar") <- do.call(FLCore::FLPar, as.list(old))
  }
  if (length(sk) == 1) sk[[1]] else sk
}

# natural mortality at length (bin mid-points) of an FLicc FLStockLen
stklen_m <- function(x) {
  lens <- as.numeric(dimnames(x@m)$len); step <- c(diff(lens), utils::tail(diff(lens), 1))
  list(L = lens + step / 2, m = as.numeric(x@m[, 1, 1, 1, 1, 1]))
}

# life history by sex as a list of named numeric vectors (one element "U" for one sex)
lhpar_by_sex <- function(lhpar) {
  vec <- function(x) {
    if (methods::is(x, "FLPar")) {
      d <- dimnames(x)
      return(stats::setNames(as.numeric(x[, 1]), d$params))
    }
    unlist(x)
  }
  if (methods::is(lhpar, "FLPar")) {
    d <- dimnames(lhpar)
    if (!is.null(d$unit) && all(c("F", "M") %in% d$unit)) {
      a <- methods::as(lhpar, "array")
      ui <- which(names(d) == "unit")
      get <- function(u) { idx <- lapply(d, function(z) 1); idx$params <- seq_along(d$params); idx[[ui]] <- match(u, d$unit)
                           stats::setNames(as.numeric(do.call(`[`, c(list(a), idx))), d$params) }
      return(list(F = get("F"), M = get("M")))
    }
    return(list(U = vec(lhpar)))
  }
  if (is.list(lhpar) && all(c("F", "M") %in% names(lhpar)))
    return(list(F = vec(lhpar$F), M = vec(lhpar$M)))
  list(U = vec(lhpar))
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
  un <- dimnames(stk@m)$unit
  one <- function(u) {
    g <- function(x) rowMeans(matrix(x@.Data[, years, u, 1, 1, 1], ncol = length(years)))
    list(M = g(stk@m), wt = g(stk@stock.wt), mat = g(stk@mat), cwt = g(stk@catch.wt))
  }
  if (all(c("F", "M") %in% un)) return(list(F = one("F"), M = one("M")))
  one(1)
}

# length frequencies of a gear -> list of matrices [len, year] by sex code (F, M, U); NULL where absent.
# FLQuant: sex in the unit dimension ("F", "M", "U"; "unique", "all" and other names read as unsexed);
# a list named F/M/U of matrices or FLQuants; a plain matrix = unsexed.
flq_sex <- function(x) {
  one <- function(d) { m <- d; storage.mode(m) <- "double"; m }
  if (methods::is(x, "FLQuant")) {
    d <- x@.Data; un <- dimnames(d)[[3]]
    out <- list(F = NULL, M = NULL, U = NULL)
    for (u in seq_along(un)) {
      code <- if (un[u] %in% c("F", "M", "U")) un[u] else "U"
      m <- apply(d[, , u, 1, 1, 1, drop = FALSE], c(1, 2), sum, na.rm = TRUE)
      dimnames(m) <- dimnames(d)[1:2]
      out[[code]] <- if (is.null(out[[code]])) m else out[[code]] + m
    }
    return(out)
  }
  if (is.list(x) && !is.data.frame(x) && all(names(x) %in% c("F", "M", "U"))) {
    out <- list(F = NULL, M = NULL, U = NULL)
    for (u in names(x)) out[[u]] <- flq_sex(x[[u]])$U
    return(out)
  }
  list(F = NULL, M = NULL, U = as.matrix(x))
}
flq_mat <- function(x) { z <- flq_sex(x); Reduce(function(a, b) if (is.null(a)) b else if (is.null(b)) a else a + b, z) }

# age-length samples -> long data frame gear, year, sex, age, len, n (and timing if given):
# FLicc `alk_flicc()` objects (or lists of them), data frames with these columns (one row per fish or with
# counts n; sex optional), or a list of data frames.
alk_long <- function(alk) {
  if (is.null(alk)) return(NULL)
  if (inherits(alk, "flicc_alk")) {
    d <- alk$data; if (!"sex" %in% names(d)) d$sex <- "U"
    if (!"n" %in% names(d)) d$n <- 1
    return(data.frame(gear = alk$gears[1], year = alk$year, sex = as.character(d$sex), age = d$age, len = d$len,
                      n = d$n, timing = alk$timing %||% NA_real_, ae = NA_character_, stringsAsFactors = FALSE))
  }
  if (is.data.frame(alk)) {
    d <- alk
    if (!"n" %in% names(d)) d$n <- 1
    if (!"sex" %in% names(d)) d$sex <- "U"
    if (!"len" %in% names(d) && "len_mm" %in% names(d)) d$len <- d$len_mm / 10
    gc <- intersect(c("gear", "fleet", "source"), names(d))[1]
    if (is.na(gc)) stop("age-length data need a gear column (gear, fleet or source)")
    if (!"timing" %in% names(d)) d$timing <- NA_real_
    d <- d[is.finite(d$age) & is.finite(d$len) & d$n > 0, ]
    return(data.frame(gear = as.character(d[[gc]]), year = d$year, sex = as.character(d$sex), age = d$age,
                      len = d$len, n = d$n, timing = d$timing, ae = if ("ae" %in% names(d)) as.character(d$ae) else NA_character_,
                      stringsAsFactors = FALSE))
  }
  if (is.list(alk)) return(do.call(rbind, lapply(alk, alk_long)))
  stop("unknown age-length data format")
}

#' Ageing error matrix
#'
#' Probability of the read age given the true age, normal with SD `sd` (a number, or one per true
#' age; SS3 ageing-error definitions give the SD by age), on ages `ages` with the last age a plus
#' group.
#' @param ages ages (0:tmax).
#' @param sd SD of the read age (years), by true age or one value; 0 = exact ages.
#' @param bias mean bias of the read age (by true age or one value).
#' @return matrix true age x read age (rows sum to 1).
#' @export
ageing_error <- function(ages, sd = 0.5, bias = 0) {
  na <- length(ages); sd <- rep_len(sd, na); bias <- rep_len(bias, na)
  ub <- c(ages[-1] - 0.5, Inf); lb <- c(-Inf, ages[-1] - 0.5)
  m <- t(vapply(seq_len(na), function(i) {
    if (sd[i] <= 0) return(as.numeric(seq_len(na) == i))
    stats::pnorm(ub, ages[i] + bias[i], sd[i]) - stats::pnorm(lb, ages[i] + bias[i], sd[i])
  }, numeric(na)))
  dimnames(m) <- list(true = ages, read = ages)
  m / rowSums(m)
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
#' @param lhpar life history: [flacc_biol()], an FLicc `lhpar` (`FLPar`; then `at_age` may be given), or an FLicc
#'   `FLStockLen` from `stocklen()` (or `stocklen_sex()` for two sexes), as in `fiticc(lfd, stklen, ...)`.
#' @param stklen same as `lhpar`, by FLicc's name. With both, `stklen` is the life history and `lhpar` adds or
#'   replaces parameters (by sex as `list(F = , M = )`): FLicc `stocklen()` keeps only linf, k, M, Mk, L50, L95,
#'   a, b and sets s = 0.7, so give t0, s, sigR, cvl or tmax this way, e.g. `lhpar = list(t0 = -0.5, s = 0.75)`.
#' @param at_age optional biology at age (see [flacc_biol()]).
#' @param sel_fun named character: FLicc selectivity function of each gear with lengths.
#' @param surveys gears without catch (selectivity only, no F); default: gears not in `catch`
#'   (FLicc `settings$surveys`).
#' @param timing named list: within-year timing of each gear's length samples
#'   ([flacc_timing()]); default `"continuous"` for fleets, `0` for surveys.
#' @param index.sel named character: gear whose selectivity each index uses, or `"B"`, `"SSB"`,
#'   `"R"` (recruits, age 0; a recruitment survey) (default: a gear of the same name, else the first
#'   fleet). Model quantities without
#'   selectivity, as SS3's special surveys: `"SSB"` (30), `"R"` (33), `"dep"` (SSB/SSB0, 34), `"rdev"` (exp of the
#'   recruitment deviation, 31) and `"SSBrdev"` (SSB x exp(deviation), 32); q is fixed at 1 for the last three
#'   (`settings$q_est = TRUE` estimates it).
#' @param index.units named character: `"biomass"` (default) or `"numbers"`.
#' @param index.time named numeric: within-year timing of each index (JABBA3 `index.time`;
#'   default 0.5).
#' @param ess effective sample size cap for the length samples: number or named by gear
#'   (default 200; the input sample is min(n, ess)).
#' @param years model years (default: the catch years).
#' @param alk optional age-length samples (conditional age at length): FLicc `alk_flicc()` objects
#'   (or lists of them), or a data frame with `gear`, `year`, `age`, `len` (lower class limit, cm),
#'   optional `n` (counts) and `sex` (F, M, U), optional `timing`. Default timing: that of the
#'   gear's length samples (0.5 when the gear has none).
#' @param ageing_error optional matrix true age x read age (see [ageing_error()]), or a named list of them (ageing error
#'   by observation, as SS3's ageing error definitions): age compositions and age-length samples then give the name
#'   in a column `ae` (default the first).
#' @param age_bins optional lower limits of the read-age bins of age compositions and age-length
#'   samples (e.g. SS3 `agebin_vector`; the last bin is a plus group); default every age.
#' @param caa optional age compositions (marginal, over all lengths; SS3 age comps with
#'   `Lbin_lo = -1`): data frame `gear, year, age, n` with optional `sex` (F, M, U) and `nsamp` (input
#'   sample size; counts are rescaled to it). Predicted at the timing of the gear's length samples
#'   through its selectivity and the ageing error matrix. Both sexes in a year = one joint composition.
#' @param sex_ratio proportion of females at recruitment (two-sex life history).
#' @param wtatage optional empirical weight at age by year (as SS3 `wtatage.ss`; one sex):
#'   `list(stock = , spawn = , catch = list(<fleet> = ))`, each a matrix or data frame with years as
#'   row names (or a `year` column) and ages 0:tmax as columns: `stock` the population weight at the start of
#'   the year (SS3 fleet 0; biomass indices, B), `spawn` the spawning output at age (maturity x fecundity, SS3
#'   fleet -2; SSB), `catch` the catch weight by fleet (SS3 fleets 1, 2, ...; default `stock`). Years outside the
#'   given ones take the nearest given year. Replaces weight and maturity from the life history in the dynamics;
#'   reference points and forecasts use the mean of `flacc_settings(bio.years = )` (default the last 3 years).
#'   `M`: natural mortality at age by year (as SS3's `M_at_age`, e.g. M replaced by year with blocks), in the same
#'   format; it replaces the life history's M in the dynamics (`bio.years` mean for reference points and forecasts).
#'   `M` can be given alone (`wtatage = list(M = )`), then weight and maturity come from the life history.
#'
#' **Length data by sex** (as FLicc and SS3): sex in the `unit` dimension of each gear's
#' `FLQuant` (`"F"`, `"M"`, `"U"`; other names read as unsexed), or a list `list(F = , M = , U = )`
#' of matrices. A year with both sexes is one joint composition over length and sex (SS3 sex code
#' 3, informative on the sex ratio at length); females or males only = composition within that
#' sex (codes 1, 2); unsexed = composition of both sexes together (code 0). With a one-sex life
#' history all samples are pooled.
#' @return an object of class `flacc_data`.
#' @export
flacc_data <- function(catch, lfd, indices = NULL, lhpar = NULL, at_age = NULL, sel_fun, surveys = NULL,
                       timing = NULL, index.sel = NULL, index.units = NULL, index.time = NULL,
                       ess = 200, years = NULL, alk = NULL, ageing_error = NULL, sex_ratio = 0.5, caa = NULL, age_bins = NULL,
                       stklen = NULL, wtatage = NULL) {
  if (!is.null(stklen) && !is.null(lhpar)) { lhpar <- stklen_update(stklen, lhpar) } else lhpar <- lhpar %||% stklen
  if (is.null(lhpar)) stop("give the life history: lhpar (FLPar) or stklen (FLicc stocklen() / stocklen_sex())")
  biol <- if (inherits(lhpar, "flacc_biol")) lhpar else flacc_biol(lhpar, at_age, sex_ratio = sex_ratio)
  two <- biol$nsex == 2
  isflq <- methods::is(catch, "FLQuants") || (is.list(catch) && methods::is(catch[[1]], "FLQuant"))
  cl <- if (isflq) lapply(catch, function(x) stats::setNames(apply(x@.Data[1, , 1, , 1, 1, drop = FALSE], 2, sum), dimnames(x)$year)) else catch
  fleets <- names(cl)
  years <- years %||% sort(unique(as.numeric(unlist(lapply(cl, names)))))
  ny <- length(years)
  C <- vapply(fleets, function(f) { v <- cl[[f]][as.character(years)]; v[is.na(v)] <- 0; as.numeric(v) }, numeric(ny))
  C <- matrix(C, ny, length(fleets), dimnames = list(years, fleets))
  # catch by season (FLQuants with a season dimension)
  C_season <- NULL
  if (isflq && dim(catch[[1]])[4] > 1) {
    nse <- dim(catch[[1]])[4]
    C_season <- array(0, c(ny, nse, length(fleets)))
    for (f in seq_along(fleets)) {
      x <- catch[[fleets[f]]]; yy <- match(as.numeric(dimnames(x)$year), years); ok <- !is.na(yy)
      C_season[yy[ok], , f] <- t(matrix(x@.Data[1, ok, 1, , 1, 1], ncol = nse))
    }
    C_season[is.na(C_season)] <- 0
  }
  lsx <- lapply(if (methods::is(lfd, "FLQuants")) as.list(lfd) else lfd, flq_sex)
  lm <- lapply(lsx, function(z) Reduce(function(a, b) if (is.null(a)) b else if (is.null(b)) a else a + b, z))
  gears <- names(lm)
  if (is.null(names(sel_fun))) names(sel_fun) <- gears
  miss <- setdiff(gears, names(sel_fun))
  if (length(miss)) stop("sel_fun needs a function for gear(s): ", paste(miss, collapse = ", "))
  invisible(sel_npar(sel_fun[gears], length(biol$ages)))
  surveys <- surveys %||% setdiff(gears, fleets)
  if (any(!setdiff(gears, surveys) %in% fleets))
    stop("gears ", paste(setdiff(setdiff(gears, surveys), fleets), collapse = ", "), " have no catch; list them in surveys")
  lens <- sort(unique(as.numeric(unlist(lapply(lm, rownames)))))
  bw <- stats::median(diff(lens))
  regular <- all(abs(diff(lens) - bw) < 1e-8)
  LB <- if (regular) round(seq(min(lens), max(lens), by = bw), 8) else lens      # irregular bins (e.g. SS3 data bins)
  nlb <- length(LB)
  Lmid <- if (regular) LB + bw / 2 else c((LB[-1] + LB[-nlb]) / 2, LB[nlb] + (LB[nlb] - LB[nlb - 1]) / 2)
  timing <- timing %||% list()
  comps <- lapply(gears, function(g) {
    put <- function(m) {
      O <- matrix(0, ny, length(LB), dimnames = list(years, LB))
      if (is.null(m)) return(O)
      yy <- match(as.numeric(colnames(m)), years); ll <- match(round(as.numeric(rownames(m)), 6), round(LB, 6))
      ok <- !is.na(yy)
      O[yy[ok], ll] <- t(m[, ok, drop = FALSE])
      O
    }
    x <- lsx[[g]]
    oF <- put(x$F); oM <- put(x$M); oU <- put(x$U)
    if (!two) { oU <- oU + oF + oM; oF[] <- 0; oM[] <- 0 }
    O <- oF + oM + oU
    N <- rowSums(O)
    cap <- if (length(ess) == 1 && is.null(names(ess))) ess else ess[[g]]
    tm <- timing[[g]] %||% (if (g %in% surveys) 0 else "continuous")
    # timing by year (data.frame year, tau; e.g. SS3 survey months that vary between years): the median as the
    # gear's timing, the years' own times in timing$tau_y
    tmy <- NULL
    if (is.data.frame(tm)) { tmy <- rep(NA_real_, length(years)); tmy[match(tm$year, years)] <- tm$tau; tm <- stats::median(tm$tau) }
    tmg <- flacc_timing(tm); if (!is.null(tmy)) tmg$tau_y <- tmy
    nS <- rowSums(oF) + rowSums(oM); nU <- rowSums(oU)
    list(gear = g, obs = O, n = N, ess = ifelse(N > 0, pmin(N, cap), 0), timing = tmg,
         survey = g %in% surveys, obsF = oF, obsM = oM, obsU = oU,
         ess_s = ifelse(nS > 0, pmin(nS, cap), 0), ess_u = ifelse(nU > 0, pmin(nU, cap), 0),
         sexed = any(nS > 0))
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
      tau_y <- NULL                       # timing by year (column tau of a data.frame index)
      if (is.data.frame(x) && "tau" %in% names(x)) { tau_y <- rep(NA_real_, ny); tau_y[k[ok]] <- x$tau[ok] }
      pick <- function(v) if (!is.null(v) && nm %in% names(v)) v[[nm]] else NULL
      sel <- pick(index.sel) %||% (if (nm %in% gears) nm else fleets[1])
      if (!sel %in% c(gears, "B", "SSB", "R", "dep", "rdev", "SSBrdev"))
        stop("index.sel of ", nm, " must be a gear with lengths, 'B', 'SSB', 'R', 'dep', 'rdev' or 'SSBrdev'")
      list(name = nm, obs = I, se = SE, sel = sel, units = pick(index.units) %||% "biomass",
           tau = pick(index.time) %||% 0.5, tau_y = tau_y)
    })
    names(il) <- names(indices)
  }
  # age-length samples: counts [read age, length] by gear, year and sex code
  ages <- biol$ages; na <- length(ages)
  nab <- if (is.null(age_bins)) na else length(age_bins)
  age_index <- function(a) if (is.null(age_bins)) pmin(pmax(round(a), 0), max(ages)) + 1 else pmax(1, findInterval(round(a), age_bins))
  al <- alk_long(alk); alks <- NULL
  if (!is.null(al) && nrow(al)) {
    al <- al[al$year %in% years, ]
    if (!two) al$sex <- "U"
    al$sex[!al$sex %in% c("F", "M")] <- "U"
    al$li <- pmax(1, findInterval(al$len, LB))
    al$ai <- age_index(al$age)
    if (!"ae" %in% names(al)) al$ae <- NA_character_
    al$ae <- as.character(al$ae)
    key <- unique(al[, c("gear", "year", "sex", "ae")])
    alks <- lapply(seq_len(nrow(key)), function(i) {
      d <- al[al$gear == key$gear[i] & al$year == key$year[i] & al$sex == key$sex[i] & (al$ae %in% key$ae[i]), ]
      Nal <- matrix(0, nab, length(LB))
      ag <- stats::aggregate(d$n, list(a = d$ai, l = d$li), sum)
      Nal[cbind(ag$a, ag$l)] <- ag$x
      tmv <- d$timing[is.finite(d$timing)]
      tm <- if (length(tmv)) flacc_timing(tmv[1]) else if (key$gear[i] %in% gears) comps[[key$gear[i]]]$timing else flacc_timing(0.5)
      list(gear = key$gear[i], year = key$year[i], y = match(key$year[i], years), sex = key$sex[i],
           N = Nal, n = sum(Nal), timing = tm, ae = if (is.na(key$ae[i])) NULL else key$ae[i])
    })
  }
  # marginal age compositions: counts by read age, by gear, year and sex code
  caas <- NULL
  if (!is.null(caa) && nrow(caa)) {
    cc <- as.data.frame(caa); cc <- cc[cc$year %in% years & cc$n > 0, ]
    if (!"sex" %in% names(cc)) cc$sex <- "U"
    if (!two) cc$sex <- "U"
    cc$sex[!cc$sex %in% c("F", "M")] <- "U"
    cc$ai <- age_index(cc$age)
    if (!"ae" %in% names(cc)) cc$ae <- NA_character_
    cc$ae <- as.character(cc$ae)
    key <- unique(cc[, c("gear", "year", "ae")])
    caas <- lapply(seq_len(nrow(key)), function(i) {
      d <- cc[cc$gear == key$gear[i] & cc$year == key$year[i] & (cc$ae %in% key$ae[i]), ]
      ob <- matrix(0, nab, 3, dimnames = list(NULL, c("F", "M", "U")))
      ag <- stats::aggregate(d$n, list(a = d$ai, s = d$sex), sum)
      ob[cbind(ag$a, match(ag$s, c("F", "M", "U")))] <- ag$x
      ns <- if ("nsamp" %in% names(d)) d$nsamp[1] else sum(ob)
      cap <- if (length(ess) == 1 && is.null(names(ess))) ess else (ess[[key$gear[i]]] %||% Inf)
      tm <- if (key$gear[i] %in% gears) comps[[key$gear[i]]]$timing else flacc_timing(0.5)
      list(gear = key$gear[i], year = key$year[i], y = match(key$year[i], years), obs = ob,
           ess = min(ns, cap), timing = tm, ae = if (is.na(key$ae[i])) NULL else key$ae[i])
    })
    bad <- setdiff(unique(cc$gear), gears)
    if (length(bad)) stop("age compositions need a gear with lengths and selectivity: ", paste(bad, collapse = ", "))
  }
  ageing_errors <- NULL
  if (is.list(ageing_error) && !is.matrix(ageing_error)) { ageing_errors <- ageing_error; ageing_error <- ageing_error[[1]] }
  for (m in c(list(ageing_error), ageing_errors)) if (!is.null(m) && !all(dim(m) == c(na, na)))
    stop("ageing_error must be a ", na, " x ", na, " matrix (true age x read age, ages 0:", max(ages), ")")
  wtatage <- flacc_wtatage_years(wtatage, years, biol$ages, fleets)
  structure(list(years = years, fleets = fleets, gears = gears, surveys = surveys, C = C, wtatage = wtatage,
                 LB = LB, Lmid = Lmid, comps = comps, indices = il,
                 sel_fun = sel_fun[gears], biol = biol, alks = alks, caas = caas, ageing_error = ageing_error, ageing_errors = ageing_errors,
                 C_season = C_season,
                 age_bins = age_bins),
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
  if (length(x$caas)) cat("  age compositions:", length(x$caas), "gear-years\n")
  if (length(x$alks)) cat("  age-length samples:", length(x$alks), "keys,", sum(vapply(x$alks, `[[`, 1, "n")), "fish\n")
  cat("  ages 0-", max(x$biol$ages), ", ", length(x$LB), " length bins",
      if (x$biol$nsex == 2) ", two sexes (sexed lengths: " else "", if (x$biol$nsex == 2)
        paste0(paste(vapply(x$comps, function(g) if (g$sexed) g$gear else NA_character_, "")[vapply(x$comps, `[[`, TRUE, "sexed")], collapse = ", "), ")") else "",
      "\n", sep = "")
  invisible(x)
}

# empirical weight at age on the model years (rows) and ages (columns); missing years take the nearest given year
flacc_wtatage_years <- function(w, years, ages, fleets) {
  if (is.null(w)) return(NULL)
  one <- function(m, what) {
    if (is.null(m)) return(NULL)
    m <- as.data.frame(m, check.names = FALSE)
    yr <- if ("year" %in% names(m)) m$year else as.numeric(rownames(m))
    m <- as.matrix(m[, setdiff(names(m), "year"), drop = FALSE])
    if (ncol(m) != length(ages)) stop("wtatage ", what, ": ", ncol(m), " age columns, the model has ages 0:", max(ages))
    k <- vapply(years, function(y) which.min(abs(yr - y)), 1L)
    out <- m[k, , drop = FALSE]; dimnames(out) <- list(years, ages); storage.mode(out) <- "double"
    out
  }
  if (xor(is.null(w$stock), is.null(w$spawn))) stop("wtatage needs both stock and spawn (or neither, with M only)")
  if (is.null(w$stock) && is.null(w$M)) stop("wtatage: give stock and spawn, and/or M")
  cw <- if (!is.null(w$stock)) lapply(stats::setNames(fleets, fleets), function(f) one(w$catch[[f]] %||% w$stock, paste("catch", f)))
  out <- list(stock = one(w$stock, "stock"), spawn = one(w$spawn, "spawn"), catch = cw, M = one(w$M, "M"))
  out[!vapply(out, is.null, TRUE)]
}
