# The FLacc model in RTMB.
#
# State N[y, (a, g, s)]: year, age 0:tmax (plus group), growth-type group, sex; vectors over rows
# (a, g, s) with ages fastest, then groups, then sexes ("blocks" b = (g, s) of `na` ages). Length at
# age by row and within-year time sits in matrices P_tau [(a, g, s), length]: precomputed when
# growth is fixed, built in the tape (RTMB::pnorm) when growth is estimated. Selectivity at age and
# catch at length are matrix products. Annual Z uses the year-mean selectivity at age over `znodes`
# (as FLOSS GTG OMs). Spawning biomass is female; recruits are split by sex ratio and group weight.
# Model structure adapted from SAMtool RCM.hpp (Blue Matter Science, GPL-3): age-structured catch
# conditioning with length selectivity mapped to age through length at age; translated to RTMB and
# extended with growth groups, sexes, age-length keys, within-year timing by data source, FLicc
# selectivity and JABBA3 index observation models.

# smooth floor (AD-safe, no overflow): ~x above lo, ~lo below
# steepness on a bounded logit, as FLSRTMB (from_logits/to_logits): h = lo + (hi - lo) plogis(theta); exact inverses
h_from_logit <- function(theta, bounds = c(0.2, 1)) bounds[1] + (bounds[2] - bounds[1]) / (1 + exp(-theta))
h_to_logit <- function(h, bounds = c(0.2, 1)) {
  u <- min(max((h - bounds[1]) / (bounds[2] - bounds[1]), 1e-6), 1 - 1e-6); log(u / (1 - u))
}

# centre of the steepness prior (and start value) when none is given: the life-history steepness in the data, a
# Beverton-Holt value, carried to the Ricker through the maximum lifetime reproductive rate alpha = 4 h / (1 - h)
# (Myers et al. 1999): Ricker steepness 0.2 alpha^0.8 (rickerSV) or SS3's Ricker parameter log(alpha) ("ricker")
h_centre <- function(settings, data) {
  hp <- settings$h.prior[1]
  if (!is.null(hp) && is.finite(hp)) return(hp)
  h <- data$biol$h
  if (settings$sr %in% c("rickerSV", "ricker") && is.finite(h) && h > 0.2 && h < 1) {
    alpha <- 4 * h / (1 - h)
    return(if (settings$sr == "rickerSV") 0.2 * alpha^0.8 else log(alpha))
  }
  h
}

# logit-scale SD for a prior on h given as a CV on the h scale: the SD of theta for which the bounded-logit-normal
# prior, centred at h_to_logit(h), has the requested CV of h (Gauss-Hermite moments; delta-method start). Very large
# CVs that the bounds cannot give return the largest reachable value with a warning.
h_cv_to_logitsd <- function(h, cv, bounds = c(0.2, 1)) {
  gh <- list(x = c(-3.4361591, -2.5327317, -1.7566836, -1.0366108, -0.3429013, 0.3429013, 1.0366108, 1.7566836, 2.5327317, 3.4361591),
             w = c(7.640433e-06, 1.343646e-03, 3.387439e-02, 2.401386e-01, 6.108626e-01, 6.108626e-01, 2.401386e-01, 3.387439e-02,
                   1.343646e-03, 7.640433e-06))
  m0 <- h_to_logit(h, bounds)
  cv_of <- function(sd) {
    v <- h_from_logit(m0 + sqrt(2) * sd * gh$x, bounds); w <- gh$w / sqrt(pi)
    mu <- sum(w * v); sqrt(sum(w * (v - mu)^2)) / mu
  }
  cmax <- cv_of(20)
  if (cv >= cmax) { warning("h prior CV ", cv, " not reachable within h.bounds; using ", signif(cmax, 2)); return(20) }
  stats::uniroot(function(sd) cv_of(sd) - cv, c(1e-6, 20))$root
}

# selectivity at age of fleet f in year y from a report (by year for time-varying gears, else constant)
vz_at <- function(r, f, y) if (!is.null(r$vz_y) && length(r$vz_y) >= f && !is.null(r$vz_y[[f]])) r$vz_y[[f]][[y]] else r$vz[[f]]
sel_at <- function(r, j, y) if (!is.null(r$sel_y) && length(r$sel_y) >= j && !is.null(r$sel_y[[j]])) r$sel_y[[j]][[y]] else r$sel[[j]]

softfloor <- function(x, lo = 1e-3, eps = 1e-3) lo + 0.5 * ((x - lo) + sqrt((x - lo)^2 + eps^2))

# precompute everything that does not depend on parameters
flacc_setup <- function(data, settings) {
  b <- data$biol; bs <- b$bs %||% list(U = b); ns <- length(bs)
  # CV of length at age by sex: one value (constant), or c(young, old) at ages cvl_ages (SS3 CV young / old);
  # from settings CVL (CVL_m for males) or the life history's cvl (and cvl_old)
  cv2 <- lapply(seq_len(ns), function(i) {
    v <- if (i == 1) settings$CVL else (settings$CVL_m %||% settings$CVL)
    if (is.null(v)) {
      c1 <- if (is.finite(bs[[i]]$cvl %||% NA)) bs[[i]]$cvl else 0.1
      v <- c(c1, if (is.finite(bs[[i]]$cvl_old %||% NA)) bs[[i]]$cvl_old else c1)
    }
    rep_len(v, 2)
  })
  cvl <- vapply(cv2, `[`, 1, 1); cvl_old <- vapply(cv2, `[`, 1, 2)
  two_cv <- any(abs(cvl - cvl_old) > 1e-12) || "cvl_old" %in% settings$est_growth
  cvp <- if (two_cv) list(A = settings$cvl_ages %||% c(min(1, max(b$ages)), max(b$ages)),
                          pattern = settings$cvl_pattern %||% "length") else NULL
  gtgs <- lapply(seq_len(ns), function(i)
    flacc_gtg(settings$ngtg, settings$maxsd, cvl[i], if (is.null(settings$cv_res)) NULL else settings$cv_res * cvl[i] / cvl[1],
              grid = settings$gtg_grid %||% "equal"))
  # areas (settings$areas): the growth groups repeated once per area, each with the area's share of the recruits;
  # rows keep their layout (age fastest, then group x area, then sex), fleets and surveys act on their area's rows
  area <- flacc_area_setup(settings$areas, data)
  ng0 <- gtgs[[1]]$n
  if (!is.null(area)) gtgs <- lapply(gtgs, function(g) { g$z <- rep(g$z, area$n); g$w <- rep(g$w, area$n) * rep(area$frac0, each = g$n)
    g$n <- g$n * area$n; g })
  # settlement groups (settings$settle with several times, shares settings$settle_frac): the growth groups repeated once
  # per settlement, each with its share of the recruits, its settlement time (st) and its age offset for growth (dt:
  # real age = age + time - dt; by default the settlement time less the earliest one)
  set_t <- as.numeric(settings$settle %||% 0); nset <- length(set_t)
  if (nset > 1) {
    if (!is.null(area)) stop("settlement groups are not yet available with areas")
    fr <- as.numeric(settings$settle_frac %||% rep(1 / nset, nset)); if (length(fr) != nset || any(fr < 0)) stop("settle_frac: one share >= 0 per settlement")
    fr <- fr / sum(fr); dts <- as.numeric(settings$settle_dt %||% (set_t - min(set_t)))
    gtgs <- lapply(gtgs, function(g) { n0 <- g$n; g$z <- rep(g$z, nset); g$w <- rep(g$w, nset) * rep(fr, each = n0)
      g$dt <- rep(dts, each = n0); g$st <- rep(set_t, each = n0); g$set <- rep(seq_len(nset), each = n0); g$n <- n0 * nset; g })
  }
  gtg <- gtgs[[1]]; rho <- gtg$cv_res / gtg$cv
  # znodes: a number of equally spaced nodes, list(tau, w), or "ss3" (SS3: the fishing selectivity at age of each
  # season from the length key at the season's middle)
  zn <- if (identical(settings$znodes, "ss3")) {
    nse_z <- as.integer(settings$nseason %||% 1); sdz <- flacc_season_dur(settings$season_dur, nse_z)
    list(tau = c(0, cumsum(sdz)[-nse_z]) + sdz / 2, w = sdz / sum(sdz), type = "nodes")
  } else if (is.list(settings$znodes)) list(tau = settings$znodes$tau, w = settings$znodes$w / sum(settings$znodes$w), type = "nodes")
  else flacc_timing("continuous", settings$znodes)
  # length keys given by time (data$biol$keys: tau, P = list over tau of a list over sexes of age x length matrices,
  # znodes = list(tau, w) for the fishing selectivity at age), e.g. SS3's keys at the start and middle of each season
  kin <- data$biol$keys
  if (!is.null(kin)) { if (!is.null(kin$znodes)) zn <- list(tau = kin$znodes$tau, w = kin$znodes$w / sum(kin$znodes$w), type = "nodes") }
  ages <- b$ages; na <- length(ages); ng <- gtg$n; nl <- length(data$LB); ny <- length(data$years)
  nb <- ng * ns; R <- na * nb
  key <- function(t) sprintf("%.6f", t)
  pla_at <- function(t) {
    if (is.null(kin)) return(pla_sex(data$LB, ages, gtgs, growth0, t, cvp))
    k <- match(key(t), key(kin$tau)); if (is.na(k)) stop("data$biol$keys: no key at time ", round(t, 6))
    do.call(rbind, lapply(seq_len(ns), function(i) do.call(rbind, rep(list(kin$P[[k]][[i]]), gtgs[[i]]$n))))
  }
  taus <- unique(c(0, 0.5, zn$tau, unlist(lapply(data$comps, function(x) c(x$timing$tau, stats::na.omit(x$timing$tau_y)))),
                   unlist(lapply(data$indices, function(x) c(x$tau, stats::na.omit(x$tau_y)))),
                   unlist(lapply(data$alks, function(x) x$timing$tau)),
                   unlist(lapply(data$caas, function(x) x$timing$tau))))
  # SS3 N_sub_seasons (settings$alk_subseasons): the length key of a sample (survey, or fishery sampled at given times)
  # is the one at the start of the sub-season that holds the sampling time; the numbers stay at the sampling time
  nsub <- settings$alk_subseasons
  nse0 <- as.integer(settings$nseason %||% 1); sd0 <- flacc_season_dur(settings$season_dur, nse0); st0 <- c(0, cumsum(sd0)[-nse0])
  ktau <- if (is.null(nsub)) function(t) t else function(t) vapply(t, function(x) {
    q <- flacc_season_of(x, st0); d <- sd0[q] / nsub; st0[q] + floor((x - st0[q]) / d + 1e-9) * d }, 1)
  taus <- unique(c(taus, ktau(taus)))
  growth0 <- lapply(seq_len(ns), function(i) structure(c(linf = bs[[i]]$linf, k = bs[[i]]$k, t0 = bs[[i]]$t0, cv = cvl[i], cv2 = cvl_old[i]),
                                                       laa = bs[[i]]$laa))
  # SS3 form: length L1 at age A1 as parameter (shared by the sexes by default), t0 derived
  gp_L1 <- identical(settings$growth_param, "L1")
  A1 <- settings$growth_A1 %||% (settings$cvl_ages %||% min(1, max(b$ages)))[1]
  L1_in <- NULL; L1_shared <- isTRUE(settings$L1_shared %||% TRUE)
  if (gp_L1) {
    L1_in <- rep_len(settings$L1 %||% vapply(growth0, function(g) vb_t0_to_L1(g[["linf"]], g[["k"]], g[["t0"]], A1), 1), ns)
    if (L1_shared) L1_in[] <- L1_in[1]
    if (any(L1_in >= vapply(growth0, function(g) g[["linf"]], 1))) stop("L1 must be below Linf")
    for (i in seq_len(ns)) growth0[[i]][["t0"]] <- vb_L1_to_t0(growth0[[i]][["linf"]], growth0[[i]][["k"]], L1_in[i], A1)
  }
  sex_offset <- isTRUE(settings$sex_offset) && ns == 2
  # two-phase growth: growth rate k2 = k x kmult from age k_change$age on, for the sexes in k_change$sex
  kch <- settings$k_change
  a2 <- rep(Inf, ns); if (!is.null(kch)) a2[kch$sex %||% seq_len(ns)] <- kch$age
  est_growth <- length(settings$est_growth) > 0 || !is.null(kch) || !is.null(settings$rp)
  P <- tP <- NULL
  if (!est_growth) {
    P <- stats::setNames(lapply(taus, pla_at), key(taus))
    tP <- lapply(P, t)
  }
  np <- sel_npar(data$sel_fun, length(data$biol$ages))
  pos <- function(a, k) (k - 1) * na + a
  src <- integer(R); plus_pos <- age0 <- integer(nb)
  for (k in seq_len(nb)) {
    for (a in 2:na) src[pos(a, k)] <- pos(a - 1, k)
    src[pos(1, k)] <- pos(1, k)
    plus_pos[k] <- pos(na, k); age0[k] <- pos(1, k)
  }
  row_sex <- rep(seq_len(ns), each = na * ng); row_age <- rep(rep(seq_len(na), ng), ns)
  ind <- lapply(seq_len(ns), function(i) as.numeric(row_sex == i))
  sc <- flacc_sexchange_setup(settings$sex_change, names(bs), ages, ng, as.integer(settings$nseason %||% 1),
                              flacc_season_dur(settings$season_dur, as.integer(settings$nseason %||% 1)))
  wb <- rep(gtg$w, ns) * rep(b$sex_ratio %||% 1, each = ng)
  # settlement shares (settings$settle_est, settings$settle_dev): estimated as a multinomial logit against the first
  # settlement, optionally with deviations by year (random walk or iid), as the recruitment split between areas
  setl <- NULL
  if (nset > 1) {
    blk <- rep(gtg$set, ns); sdv <- settings$settle_dev
    dv <- NULL
    if (!is.null(sdv)) {
      yr <- sdv$years %||% range(data$years); yi <- which(data$years >= yr[1] & data$years <= yr[2])
      dv <- list(yi = yi, sd = sdv$sd %||% 0.5, type = match.arg(sdv$type %||% "rw", c("rw", "iid")))
    }
    if (any(fr <= 0) && (isTRUE(settings$settle_est) || !is.null(dv))) stop("settle_frac: shares must be positive to be estimated")
    setl <- list(n = nset, frac0 = fr, block = blk, wb0 = wb / fr[blk], est = isTRUE(settings$settle_est) || !is.null(dv), dev = dv)
  }
  if (!is.null(area)) {
    area$row <- rep(rep(seq_len(area$n), each = ng0 * na), ns); area$block <- rep(rep(seq_len(area$n), each = ng0), ns)
    area$wb0 <- wb / area$frac0[area$block]                       # recruit weights without the area shares
    mk <- function(a) if (is.na(a)) NULL else as.numeric(area$row == a)
    area$fmask <- lapply(area$fleet, mk); area$gmask <- lapply(area$gear, mk); area$imask <- lapply(area$index, mk)
  }
  # aggregation of rows to ages: by sex code F, M, U (U = all sexes)
  Asex <- list()
  sx_names <- names(bs)
  for (code in c("F", "M", "U")) {
    keep <- if (code == "U") rep(TRUE, R) else if (code %in% sx_names) row_sex == match(code, sx_names) else rep(FALSE, R)
    A <- matrix(0, na, R); A[cbind(row_age[keep], which(keep))] <- 1
    Asex[[code]] <- A
  }
  # biology by row: weight (start of year), catch weight (mid-year) and maturity at length integrated over
  # each row's length distribution (as SS3 and FLOSS), or at age when given; male maturity 0 (female SSB).
  # Works with numeric or AD length keys.
  Lmid <- data$Lmid
  Wl <- Ml <- matrix(0, R, nl); use_len <- numeric(R)
  wt_a <- cwt_a <- mat_a <- numeric(R)
  for (i in seq_len(ns)) {
    bi <- bs[[i]]; rr <- which(row_sex == i)
    # settlement groups grow at their own real age: biology from their length keys (weight and maturity at length)
    len_bio <- isTRUE(bi$gtg_bio) || (nset > 1 && all(is.finite(c(bi$a %||% NA, bi$b %||% NA, bi$L50 %||% NA, bi$L95 %||% NA))))
    if (len_bio) {
      use_len[rr] <- 1
      Wl[rr, ] <- matrix(bi$a * Lmid^bi$b, length(rr), nl, byrow = TRUE)
      if (!(ns == 2 && i == 2))
        Ml[rr, ] <- matrix(1 / (1 + exp(-log(19) * (Lmid - bi$L50) / (bi$L95 - bi$L50))), length(rr), nl, byrow = TRUE)
    } else {
      wt_a[rr] <- rep(bi$wt_a, ng); cwt_a[rr] <- rep(bi$cwt_a, ng)
      mat_a[rr] <- if (ns == 2 && i == 2) 0 else rep(bi$mat_a, ng)
    }
  }
  not0 <- as.numeric(row_age > 1)
  ones <- rep(1, nl)
  # weight at length by row (each sex's a, b), for the mean weight of the fish a gear selects (settings$catch_wt
  # "selected", as SS3: catch weight from selectivity at length x weight at length through the length key)
  WlC <- matrix(0, R, nl)
  for (i in seq_len(ns)) if (is.finite(bs[[i]]$a %||% NA) && is.finite(bs[[i]]$b %||% NA))
    WlC[which(row_sex == i), ] <- matrix(bs[[i]]$a * Lmid^bs[[i]]$b, sum(row_sex == i), nl, byrow = TRUE)
  bio_rows <- function(P0, P5) {
    list(wt = as.vector((P0 * Wl) %*% ones) * use_len + wt_a,
         cwt = as.vector((P5 * Wl) %*% ones) * use_len + cwt_a,
         mat = as.vector((P0 * Ml) %*% ones) * use_len * not0 + mat_a)
  }
  P0n <- pla_at(0); P5n <- pla_at(0.5)
  bio0 <- bio_rows(P0n, P5n)
  M_v <- unlist(lapply(seq_len(ns), function(i) rep(bs[[i]]$M_a, ng)))
  # settlement after 1 January (SS3 Settle_Month): age-0 fish are in the stock for the part of the year after
  # settlement, so their M and F are scaled by it (a0f); dynamics, equilibria and reference points alike
  # several settlements (settlement groups): each row's own settlement time
  settle <- as.numeric(settings$settle %||% 0)
  if (any(settle < 0 | settle >= 1)) stop("settle must be in [0, 1)")
  row_grp <- rep(rep(seq_len(ng), each = na), ns)
  set_row <- if (length(settle) > 1) gtg$st[row_grp] else rep(settle, R)
  a0f <- ifelse(row_age == 1, 1 - set_row, 1)
  # with seasons: settlement at the start of a season k; age-0 fish are absent (no M, no F, not sampled) before it,
  # and the annual exposure (equilibria) is the M-weighted share of the year from k on
  nse0 <- as.integer(settings$nseason %||% 1); a0s <- NULL
  if (nse0 > 1 && any(settle > 0)) {
    sd0 <- flacc_season_dur(settings$season_dur, nse0); st0 <- c(0, cumsum(sd0)[-nse0])
    ks <- vapply(settle, function(x) { k <- which(abs(st0 - x) < 1e-6); if (!length(k)) stop("with seasons, settle must be the start of a season (",
      paste(round(st0, 4), collapse = ", "), ")"); k }, 1L)
    ks_row <- if (length(settle) > 1) ks[gtg$set[row_grp]] else rep(ks, R)
    ms0 <- rep_len(as.numeric(settings$M_season %||% 1), nse0); ms0 <- ms0 / sum(ms0 * sd0)
    ind <- lapply(seq_len(nse0), function(q) as.numeric(q >= ks_row))                     # by season: row present
    f0 <- Reduce(`+`, Map(function(i, q) ms0[q] * sd0[q] * i, ind, seq_len(nse0)))         # by row: annual exposure
    a0f <- ifelse(row_age == 1, f0, 1)
    # (a negligible M before settlement keeps Z > 0 in the catch equations of the absent rows)
    a0s <- list(M = lapply(ind, function(i) ifelse(row_age == 1, pmax(i, 1e-8) / f0, 1)), F = lapply(ind, function(i) ifelse(row_age == 1, i, 1)))
  }
  # M by season and age (biol$bs[[sex]]$M_sa: seasons x ages, e.g. SS3 seasonal M at age): rates by row and season;
  # the annual M is their duration-weighted sum
  Mrows <- NULL
  if (any(vapply(bs, function(x) !is.null(x$M_sa), TRUE))) {
    nse1 <- as.integer(settings$nseason %||% 1); sd1 <- flacc_season_dur(settings$season_dur, nse1)
    Mrows <- lapply(seq_len(nse1), function(q) unlist(lapply(seq_len(ns), function(i)
      rep(if (is.null(bs[[i]]$M_sa)) bs[[i]]$M_a else bs[[i]]$M_sa[q, ], ng))) * a0f)
    M_v <- Reduce(`+`, Map(`*`, Mrows, sd1)) / a0f
  }
  M_v <- M_v * a0f
  # male M estimated as female M at age x exp(offset)
  est_Mm <- isTRUE(settings$est_Mm) && ns == 2
  if (isTRUE(settings$est_Mm) && ns != 2) stop("est_Mm needs two sexes")
  M_vF <- rep(bs[[1]]$M_a, ng * ns) * a0f; male_row <- rep(c(0, if (ns == 2) 1), each = na * ng)
  dM0 <- if (ns == 2) log(mean(bs[[2]]$M_a) / mean(bs[[1]]$M_a)) else 0
  # Lorenzen-type M from the model's growth: M = Mref x (L / Lref)^-c at mid-year length, anchored at one sex and age
  ml <- settings$M_lorenzen
  lor <- !is.null(ml) && !isFALSE(ml)
  if (lor) {
    ml <- utils::modifyList(list(age_ref = 3, sex_ref = 1, c = 1, est_c = FALSE, c.sd = NULL, ages = NULL), as.list(ml))
    lor_ages <- ml$ages %||% 1:(na - 1)
    lor_on <- as.numeric((row_age - 1) %in% lor_ages)
    own <- identical(ml$sex_ref, "own") || identical(ml$sex_ref, 0)   # each sex anchored at its own input M
    lor_Mref <- if (!is.null(ml$Mref)) rep_len(ml$Mref, if (own) ns else 1) else if (own)
      vapply(seq_len(ns), function(i) mean(bs[[i]]$M_a[ml$age_ref + 1]), 1) else mean(bs[[min(ml$sex_ref, ns)]]$M_a[ml$age_ref + 1])
  }
  # index groups and SEs (JABBA3 conventions)
  ni <- length(data$indices)
  sets.q <- settings$sets.q %||% seq_len(ni); sets.var <- settings$sets.var %||% seq_len(ni)
  idx <- lapply(data$indices, function(ix) {
    has_se <- any(is.finite(ix$se[!is.na(ix$obs)]))
    se.min <- settings$se.min %||% (if (has_se) 0.001 else 0.1)
    se <- if (has_se) ifelse(is.finite(ix$se), ix$se, settings$se.na) else rep(0, length(ix$obs))
    ix$se_use <- pmax(se, se.min)
    ix
  })
  # age-length samples: observed length columns only
  alk <- lapply(data$alks, function(x) {
    lc <- which(colSums(x$N) > 0)
    S <- matrix(0, nl, length(lc)); S[cbind(lc, seq_along(lc))] <- 1
    list(y = x$y, sex = x$sex, gear = x$gear, timing = x$timing, N = x$N[, lc, drop = FALSE], nl_obs = colSums(x$N)[lc], S = S, lc = lc)
  })
  # joint female and male samples (settings$alk_sex_joint, SS3 Sexes = 3): the age and sex at length, one group per
  # gear and year with the same lengths; otherwise each sample is its own group (age at length given sex)
  alk_grp <- seq_along(alk)
  if (isTRUE(settings$alk_sex_joint) && length(alk)) {
    kk <- vapply(alk, function(a) paste(a$gear, a$y, paste(a$lc, collapse = ","), sep = "|"), "")
    for (i in seq_along(alk)) if (alk[[i]]$sex %in% c("F", "M")) {
      m <- which(kk == kk[i] & vapply(alk, function(a) a$sex %in% c("F", "M"), TRUE))
      alk_grp[i] <- min(m)
    }
  }
  # recruitment deviations: active years, bias-adjustment ramp (SS3, Methot & Taylor 2011), early (initial) devs
  yrs <- data$years
  ry <- settings$rec_years %||% c(yrs[2], yrs[ny])
  # a deviation in the first year (SS3: main devs from the start year) applies to age 0 of the initial numbers
  rec_on <- yrs >= ry[1] & yrs <= ry[2]
  if (settings$rec_devs == "none") rec_on[] <- FALSE
  badj <- rep(1, ny)
  if (!is.null(settings$bias_adj)) {
    ba <- settings$bias_adj; mx <- if (length(ba) >= 5) ba[5] else 1
    if (!is.null(names(ba)) && length(ba) > 5) {   # by year (SS3 biasadjuster column of the recruitment table)
      badj <- unname(ba[as.character(yrs)]); badj[is.na(badj)] <- 0; ba <- NULL
    }
  }
  if (!is.null(settings$bias_adj) && !is.null(ba)) {
    ramp <- function(y) if (y <= ba[1]) 0 else if (y < ba[2]) (y - ba[1]) / (ba[2] - ba[1]) else if (y <= ba[3]) 1 else
      if (y < ba[4]) 1 - (y - ba[3]) / (ba[4] - ba[3]) else 0
    badj <- mx * vapply(yrs, ramp, 1)
  }
  # early deviations on ages 1..n_init, at most the plus group (na ages 0..na-1; SS3 Early_InitAge reaches the plus group)
  n_init <- if (settings$rec_devs == "none") 0L else min(as.integer(settings$early_devs), na - 1L)
  # variance adjustments (SS3 var_adj): added SE of indices, multipliers of input sample sizes
  va <- settings$var_adj %||% list()
  vadj <- function(x, nm, d) vapply(nm, function(g) if (!is.null(x) && g %in% names(x)) x[[g]] else d, 1)
  # seasons (explicit seasonal dynamics): durations, starts, the znodes of each season, F shares
  nse <- as.integer(settings$nseason %||% 1)
  # season durations (fractions of the year; settings$season_dur, equal by default), starts, mid points, and relative
  # M rate by season (settings$M_season, scaled so that the year's M is unchanged)
  sdur <- flacc_season_dur(settings$season_dur, nse); sstart <- c(0, cumsum(sdur)[-nse]); smid <- sstart + sdur / 2
  mseas <- rep_len(as.numeric(settings$M_season %||% 1), nse); mseas <- mseas / sum(mseas * sdur)
  if (nse > 1) {
    taus <- unique(c(taus, smid))
    P <- if (!est_growth) stats::setNames(lapply(taus, pla_at), key(taus)) else NULL
    tP <- if (!est_growth) lapply(P, t) else NULL
  }
  zseas <- flacc_season_of(zn$tau, sstart)
  nfl <- length(data$fleets)
  fsh <- settings$season_F %||% matrix(1 / nse, nse, nfl)
  fsh <- matrix(fsh, nse, nfl); fsh <- sweep(fsh, 2, colSums(fsh), "/")
  Cs <- data$C_season
  # selectivity priors: normal on the packed (log or logit) scale of named parameters
  ss0 <- cumsum(c(0, np[-length(np)])); sp <- settings$sel_prior; spri <- NULL
  for (g in intersect(names(sp), data$gears)) for (pn in names(sp[[g]])) {
    j <- match(g, data$gears); tr <- sel_par_transform(data$sel_fun[[j]], pn, flacc_sel_scale(data)[j])
    if (is.null(tr)) stop("sel_prior: no prior on ", pn, " of ", data$sel_fun[[j]], " (", g, ")")
    spri <- rbind(spri, c(idx = unname(ss0[j] + tr$pos), mu = unname(tr$f(sp[[g]][[pn]][1])), sd = unname(sp[[g]][[pn]][2])))
  }
  # recruitment regimes: index of the regime of each year (1 = baseline)
  rr <- settings$rec_regimes
  reg_y <- if (is.null(rr)) rep(1L, length(data$years)) else 1L + findInterval(data$years, sort(rr))
  rref <- settings$rec_regime_ref %||% "last"
  reg_ref <- if (identical(rref, "last")) reg_y[length(reg_y)] else if (identical(rref, "first")) 1L else
    1L + findInterval(as.numeric(rref), sort(rr))
  hp <- settings$h.prior
  h_logitsd <- if (!is.null(settings$h.logitsd)) settings$h.logitsd else if (length(hp) >= 2 && is.finite(hp[2]))
    h_cv_to_logitsd(hp[1], hp[2], settings$h.bounds) else 1.4
  # hockey-stick breakpoint (fraction of SSB0): prior mean from hs.prior, else 0.2 / h (h of h.prior or life history)
  hsp <- settings$hs.prior; h0 <- (settings$h.prior %||% data$biol$h)[1]
  bp0 <- if (length(hsp) >= 1) hsp[1] else min(0.2 / h0, 0.95 * settings$hs.bounds[2])
  bp_logitsd <- if (length(hsp) >= 2 && is.finite(hsp[2])) h_cv_to_logitsd(bp0, hsp[2], settings$hs.bounds) else 1.4
  # time-varying selectivity (SS3 parameter deviations, random walk): one deviation per gear and year in range
  tv <- list(); ntv <- 0
  # a gear takes one spec, or an unnamed list of specs (several parameters, each with its own deviations)
  for (g in names(settings$sel_tv)) {
    xs <- settings$sel_tv[[g]]; if (!is.null(names(xs))) xs <- list(xs)
    j <- match(g, data$gears)
    if (is.na(j)) stop("sel_tv: unknown gear ", g)
    for (x in xs) {
      yr <- x$years %||% range(data$years)
      yi <- if (!is.null(x$at)) which(data$years %in% x$at) else which(data$years >= yr[1] & data$years <= yr[2])   # blocks: steps at `at`
      if (!length(yi)) stop("sel_tv (", g, "): no years in range")
      k <- x$par %||% 1
      if (k < 1 || k > np[j]) stop("sel_tv (", g, "): par must be 1..", np[j])
      tv[[paste(g, k, sep = ".")]] <- list(j = j, k = k, yi = yi, di = ntv + seq_along(yi), se = x$se %||% x$sd %||% 1,
                      keep_last = (x$link %||% 23) > 20, additive = (x$link %||% 23) %% 10 %in% c(1, 2),
                      scale = x$scale %||% (if (k == 1 && !sel_is_ss3(data$sel_fun[[j]])) "natural" else "packed"))
      ntv <- ntv + length(yi)
    }
  }
  # sex offsets of selectivity (SS3 male / female offsets of the double normal): settings$sel_sex[[gear]] =
  # list(sex = "M" or "F", the sex whose curve is offset, off = c(peak, ascend, descend, final, scale))
  so <- settings$sel_sex; so <- so[intersect(names(so), data$gears)]
  if (length(so) && ns != 2) { warning("sel_sex needs two sexes: ignored"); so <- list() }
  if (length(so) && nse > 1) stop("sel_sex is not yet available with explicit seasons")
  for (g in names(so)) if (!data$sel_fun[[g]] %in% c("ss3_dnormal", "ss3_dnormal_age")) stop("sel_sex (", g, "): only for ss3_dnormal / ss3_dnormal_age")
  ret <- flacc_retention_setup(settings, data)
  off_j <- match(names(so), data$gears)
  off <- list(j = off_j, start = (seq_along(off_j) - 1) * 5, sexi = vapply(so, function(x) match(x$sex %||% "M", c("F", "M")), 1L),
              w = lapply(so, function(x) if ((x$sex %||% "M") == "M") male_row else 1 - male_row),
              has = data$gears %in% names(so), n = 5 * length(so))
  list(nse = nse, sdur = sdur, sstart = sstart, smid = smid, mseas = mseas, spri = spri, reg_y = reg_y, reg_ref = reg_ref, tv = tv, ntv = ntv, nreg = max(reg_y), h_logitsd = h_logitsd, bp0 = bp0, bp_logitsd = bp_logitsd, zseas = zseas, fshare = fsh, Cseason = if (nse > 1) Cs else NULL,
       off = off, a0f = a0f, settle = settle, a0s = a0s, ret = ret, area = area, setl = setl, Mrows = Mrows,
       comp_link = ret$link %||% rep(NA_integer_, length(data$gears)),
       rec_mi = { rm <- settings$rec_main; if (is.null(rm)) which(rec_on) else which(rec_on & yrs >= rm[1] & yrs <= rm[2]) },
       comp_nkeep = { nk <- rep(NA_integer_, length(data$gears)); cn <- settings$comp_nkeep
         for (g in names(cn)) nk[match(g, data$gears)] <- as.integer(cn[[g]]); nk }, comp_part = ret$part %||% rep("total", length(data$gears)),
       comp_tail = flacc_comp_tail(settings$comp_tail, data, yrs),
       init_regime = settings$init_regime,
       rec_on = rec_on, badj = badj, n_init = n_init,
       badj_init = if (!is.null(settings$bias_adj_init)) rep_len(settings$bias_adj_init, max(n_init, 1)) else rep(badj[1], max(n_init, 1)),
       va_index = vadj(va$index, names(data$indices), 0), va_lfd = vadj(va$lfd, data$gears, 1),
       va_alk = vadj(va$alk, unique(c(data$gears, vapply(data$alks, `[[`, "", "gear"))), 1),
       na = na, ng = ng, ns = ns, nb = nb, R = R, nl = nl, ny = ny, nf = length(data$fleets), gtg = gtg, gtgs = gtgs,
       # data length bins wider than the grid (settings$comp_bins, lower edges among data$LB): expected numbers of the
       # grid bins pooled into the data bin that holds them
       comp_pool = if (!is.null(settings$comp_bins)) {
         tb <- findInterval(data$LB, settings$comp_bins); tb[tb < 1] <- 1
         Pcb <- matrix(0, length(data$LB), length(data$LB)); Pcb[cbind(seq_along(tb), match(settings$comp_bins[tb], data$LB))] <- 1; Pcb },
       mirror = lapply(names(settings$sel_mirror), function(g) {
         j <- match(g, data$gears); k <- match(settings$sel_mirror[[g]], data$gears)
         if (is.na(j) || is.na(k) || !identical(data$sel_fun[[j]], data$sel_fun[[k]])) stop("sel_mirror: ", g, " and its source need the same sel_fun")
         c(j, k) }),
       rho = rho, zn = zn, key = key, ktau = ktau, taus = taus, growth0 = growth0, est_growth = est_growth, two_cv = two_cv, cvp = cvp, a2 = a2,
       use_rp = !is.null(settings$rp) || "rp" %in% settings$est_growth,
       rp_sign = rep_len(sign(settings$rp %||% 1), ns),
       wt_v = bio0$wt, cwt_v = bio0$cwt, mat_v = bio0$mat, M_v = M_v, bio_rows = bio_rows,
       WlC = WlC, selwt = identical(settings$catch_wt, "selected") && any(WlC > 0),
       gp_L1 = gp_L1, A1 = A1, L1_in = L1_in, L1_shared = L1_shared, sex_offset = sex_offset,
       est_Mm = est_Mm, M_vF = M_vF, male_row = male_row, dM0 = dM0,
       est_M = isTRUE(settings$est_M), M_ref = { m1 <- bs[[1]]$M_a; stats::median(m1[m1 > 0]) },
       lor = lor, lor_on = if (lor) lor_on, lor_age = if (lor) ml$age_ref, lor_sex = if (lor) (if (own) 0 else min(ml$sex_ref, ns)),
       lor_Mref = if (lor) lor_Mref, lor_c = if (lor) ml$c, lor_est = lor && isTRUE(ml$est_c), lor_csd = if (lor) ml$c.sd,
       P = P, tP = tP, sel_start = cumsum(c(0, np[-length(np)])), sel_n = np,
       sel_age = vapply(data$gears, function(g) sel_is_age(data$sel_fun[[g]]), TRUE),
       wtaa = flacc_wtaa_rows(data, row_age, nse, settings),
       # x of each gear's selectivity: ages, or lengths at the bin midpoints
       sel_x = lapply(data$gears, function(g) { f <- data$sel_fun[[g]]
         if (sel_is_age(f)) data$biol$ages else data$Lmid }),   # SS3 size forms too: SS3 evaluates them at bin midpoints
       sel_scale = flacc_sel_scale(data),
       src = src, plus_pos = plus_pos, age0 = age0, wb = wb, wg = wb, row_sex = row_sex, row_age = row_age, sc = sc,
       ind = ind, Asex = Asex, sexes = sx_names,
       fleet_gear = match(data$fleets, data$gears), hybrid = flacc_F_method(data, settings), hyb_iter = settings$hybrid_iter %||% 6,
       nsp = (if (is.list(settings$spinup)) settings$spinup$n) %||% 0, spin = seq_len(ny) <= ((if (is.list(settings$spinup)) settings$spinup$n) %||% 0),
       spin_share = if (is.list(settings$spinup)) settings$spinup$share,
       Linf = b$linf, sigR = settings$sigR %||% b$sigR, ni = ni, idx = idx, alk = alk, alk_grp = alk_grp,
       AE = data$ageing_error,
       sets.q = sets.q, sets.var = sets.var, nq = max(c(0, sets.q)), nv = max(c(0, sets.var)))
}

#' Start values of FLacc parameters
#' @param data [flacc_data()].
#' @param settings [flacc_settings()].
#' @export
flacc_start <- function(data, settings = flacc_settings()) {
  s <- flacc_setup(data, settings); b <- data$biol
  Sm <- unlist(lapply(data$gears, function(g) {
    sc <- s$sel_scale[match(g, data$gears)]
    if (sel_is_age(data$sel_fun[[g]])) {     # modal age of the gear's age compositions (else age 2)
      ca <- Filter(function(x) x$gear == g, data$caas)
      am <- if (length(ca)) { o <- Reduce(`+`, lapply(ca, function(x) rowSums(x$obs))); (data$age_bins %||% b$ages)[which.max(o)] } else 2
      am <- max(am, 0.5)
      return(sel_start(data$sel_fun[[g]], am / max(b$ages), am, nage = length(b$ages)))
    }
    o <- colSums(data$comps[[g]]$obs)
    lm <- if (sum(o) > 0) data$Lmid[which.max(o)] else stats::median(data$Lmid)
    sel_start(data$sel_fun[[g]], lm / b$linf, lm)
  }))
  bpr <- sum(exp(-cumsum(c(0, b$M_a[-length(b$M_a)]))) * b$wt_a)
  gv <- function(x) vapply(s$growth0, function(g) g[[x]], 1)
  list(log_R0 = if (isTRUE(settings$catch_free) || sum(data$C) <= 0) log(1000 / bpr) else log(max(rowSums(data$C)) / 0.15 / bpr),
       log_F = matrix(log(0.2), s$ny * (if (is.null(s$Cseason)) 1 else s$nse), s$nf),
       rdev = rep(0, s$ny), rdev_init = rep(0, max(1, s$n_init)), log_Fsp = rep(log(0.1), max(1, s$nsp)),
       log_sigR = log(s$sigR), atanh_rho = atanh(max(min(settings$rho_R %||% 0, 0.95), -0.95)), Sm = Sm, log_Finit = log(pmax(as.vector(settings$Finit %||% 0.1), 1e-12)),
       log_rmult = rep(0, max(1, length(settings$rec_regimes))),
       logit_h = if (identical(settings$sr, "hockey")) 0 else h_to_logit(h_centre(settings, data), settings$h.bounds),
       log_dm = rep(log(50), length(data$gears)), sel_dev = rep(0, max(1, s$ntv)),
       log_rinit = settings$init_regime$start %||% 0,
       ret_par = if (is.null(s$ret$f)) 0 else cbind(s$ret$infl, log(s$ret$width)),
       ret_dev = if (is.null(s$ret$ndev) || s$ret$ndev == 0) 0 else unlist(lapply(s$ret$dev, function(d) d$start)),
       area_x = if (is.null(s$area)) 0 else log(s$area$frac0[-1] / s$area$frac0[1]),
       area_dev = if (is.null(s$area$dev)) 0 else matrix(0, length(s$area$dev$yi), s$area$n - 1),
       set_x = if (is.null(s$setl)) 0 else log(s$setl$frac0[-1] / s$setl$frac0[1]),
       set_dev = if (is.null(s$setl$dev)) 0 else matrix(0, length(s$setl$dev$yi), s$setl$n - 1),
       sel_off = if (s$off$n) unlist(lapply(settings$sel_sex[data$gears[s$off$j]], function(x) x$off %||% c(0, 0, 0, 0, 1))) else 0,
       log_cmult = log(vapply(data$fleets, function(f) { v <- settings$catch_mult[f]; if (length(v) && is.finite(v)) v else 1 }, 1)),
       log_q = rep(0, s$nq), q_pow = rep(0, max(1, s$ni)), log_sdi = if (!is.null(settings$sdi.start)) log(rep_len(settings$sdi.start, s$nv)) else rep(log(0.1), s$nv),
       log_linf = flacc_growth_pars(gv("linf"), gv("k"), gv("t0"), s)$log_linf,
       log_k = flacc_growth_pars(gv("linf"), gv("k"), gv("t0"), s)$log_k, t0 = gv("t0"),
       log_L1 = log(s$L1_in %||% rep(1, s$ns)), log_dM = s$dM0, log_Mmult = 0, log_cM = log(s$lor_c %||% 1), log_kmult = log(settings$k_change$kmult %||% 1), log_l2mult = log(settings$k_change$l2mult %||% 1), log_rp = log(abs(rep_len(settings$rp %||% 1, s$ns))),
       log_cvl = log(gv("cv")), log_cvl2 = log(gv("cv2")))
}

# equilibrium numbers per recruit by row for total mortality Z (vector over rows; nb blocks of na ages)
eq_npr <- function(Z, na, nb, wb, sc = NULL, Zs = NULL) {
  "[<-" <- RTMB::ADoverload("[<-")
  if (!is.null(sc)) return(eq_npr_sc(Z, na, wb, sc, Zs))
  n <- Z * 0
  for (k in seq_len(nb)) {
    r <- (k - 1) * na
    n[r + 1] <- wb[k]
    for (a in 2:na) n[r + a] <- n[r + a - 1] * exp(-Z[r + a - 1])
    n[r + na] <- n[r + na] / (1 - exp(-Z[r + na]))
  }
  n
}

# composition likelihood (FLicc obs_model): o = observed counts scaled to the input sample size
comp_nll <- function(o, p, n, settings, log_dm, add = 0) {
  if (add > 0) {          # SS3 addtocomp: a constant added to observed and expected proportions, renormalized
    k <- length(p); o <- ((o / n + add) / (1 + k * add)) * n; p <- (p + add) / (1 + k * add)
  }
  if (settings$obs_model == "mn") return(-sum(o * log(p)))
  a0 <- if (settings$dm_theta == "linear") exp(log_dm) * n else exp(log_dm)
  -(lgamma(a0) - lgamma(n + a0) + sum(lgamma(o + a0 * p) - lgamma(a0 * p)))
}

# Growth fixed (no growth parameter estimated, including Richards/Schnute shape and two-phase growth): compute the
# length keys and the biology at length once from the parameter values, so the tape does not rebuild them at every
# evaluation (about twice as fast). Same formulas as the in-tape branch of flacc_objective().
# F method by fleet (SS3 F_Method 2 / 3 / 4): TRUE = hybrid (F solved from the catch inside the model), FALSE = F as a
# parameter. settings$F_method: "parameter", "hybrid", "auto" (default) or a named vector by fleet. "auto": the fleet
# split read from SS3 (settings$F_param_fleets, set by the SS3 converters) if given; otherwise the fleet with the
# largest catch as parameters and the others hybrid, except fleets whose catch SD is above 0.1 (not meant to be exact). With
# seasons, hybrid F is solved season by season (from the catch by season, or the annual catch x the season's F share).
flacc_F_method <- function(data, settings) {
  fl <- data$fleets; fm <- settings$F_method %||% "auto"
  out <- if (length(fm) > 1 || (!is.null(names(fm)) && length(fm) == 1 && names(fm) %in% fl)) {
    v <- rep("parameter", length(fl)); names(v) <- fl
    v[intersect(names(fm), fl)] <- fm[intersect(names(fm), fl)]; v == "hybrid"
  } else switch(fm,
    parameter = rep(FALSE, length(fl)),
    hybrid = rep(TRUE, length(fl)),
    auto = {
      if (!is.null(settings$F_param_fleets)) !(fl %in% settings$F_param_fleets)
      else {
        # the fleet with the largest catch keeps F as parameters (SS3: high-F fleets do better as parameters; with
        # every fleet hybrid the hake base did not converge), the others are hybrid if their catch is taken as exact
        h <- flacc_catch_sd(settings$catch.sd, fl) <= 0.1
        h[which.max(colSums(data$C))] <- FALSE
        h
      }
    },
    stop("F_method: 'parameter', 'hybrid', 'auto' or a named vector by fleet"))
  stats::setNames(out, fl)
}

# Hybrid F (SS3 F_Method 3): F of the hybrid fleets solved from their catch in year y. Start from Pope's
# approximation (catch / exploitable biomass at mid-year after half of M), then fixed-point steps
# F <- F x C / C(F) on the Baranov catch equation, with the parameter fleets' F held at their values; a fixed number
# of steps keeps it differentiable. F is capped smoothly at 10.
hybrid_F <- function(Fy, N, M, vz, cwt, Cobs, hyb, niter = 6, dt = 1, yv = NULL) {
  "[<-" <- RTMB::ADoverload("[<-"); "c" <- RTMB::ADoverload("c")
  # F rates over a period of length dt (1 = the year; a season's duration with seasons)
  nf <- length(vz); Nm <- N * exp(-0.5 * M * dt)
  cap <- function(x) 10 - softfloor(10 - x, 0, 1e-3) + 0 * x
  for (f in which(hyb & Cobs <= 0)) Fy[f] <- 0 * Fy[f]          # no catch: no F
  hc <- which(hyb & Cobs > 0)
  cw <- function(f) if (is.list(cwt)) cwt[[f]] else cwt
  # biomass of the catch per selected fish by row: selectivity x catch weight, or the fleet's retained-catch vector
  yw <- function(f) if (!is.null(yv) && !is.null(yv[[f]])) yv[[f]] else vz[[f]] * cw(f)
  for (f in hc) {
    B <- sum(yw(f) * Nm)
    Fy[f] <- cap(log(1 + Cobs[f] / B) / dt)                     # Pope-type start
  }
  for (it in seq_len(niter)) {
    Z <- M; for (f in seq_len(nf)) Z <- Z + Fy[f] * vz[[f]]
    surv <- N * (1 - exp(-Z * dt)) / Z
    for (f in hc) {
      Cf <- if (is.null(yv) || is.null(yv[[f]])) Fy[f] * sum(vz[[f]] * surv * cw(f)) else Fy[f] * sum(yv[[f]] * surv)
      Fy[f] <- cap(Fy[f] * Cobs[f] / (Cf + 1e-12))
    }
  }
  Fy
}

# within-year sampling nodes of compositions taken through the year ("continuous" timing): fewer nodes (e.g. 4,
# quarterly) make each evaluation cheaper; point timings (surveys) are kept
flacc_comp_nodes <- function(data, nodes) {
  re <- function(x) { if (identical(x$timing$type, "continuous")) x$timing <- flacc_timing("continuous", nodes); x }
  for (k in c("comps", "alks", "caas")) if (!is.null(data[[k]])) data[[k]] <- lapply(data[[k]], re)
  data
}

flacc_precompute_growth <- function(s, data, par) {
  ns <- s$ns
  if (s$sex_offset) { linf <- exp(par$log_linf[1] + c(0, par$log_linf[2])); k <- exp(par$log_k[1] + c(0, par$log_k[2])) }
  else { linf <- exp(par$log_linf); k <- exp(par$log_k) }
  t0 <- par$t0
  if (s$gp_L1) { L1 <- exp(par$log_L1); if (s$L1_shared) L1 <- L1[rep(1, ns)]; t0 <- s$A1 + log(1 - L1 / linf) / k }
  k2 <- k * exp(par$log_kmult); l2m <- exp(par$log_l2mult) + 0 * k
  rp <- if (s$use_rp) s$rp_sign * exp(par$log_rp) else NULL
  cvl <- exp(par$log_cvl); cvl2 <- if (s$two_cv) exp(par$log_cvl2) else cvl
  PL <- stats::setNames(lapply(s$taus, function(t)
    pla_ad(data$LB, data$biol$ages, s$gtg$z, s$rho, linf, k, t0, cvl, t, cvl2, s$cvp, k2, s$a2, l2m, rp, s$rp_sign, dt = s$gtg$dt)), s$key(s$taus))
  PL <- lapply(PL, function(m) matrix(as.numeric(m), nrow(m), ncol(m)))
  bio <- s$bio_rows(PL[[s$key(0)]], PL[[s$key(0.5)]])
  s$P <- PL; s$tP <- lapply(PL, t)
  s$wt_v <- as.numeric(bio$wt); s$cwt_v <- as.numeric(bio$cwt); s$mat_v <- as.numeric(bio$mat)
  s$est_growth <- FALSE; s$growth_frozen <- TRUE
  s
}

flacc_objective <- function(data, settings, s) {
  b <- data$biol
  M_v <- s$M_v
  ztau <- s$zn$tau; zw <- s$zn$w
  lam_l <- vapply(data$gears, function(g) settings$lambda.lfd[[g]] %||% 1, 1)
  lam_i <- vapply(names(data$indices), function(g) settings[["lambda"]][[g]] %||% 1, 1)
  qpr <- if (is.null(settings$q)) NULL else matrix(settings$q, ncol = 3, byrow = !is.matrix(settings$q))
  ns <- s$ns; two <- ns == 2
  gv <- function(x) vapply(s$growth0, function(g) g[[x]], 1)
  g0 <- list(linf = gv("linf"), k = gv("k"), t0 = gv("t0"), cv = gv("cv"), cv2 = gv("cv2"))
  # ageing error and read-age bins as one matrix (read bins x true ages)
  AEB <- if (is.null(s$AE)) diag(s$na) else s$AE
  if (!is.null(data$age_bins)) {
    ab <- data$age_bins; bi <- pmax(1, findInterval(data$biol$ages, ab))
    Bm <- matrix(0, s$na, length(ab)); Bm[cbind(seq_len(s$na), bi)] <- 1
    AEB <- AEB %*% Bm
  }
  tAE <- if (is.null(s$AE) && is.null(data$age_bins)) NULL else t(AEB)
  # ageing error by observation (a named list of matrices; caas / alks carry the name in $ae, as SS3's Ageerr)
  tAEs <- NULL
  if (!is.null(data$ageing_errors)) tAEs <- lapply(data$ageing_errors, function(m) {
    M <- m
    if (!is.null(data$age_bins)) M <- M %*% Bm
    t(M) })
  tAE_of <- function(x) if (!is.null(x$ae) && !is.null(tAEs[[x$ae]])) tAEs[[x$ae]] else tAE
  # SS3 addtocomp by data type and gear (settings$add_to_comp = list(len = c(gear = ), age = c(gear = )))
  addc <- function(kind, g) { v <- settings$add_to_comp[[kind]]; if (is.null(v)) 0 else if (is.null(names(v))) v[1] else if (g %in% names(v)) v[[g]] else 0 }
  function(par) {
    "[<-" <- RTMB::ADoverload("[<-"); "c" <- RTMB::ADoverload("c")
    RTMB::getAll(par)
    # exact sum-to-zero of the main recruitment deviations (settings$rec_sum0 = "exact", SS3 do_recdev 1): the last
    # main deviation is minus the sum of the others
    if (identical(settings$rec_sum0, "exact")) { "[<-" <- RTMB::ADoverload("[<-"); mi <- s$rec_mi; rdev[mi[length(mi)]] <- -sum(rdev[mi[-length(mi)]]) }
    R0 <- exp(log_R0); sigR <- exp(log_sigR)
    # steepness: fixed, or estimated on a bounded logit (FLSRTMB) with a normal prior on that scale
    hs <- settings$sr == "hockey"
    h <- if (isTRUE(settings$est_h) && !hs) h_from_logit(logit_h, settings$h.bounds) else b$h
    bp <- if (hs) { if (isTRUE(settings$est_h)) h_from_logit(logit_h, settings$hs.bounds) else s$bp0 } else 0 * R0
    rmult <- if (s$nreg > 1) exp(c(0 * log_R0, log_rmult[seq_len(s$nreg - 1)])) else exp(0 * log_R0)
    rtype <- settings$rec_regime_type
    if (s$sex_offset) {   # male = female x exp(offset)
      linf <- exp(log_linf[1] + c(0 * log_linf[1], log_linf[2])); k <- exp(log_k[1] + c(0 * log_k[1], log_k[2]))
    } else { linf <- exp(log_linf); k <- exp(log_k) }
    if (s$gp_L1) {        # SS3 form: L1 at A1 (shared), t0 derived
      L1 <- exp(log_L1); if (s$L1_shared) L1 <- L1[rep(1, ns)]
      t0 <- s$A1 + log(1 - L1 / linf) / k
    }
    k2 <- k * exp(log_kmult)    # growth rate after the k_change age (two-phase growth; unused without k_change)
    l2m <- exp(log_l2mult) + 0 * k; linf2 <- linf * l2m   # second asymptote (= linf unless estimated)
    rp <- if (s$use_rp) s$rp_sign * exp(log_rp) else NULL     # Richards shape (NULL: von Bertalanffy); sign fixed
    if (s$est_Mm) M_v <- s$M_vF * exp(log_dM * s$male_row)
    if (s$lor) {           # Lorenzen M at mid-year length, ages in lor_on; other ages keep M_v
      rsx <- s$row_sex; La <- vb_mu(s$row_age - 0.5, linf[rsx], k[rsx], t0[rsx], k2[rsx], s$a2[rsx], linf2[rsx], if (is.null(rp)) NULL else rp[rsx], s$rp_sign[rsx])
      sr <- if (s$lor_sex == 0) rsx else rep(s$lor_sex, length(rsx))   # anchor: own sex or one sex
      Lref <- 0 * La                                                    # mean mid-year length over the anchor ages
      for (aa in s$lor_age) Lref <- Lref + vb_mu(rep(aa + 0.5, length(sr)), linf[sr], k[sr], t0[sr], k2[sr], s$a2[sr], linf2[sr], if (is.null(rp)) NULL else rp[sr], s$rp_sign[sr])
      Lref <- Lref / length(s$lor_age)
      Mr <- if (s$lor_sex == 0) s$lor_Mref[rsx] else s$lor_Mref
      Ml <- Mr * exp(-exp(log_cM) * log(La / Lref))
      if (s$est_Mm) Ml <- Ml * exp((log_dM - s$dM0) * s$male_row)   # male M scaled from its input ratio to females
      M_v <- M_v * (1 - s$lor_on) + Ml * s$a0f * s$lor_on
    }
    # natural mortality estimated (settings$est_M, SS3 NatM with a prior): a multiplier on M at all ages and sexes
    Mmult <- exp(log_Mmult); if (s$est_M) M_v <- M_v * Mmult
    cvl <- exp(log_cvl); cvl2 <- if (s$two_cv) exp(log_cvl2) else cvl
    # length keys and biology: precomputed, or in the tape when growth is estimated
    if (s$est_growth) {
      PL <- stats::setNames(lapply(s$taus, function(t)
        pla_ad(data$LB, b$ages, s$gtg$z, s$rho, linf, k, t0, cvl, t, cvl2, s$cvp, k2, s$a2, l2m, rp, s$rp_sign, dt = s$gtg$dt)), s$key(s$taus))
      tPL <- lapply(PL, t)
      bio <- s$bio_rows(PL[[s$key(0)]], PL[[s$key(0.5)]])
      wt_v <- bio$wt; cwt_v <- bio$cwt; mat_v <- bio$mat
    } else {
      PL <- s$P; tPL <- s$tP
      wt_v <- s$wt_v; cwt_v <- s$cwt_v; mat_v <- s$mat_v
    }
    # empirical weight at age by year (SS3 wtatage): stock weight, spawning output (maturity x fecundity) and
    # catch weight by fleet, by year and row; else the constant biology
    wtaa <- s$wtaa
    wt_at <- function(y) if (is.null(wtaa$wt)) wt_v else wtaa$wt[y, ]
    fec_at <- function(y) if (is.null(wtaa$fec)) wt_v * mat_v else wtaa$fec[y, ]
    cwt_at <- function(f, y) if (is.null(wtaa$cwt)) cwt_v else wtaa$cwt[[f]][y, ]
    # natural mortality by year (wtatage M: M at age by year), else the life history's (or Lorenzen / estimated) M
    M_at <- function(y) if (is.null(wtaa$M)) M_v else wtaa$M[y, ] * s$a0f * (if (s$est_M) Mmult else 1)
    # a floor of 1e-6 keeps predicted catch and indices positive when a curve moves off the data
    # SS3: below the first data length bin (settings$sel_minL, its mid-length), selectivity of the SS3 forms is that
    # at the first data bin times (L / minL)^2
    lowL <- function(v, j) {
      if (is.null(settings$sel_minL) || s$sel_age[j] || !startsWith(data$sel_fun[[j]], "ss3")) return(v)
      x <- s$sel_x[[j]]; k <- which.min(abs(x - settings$sel_minL)); m <- as.numeric(seq_along(x) >= k)
      v * m + v[k] * (1 - m) * (x / x[k])^2 }
    sel <- lapply(seq_along(data$gears), function(j)
      1e-6 + (1 - 1e-6) * lowL(sel_packed(s$sel_x[[j]], data$sel_fun[[j]], Sm[s$sel_start[j] + seq_len(s$sel_n[j])], s$sel_scale[j]), j))
    # time-varying selectivity: random walk of one parameter (SS3 dev_link 3 / 23); sel_y[[j]][[y]] by year
    sel_y <- pyj <- vector("list", length(data$gears))
    tvj <- vapply(s$tv, `[[`, 0, "j")
    for (j in unique(tvj)) {
      p <- Sm[s$sel_start[j] + seq_len(s$sel_n[j])]
      # random-walk path of each varying parameter of this gear, by year
      paths <- lapply(s$tv[tvj == j], function(tv) {
        d <- sel_dev[tv$di] * tv$se; cur <- 0 * p[tv$k]; pa <- vector("list", s$ny)
        for (y in seq_len(s$ny)) {
          m <- match(y, tv$yi)
          if (!is.na(m)) cur <- (if (isTRUE(tv$additive)) 0 * cur else cur) + d[m]
          else if (isTRUE(tv$additive) || (y > max(tv$yi) && !tv$keep_last)) cur <- 0 * p[tv$k]
          pa[[y]] <- cur
        }
        list(k = tv$k, scale = tv$scale, pa = pa) })
      out <- pys <- vector("list", s$ny)
      for (y in seq_len(s$ny)) {
        py <- p
        for (ph in paths) { kp <- ph$k; base <- p[kp]; cur <- ph$pa[[y]]   # kp, not k: k is the growth parameter
          sc <- s$sel_scale[j]
          pk <- if (ph$scale == "natural") log(softfloor(exp(base) * sc + cur, 1e-3 * sc, 1e-3 * sc) / sc) else base + cur
          py <- c(py[seq_len(kp - 1)], pk, py[-seq_len(kp)]) }
        out[[y]] <- 1e-6 + (1 - 1e-6) * lowL(sel_packed(s$sel_x[[j]], data$sel_fun[[j]], py, s$sel_scale[j]), j); pys[[y]] <- py
      }
      sel_y[[j]] <- out; pyj[[j]] <- pys
    }
    selj <- function(j, y) if (is.null(sel_y[[j]])) sel[[j]] else sel_y[[j]][[y]]
    # sex offsets (SS3): the offset sex's curve from the gear's parameters plus the offsets (peak, ascending and
    # descending width, final) times the apical scale; selo[[j]] (and selo_y by year with time-varying selectivity)
    selo <- selo_y <- vector("list", length(data$gears))
    if (s$off$n) for (ko in seq_along(s$off$j)) {
      j <- s$off$j[ko]; o <- sel_off[s$off$start[ko] + 1:5]
      mk <- function(p) 1e-6 + (1 - 1e-6) * o[5] * lowL(ss3_dnormal(s$sel_x[[j]], p + c(o[1], 0, o[2], o[3], 0, o[4])), j)
      selo[[j]] <- mk(Sm[s$sel_start[j] + seq_len(s$sel_n[j])])
      if (!is.null(sel_y[[j]])) selo_y[[j]] <- lapply(seq_len(s$ny), function(y) mk(pyj[[j]][[y]]))
    }
    # mirrored selectivity (settings$sel_mirror, SS3 size pattern 5 / 15): the gear takes its source gear's curve
    for (mm in s$mirror) { sel[[mm[1]]] <- sel[[mm[2]]]; sel_y[mm[1]] <- list(sel_y[[mm[2]]]) }
    seloj <- function(j, y) if (is.null(selo_y[[j]])) selo[[j]] else selo_y[[j]][[y]]
    kof <- function(j) match(j, s$off$j)
    # selectivity of sex i (1 F, 2 M) for gear j in year y
    sel_sex <- function(j, y, i) if (s$off$has[j] && i == s$off$sexi[kof(j)]) seloj(j, y) else selj(j, y)
    # vulnerability of each row (age x growth group x sex) to gear j in year y at time tau: through the
    # length keys for selectivity at length, directly for selectivity at age
    kt <- s$ktau %||% function(t) t                # key time of a sample (SS3 sub-seasons), see flacc_setup
    rowv <- function(j, sv, tau) if (s$sel_age[j]) sv[s$row_age] else as.vector(PL[[s$key(kt(tau))]] %*% sv)
    vrow <- function(j, y, tau) {
      v <- rowv(j, selj(j, y), tau)
      if (s$off$has[j]) { w <- s$off$w[[kof(j)]]; v <- v * (1 - w) + rowv(j, seloj(j, y), tau) * w }
      v
    }
    # selected biomass per fish of each row at time tau: sum_L key x sel x w(L) (biomass indices with catch_wt "selected")
    rowvw <- function(sv, tau) as.vector((PL[[s$key(kt(tau))]] * s$WlC) %*% sv)
    vrow_w <- function(j, y, tau) {
      v <- rowvw(selj(j, y), tau)
      if (s$off$has[j]) { w <- s$off$w[[kof(j)]]; v <- v * (1 - w) + rowvw(seloj(j, y), tau) * w }
      v
    }
    mkvz1 <- function(sv, j) {
      if (s$sel_age[j]) return(sv[s$row_age])
      v <- 0
      for (kk in seq_along(ztau)) v <- v + zw[kk] * (PL[[s$key(ztau[kk])]] %*% sv)
      as.vector(v)
    }
    # with sex offsets (so: the offset sex's selectivity), rows of that sex take its curve
    mkvz <- function(sv, j, so = NULL) {
      v <- mkvz1(sv, j)
      if (!is.null(so)) { w <- s$off$w[[kof(j)]]; v <- v * (1 - w) + mkvz1(so, j) * w }
      v * s$a0f          # age 0: fished after settlement only
    }
    # retention at length by fleet (NULL: all retained) and the dead share of the catch (retained + discards x
    # discard mortality): Z takes the dead catch, the catch data the retained catch
    retL <- dmL <- retLy <- vector("list", s$nf)
    rfun <- function(k, infl) s$ret$asym[k] / (1 + exp(-(data$Lmid - infl) / exp(ret_par[k, 2])))
    if (!is.null(s$ret)) for (kr in seq_along(s$ret$f)) {
      rl <- rfun(kr, ret_par[kr, 1])
      retL[[s$ret$f[kr]]] <- rl; dmL[[s$ret$f[kr]]] <- rl + (1 - rl) * s$ret$dmort[kr]
      # deviations of the inflection by year (settings$retention[[fleet]]$dev: years, se, rw): infl + dev x se,
      # cumulative for a random walk (SS3 retention parameter deviations); the dead share keeps the base curve
      dv <- s$ret$dev[[kr]]
      if (!is.null(dv)) {
        cur <- 0 * ret_par[kr, 1]; ry <- vector("list", s$ny)
        for (y in seq_len(s$ny)) {
          m <- match(y, dv$yi); if (!is.na(m)) cur <- (if (dv$rw) cur else 0 * cur) + ret_dev[dv$pos[m]] * dv$se
          ry[[y]] <- if (is.na(m) && !dv$rw) rl else rfun(kr, ret_par[kr, 1] + cur)
        }
        retLy[[s$ret$f[kr]]] <- ry
      }
    }
    rL <- function(f, y) if (is.null(retLy[[f]])) retL[[f]] else retLy[[f]][[y]]
    dmul <- function(sv, f) if (is.null(dmL[[f]]) || is.null(sv)) sv else sv * dmL[[f]]
    # area masks: a fleet's F, a gear's samples and an index act on the rows of their area (NULL: all areas)
    fm <- function(v, f) if (is.null(s$area$fmask[[f]])) v else v * s$area$fmask[[f]]
    gm <- function(v, j) if (is.null(s$area$gmask[[j]])) v else v * s$area$gmask[[j]]
    vz <- lapply(seq_len(s$nf), function(f) { j <- s$fleet_gear[f]; fm(mkvz(dmul(sel[[j]], f), j, dmul(selo[[j]], f)), f) })
    vz_y <- lapply(seq_len(s$nf), function(f) { j <- s$fleet_gear[f]; if (is.null(sel_y[[j]])) NULL else
      lapply(seq_len(s$ny), function(y) fm(mkvz(dmul(sel_y[[j]][[y]], f), j, if (s$off$has[j]) dmul(seloj(j, y), f)), f)) })
    # retained and discarded biomass per unit of F x N / Z x (1 - exp(-Z)), by row, at a key P (mid-year or mid-season)
    ret_w <- function(f, y, P, part = "retained") {
      sv <- selj(s$fleet_gear[f], y) * (if (part == "retained") rL(f, y) else 1 - rL(f, y))
      fm(as.vector((P * s$WlC) %*% sv) * s$a0f, f)
    }
    ret_n <- function(f, y, P, part = "retained") {     # numbers (as ret_w without weight)
      sv <- selj(s$fleet_gear[f], y) * (if (part == "retained") rL(f, y) else 1 - rL(f, y))
      fm(as.vector(P %*% sv) * s$a0f, f)
    }
    # landings and discards by row (numbers and biomass) for FLR (retention models): fleets without retention land
    # their whole catch
    # by fleet, for reports only (options(flacc.report_fleet = TRUE), as flacc2FLFisheries() sets it): landings and
    # discards in numbers and biomass by row, as lnd_rows() but not summed over the fleets
    rep_fleet <- isTRUE(getOption("flacc.report_fleet"))
    fleet_rows <- function(Fv, N, Z, dt, y, P, a0q, vzfun, cw) {
      bar <- N * (1 - exp(-Z * dt)) / Z
      lapply(seq_len(s$nf), function(f) {
        if (!is.null(retL[[f]]))
          list(ln = Fv[f] * ret_n(f, y, P) * a0q * bar, lb = Fv[f] * ret_w(f, y, P) * a0q * bar,
               dn = Fv[f] * ret_n(f, y, P, "discard") * a0q * bar, db = Fv[f] * ret_w(f, y, P, "discard") * a0q * bar)
        else { cn <- Fv[f] * vzfun(f) * bar; list(ln = cn, lb = cn * cw(f), dn = 0 * cn, db = 0 * cn) }
      })
    }
    lnd_rows <- function(Fv, N, Z, dt, y, P, a0q, vzfun, cw) {
      bar <- N * (1 - exp(-Z * dt)) / Z; ln <- lb <- dn <- db <- 0 * N
      for (f in seq_len(s$nf)) {
        if (!is.null(retL[[f]])) {
          ln <- ln + Fv[f] * ret_n(f, y, P) * a0q * bar; lb <- lb + Fv[f] * ret_w(f, y, P) * a0q * bar
          dn <- dn + Fv[f] * ret_n(f, y, P, "discard") * a0q * bar; db <- db + Fv[f] * ret_w(f, y, P, "discard") * a0q * bar
        } else { cn <- Fv[f] * vzfun(f) * bar; ln <- ln + cn; lb <- lb + cn * cw(f) }
      }
      list(ln = ln, lb = lb, dn = dn, db = db)
    }
    vzf <- function(f, y) if (is.null(vz_y[[f]])) vz[[f]] else vz_y[[f]][[y]]
    # catch weight of the fish each fleet selects (settings$catch_wt = "selected", as SS3): mid-year
    # sum_L key x sel x w(L) / sum_L key x sel, by row; gears with selectivity at age keep the row's mean weight
    selwt <- isTRUE(s$selwt) && is.null(wtaa$cwt) && s$nse == 1
    if (selwt) {
      P5 <- PL[[s$key(0.5)]]; PW5 <- P5 * s$WlC
      cwsel <- function(sv, j, so = NULL) {
        if (s$sel_age[j]) return(cwt_v)
        num <- as.vector(PW5 %*% sv); den <- as.vector(P5 %*% sv)
        if (!is.null(so)) { w <- s$off$w[[kof(j)]]; num <- num * (1 - w) + as.vector(PW5 %*% so) * w; den <- den * (1 - w) + as.vector(P5 %*% so) * w }
        num / (den + 1e-12)
      }
      cws <- lapply(s$fleet_gear, function(j) cwsel(sel[[j]], j, selo[[j]]))
      cws_y <- lapply(s$fleet_gear, function(j) if (is.null(sel_y[[j]])) NULL else
        lapply(seq_len(s$ny), function(y) cwsel(sel_y[[j]][[y]], j, if (s$off$has[j]) seloj(j, y))))
      cwt_at <- function(f, y) if (is.null(cws_y[[f]])) cws[[f]] else cws_y[[f]][[y]]
    }
    # recruitment split between areas: base shares (multinomial logit) and deviations by year (random walk or iid)
    if (!is.null(s$area)) {
      shr <- function(x) { e <- exp(c(0 * x[1], x)); e / sum(e) }
      afrac <- shr(area_x); wbt <- s$area$wb0 * afrac[s$area$block]
      afrac_y <- matrix(0, s$ny, s$area$n) * afrac[1]
      for (y in seq_len(s$ny)) {
        ka <- if (is.null(s$area$dev)) NA else match(y, s$area$dev$yi)      # (not k: that is growth's k)
        dv <- 0 * area_x
        if (!is.na(ka)) { if (s$area$dev$type == "rw") for (kk in seq_len(ka)) dv <- dv + area_dev[kk, ] else dv <- dv + area_dev[ka, ] }
        afrac_y[y, ] <- shr(area_x + dv)
      }
      wby <- function(y) s$area$wb0 * afrac_y[y, s$area$block]
    } else if (!is.null(s$setl)) {
      shr <- function(x) { e <- exp(c(0 * x[1], x)); e / sum(e) }
      sfrac <- shr(set_x); wbt <- s$setl$wb0 * sfrac[s$setl$block]
      sfrac_y <- matrix(0, s$ny, s$setl$n) * sfrac[1]
      for (y in seq_len(s$ny)) {
        kd <- if (is.null(s$setl$dev)) NA else match(y, s$setl$dev$yi)
        dv <- 0 * set_x
        if (!is.na(kd)) { if (s$setl$dev$type == "rw") for (kk in seq_len(kd)) dv <- dv + set_dev[kk, ] else dv <- dv + set_dev[kd, ] }
        sfrac_y[y, ] <- shr(set_x + dv)
      }
      wby <- function(y) s$setl$wb0 * sfrac_y[y, s$setl$block]
    } else { wbt <- s$wb; wby <- function(y) s$wb }
    # M of season q (rows): M by season and age, or the annual M x the season's relative rate
    Mq <- function(y, q) if (!is.null(s$Mrows)) s$Mrows[[q]] else M_at(y) * s$mseas[q]
    n0 <- eq_npr(M_at(1), s$na, s$nb, wbt, s$sc, if (is.null(s$Mrows)) NULL else lapply(seq_len(s$nse), function(q) Mq(1, q)))
    spr0 <- sum(n0 * fec_at(1)); SSB0 <- R0 * spr0
    # stock-recruitment: Beverton-Holt (steepness h) or smoothed hockey stick (Mesnil & Rochet 2010) with the
    # breakpoint at bp x SSB0, scaled so that R(SSB0) = R0
    srf <- if (settings$sr == "hockey") {
      function(S, R0x, S0x) {
        Sb <- bp * S0x; gm2 <- (settings$hs.gamma * Sb)^2 / 4
        g <- function(x) x + sqrt(Sb * Sb + gm2) - sqrt((x - Sb) * (x - Sb) + gm2)
        R0x * g(S) / g(S0x)
      }
    } else if (settings$sr == "survival") function(S, R0x, S0x) sr_survival(S, R0x, S0x, settings$sr.zfrac, settings$sr.beta)
    else function(S, R0x, S0x) sr_curve(S, R0x, S0x, settings$sr, h, list(c = settings$sr.c, gamma = settings$sr.gamma))
    ny <- s$ny; nf <- s$nf; nse <- s$nse; dur <- s$sdur %||% rep(1 / nse, nse)
    SSB <- R <- Ftot <- rep(0, ny) * R0
    Cpred <- Fyear <- Dpred <- matrix(0, ny, nf) * R0
    P5r <- PL[[s$key(0.5)]]
    Nall <- Zall <- vector("list", ny)
    Nse <- Zse <- Fse <- CFse <- LDse <- LDf <- vector("list", ny)     # by year: lists over seasons (N at season start, Z, F; Baranov N (1 - e^-Zd) / Z)
    if (nse > 1) {
      # selectivity at age by season (mean over the season's znodes) and catch weight at mid-season
      mkvzs <- function(q, sv, j) {
        if (s$sel_age[j]) return(sv[s$row_age] * (if (is.null(s$a0s)) 1 else s$a0s$F[[q]]))
        kk <- which(s$zseas == q); v <- 0
        for (k2 in kk) v <- v + (PL[[s$key(ztau[k2])]] %*% sv) / length(kk)
        if (!is.null(s$a0s)) v <- v * s$a0s$F[[q]]          # age 0 before settlement: not fished
        as.vector(v)
      }
      vzs <- lapply(seq_len(nse), function(q) lapply(seq_len(nf), function(f) { j <- s$fleet_gear[f]; fm(mkvzs(q, dmul(sel[[j]], f), j), f) }))
      vzs_y <- lapply(seq_len(nse), function(q) lapply(seq_len(nf), function(f) { j <- s$fleet_gear[f]
        if (is.null(sel_y[[j]])) NULL else lapply(sel_y[[j]], function(sv) fm(mkvzs(q, dmul(sv, f), j), f)) }))
      Dps <- array(0, c(ny, nse, nf)) * R0
      cwts <- lapply(seq_len(nse), function(q) {
        Pm <- PL[[s$key(s$smid[q])]]
        s$bio_rows(PL[[s$key(0)]], Pm)$cwt
      })
      Cps <- array(0, c(ny, nse, nf)) * R0
    }
    vzsf <- function(q, f, y) if (is.null(vzs_y[[q]][[f]])) vzs[[q]][[f]] else vzs_y[[q]][[f]][[y]]
    Z1 <- M_at(1); Zs1 <- NULL; Ceq <- NULL
    if (settings$init == "F" && length(log_Finit) == 1) Z1 <- M_at(1) + exp(log_Finit) * vzf(1, 1)
    if (settings$init == "F" && length(log_Finit) > 1) {
      # initial equilibrium with F by season and fleet (settings$Finit a seasons x fleets matrix; SS3 init_F)
      eFi <- exp(log_Finit); Fi <- function(q, f) eFi[(f - 1) * nse + q]     # seasons x fleets, column-major
      vz1 <- function(q, f) if (nse > 1) vzsf(q, f, 1) else vzf(f, 1)
      Zs1 <- lapply(seq_len(nse), function(q) {
        z <- Mq(1, q); if (!is.null(s$a0s)) z <- z * s$a0s$M[[q]]
        for (f in seq_len(nf)) z <- z + Fi(q, f) * vz1(q, f); z })
      Z1 <- Reduce(`+`, Map(`*`, Zs1, dur))
    }
    N <- R0 * eq_npr(Z1, s$na, s$nb, wbt, s$sc, Zs1)
    if (!is.null(Zs1)) {
      # equilibrium catch by season and fleet (retained biomass) over the initial equilibrium year
      Ceq <- matrix(0, nse, nf) * R0; n <- N
      for (q in seq_len(nse)) {
        Pq <- PL[[s$key(if (nse > 1) s$smid[q] else 0.5)]]
        for (f in seq_len(nf)) {
          yw <- if (!is.null(retL[[f]])) ret_w(f, 1, Pq) else vz1(q, f) * (if (nse > 1) cwts[[q]] else cwt_at(f, 1))
          Ceq[q, f] <- sum(Fi(q, f) * yw / Zs1[[q]] * n * (1 - exp(-Zs1[[q]] * dur[q])))
        }
        n <- n * exp(-Zs1[[q]] * dur[q])
        if (q < nse && !is.null(s$sc) && s$sc$seasonal) n <- sc_apply(n, s$sc, s$sc$hw)
      }
    }
    # initial equilibrium at a recruitment offset (SS3 SR_regime block before the first year, InitEQ_Regime)
    if (!is.null(s$init_regime)) { N <- N * exp(log_rinit); if (!is.null(Ceq)) Ceq <- Ceq * exp(log_rinit) }  # catch of the offset equilibrium
    if (s$n_init > 0) {        # early deviations: initial numbers at ages 1..n_init (SS3 early devs)
      mult <- rep(1, s$na) * R0 / R0
      for (a in seq_len(s$n_init)) mult[a + 1] <- exp(rdev_init[a] - 0.5 * s$badj_init[a] * sigR^2)
      N <- N * rep(mult, s$nb)
    }
    if (identical(settings$rec_first, "sr")) {
      # SS3: the first year's recruits from the stock-recruitment curve at the initial SSB (below SSB0 with initial F)
      S1 <- sum(N * fec_at(1)); mR1 <- rmult[s$reg_y[1]]
      R1 <- (if (rtype == "R0") srf(S1, R0 * mR1, SSB0 * mR1) else mR1 * srf(S1, R0, SSB0)) *
        (if (s$rec_on[1]) exp(rdev[1] - 0.5 * s$badj[1] * sigR^2) else 1)
      N[s$age0] <- R1 * wby(1)
    } else {
      if (s$rec_on[1]) N[s$age0] <- N[s$age0] * exp(rdev[1] - 0.5 * s$badj[1] * sigR^2)
      if (!is.null(s$area$dev) || !is.null(s$setl$dev)) N[s$age0] <- N[s$age0] / wbt * wby(1)      # first year's recruitment split
    }
    for (y in seq_len(ny)) {
      if (y > 1) {
        SSBy <- sum(N * fec_at(y))
        mR <- rmult[s$reg_y[y]]
        Ry <- (if (rtype == "R0") srf(SSBy, R0 * mR, SSB0 * mR) else mR * srf(SSBy, R0, SSB0)) *
          (if (s$rec_on[y]) exp(rdev[y] - 0.5 * s$badj[y] * sigR^2) else 1)
        # SS3 survival-based SRR (type 7, settings$sr_ss3_dev): the deviation also enters the expected recruitment, so the
        # bias correction applies twice, and in the years of sr_ss3_dev (SS3's late deviations) the deviation twice
        if (!is.null(settings$sr_ss3_dev) && s$rec_on[y])
          Ry <- Ry * exp(-0.5 * s$badj[y] * sigR^2 + (if (data$years[y] %in% settings$sr_ss3_dev) rdev[y] else 0))
        N[s$age0] <- Ry * wby(y)
      }
      SSB[y] <- sum(N * fec_at(y)); R[y] <- sum(N[s$age0])
      if (nse == 1) {
        Fy <- exp(log_F[y, ])
        yvy <- if (is.null(s$ret)) NULL else lapply(seq_len(nf), function(f) if (is.null(retL[[f]])) NULL else ret_w(f, y, P5r))
        if (s$spin[y]) Fy <- exp(log_Fsp[y]) * s$spin_share          # spin-up: one total F, split by the first years' catch shares
        else if (any(s$hybrid)) Fy <- hybrid_F(Fy, N, M_at(y), lapply(seq_len(nf), function(f) vzf(f, y)),
                                          if (is.null(wtaa$cwt) && !selwt) cwt_v else lapply(seq_len(nf), cwt_at, y = y), data$C[y, ], s$hybrid, s$hyb_iter, yv = yvy)
        Ftot[y] <- sum(Fy)
        Z <- M_at(y)
        for (f in seq_len(nf)) Z <- Z + Fy[f] * vzf(f, y)
        Nall[[y]] <- N; Zall[[y]] <- Z
        Nse[[y]] <- list(N); Zse[[y]] <- list(Z); Fse[[y]] <- list(Fy); Fyear[y, ] <- Fy; CFse[[y]] <- list(N * (1 - exp(-Z)) / Z)
        for (f in seq_len(nf)) Cpred[y, f] <- if (!is.null(yvy[[f]])) sum(Fy[f] * yvy[[f]] / Z * N * (1 - exp(-Z))) else
          sum(Fy[f] * vzf(f, y) / Z * N * (1 - exp(-Z)) * cwt_at(f, y))
        if (!is.null(s$ret)) for (f in s$ret$f) Dpred[y, f] <- sum(Fy[f] * ret_w(f, y, P5r, "discard") / Z * N * (1 - exp(-Z)))
        if (!is.null(s$ret$f)) LDse[[y]] <- list(lnd_rows(Fy, N, Z, 1, y, P5r, 1, function(f) vzf(f, y), function(f) cwt_at(f, y)))
        if (rep_fleet) LDf[[y]] <- list(fleet_rows(Fy, N, Z, 1, y, P5r, 1, function(f) vzf(f, y), function(f) cwt_at(f, y)))
        surv <- N * exp(-Z)
      } else {
        # explicit seasons: F rates by season (annual F x season share x nseason, or estimated by season)
        Nall[[y]] <- N; Nse[[y]] <- Zse[[y]] <- Fse[[y]] <- CFse[[y]] <- LDse[[y]] <- LDf[[y]] <- vector("list", nse)
        Zsum <- 0 * N; Fsum <- rep(0, nf) * R0
        for (q in seq_len(nse)) {
          Fq <- if (s$spin[y]) exp(log_Fsp[y]) * s$spin_share * (settings$spinup$season_share %||% s$fshare)[q, ] / dur[q]   # spin-up
            else if (is.null(s$Cseason)) exp(log_F[y, ]) * s$fshare[q, ] / dur[q] else exp(log_F[(y - 1) * nse + q, ])
          Pmq <- PL[[s$key(s$smid[q])]]
          a0q <- if (is.null(s$a0s)) 1 else s$a0s$F[[q]] / s$a0f
          yvq <- if (is.null(s$ret)) NULL else lapply(seq_len(nf), function(f) if (is.null(retL[[f]])) NULL else ret_w(f, y, Pmq) * a0q)
          if (any(s$hybrid) && !s$spin[y]) {   # hybrid F by season: the season's catch (or the annual catch x the fleet's F share)
            Cq <- if (is.null(s$Cseason)) data$C[y, ] * s$fshare[q, ] else s$Cseason[y, q, ]
            Fq <- hybrid_F(Fq, N, Mq(y, q), lapply(seq_len(nf), function(f) vzsf(q, f, y)), cwts[[q]], Cq,
                           s$hybrid, s$hyb_iter, dt = dur[q], yv = yvq)
          }
          Z <- Mq(y, q)
          if (!is.null(s$a0s)) Z <- Z * s$a0s$M[[q]]           # age 0 before settlement: no M
          for (f in seq_len(nf)) Z <- Z + Fq[f] * vzsf(q, f, y)
          Nse[[y]][[q]] <- N; Zse[[y]][[q]] <- Z; Fse[[y]][[q]] <- Fq; CFse[[y]][[q]] <- N * (1 - exp(-Z * dur[q])) / Z
          for (f in seq_len(nf)) {
            cq <- if (!is.null(yvq[[f]])) sum(Fq[f] * yvq[[f]] / Z * N * (1 - exp(-Z * dur[q]))) else
              sum(Fq[f] * vzsf(q, f, y) / Z * N * (1 - exp(-Z * dur[q])) * cwts[[q]])
            Cps[y, q, f] <- cq; Cpred[y, f] <- Cpred[y, f] + cq
            if (!is.null(yvq[[f]])) {
              dq <- sum(Fq[f] * ret_w(f, y, Pmq, "discard") * a0q / Z * N * (1 - exp(-Z * dur[q])))
              Dps[y, q, f] <- dq; Dpred[y, f] <- Dpred[y, f] + dq
            }
          }
          if (!is.null(s$ret$f)) LDse[[y]][[q]] <- lnd_rows(Fq, N, Z, dur[q], y, Pmq, a0q, function(f) vzsf(q, f, y), function(f) cwts[[q]])
          if (rep_fleet) LDf[[y]][[q]] <- fleet_rows(Fq, N, Z, dur[q], y, Pmq, a0q, function(f) vzsf(q, f, y), function(f) cwts[[q]])
          N <- N * exp(-Z * dur[q]); Zsum <- Zsum + Z * dur[q]; Fsum <- Fsum + Fq * dur[q]
          if (q < nse && !is.null(s$sc) && s$sc$seasonal) N <- sc_apply(N, s$sc)   # sex change at the next season's start
        }
        Ftot[y] <- sum(Fsum); Zall[[y]] <- Zsum; Fyear[y, ] <- Fsum
        surv <- N
      }
      nxt <- surv[s$src]
      nxt[s$plus_pos] <- nxt[s$plus_pos] + surv[s$plus_pos]
      N <- sc_apply(nxt, s$sc)          # sex change on ageing (none without settings$sex_change)
    }
    # numbers at time tau of year y (season start numbers decayed within the season)
    N_at <- function(y, tau) {
      q <- if (nse == 1) 1 else flacc_season_of(tau, s$sstart)
      Nq <- Nse[[y]][[q]] * exp(-Zse[[y]][[q]] * (tau - s$sstart[q]))
      if (!is.null(s$a0s)) Nq <- Nq * s$a0s$F[[q]]           # age 0 before settlement: not in the samples
      Nq
    }
    # relative fishing intensity of fleet f at time tau (weights the catch sampled through the year)
    F_at <- function(y, tau, f) { q <- if (nse == 1) 1 else flacc_season_of(tau, s$sstart); Fse[[y]][[q]][f] }
    # catch (FLicc catch.sd; one value, or one per fleet, named or in fleet order)
    csd_f <- function(f) flacc_catch_sd(settings$catch.sd, data$fleets)[f]
    csd_m <- flacc_catch_sd_y(settings$catch.sd, data$fleets, ny)
    nll_c <- 0 * R0
    # settings$catch_lik = "ss3": SS3's robust lognormal 0.5 ((log(1.1 obs) - log(pred + 0.1 obs)) / sd)^2, for fleets
    # with F as parameters (hybrid fleets take their catch exactly)
    rob <- identical(settings$catch_lik, "ss3")
    cl <- function(ob, pr, sd) if (rob) -0.5 * ((log(1.1 * ob) - log(pr + 0.1 * ob)) / sd)^2 else RTMB::dnorm(log(ob), log(pr), sd, TRUE)
    # SS3 catch multiplier (observed catch = multiplier x model catch), for fleets with F as parameters
    cmult <- exp(log_cmult); Cpred_obs <- Cpred * rep(cmult, each = ny)
    Cps_obs <- if (!is.null(s$Cseason)) Cps * rep(cmult, each = ny * nse) else NULL
    if (!is.null(s$Cseason)) {
      for (f in seq_len(nf)) for (y in seq_len(ny)) for (q in seq_len(nse)) if (s$Cseason[y, q, f] > 0 && !(rob && s$hybrid[f]))
        nll_c <- nll_c - cl(s$Cseason[y, q, f], Cps_obs[y, q, f], csd_m[y, f])
    } else if (rob) {
      for (f in which(!s$hybrid)) for (y in seq_len(ny)) if (data$C[y, f] > 0) nll_c <- nll_c - cl(data$C[y, f], Cpred_obs[y, f], csd_m[y, f])
    } else {
      for (f in seq_len(nf)) for (y in seq_len(ny)) if (data$C[y, f] > 0)
        nll_c <- nll_c - RTMB::dnorm(log(data$C[y, f]), log(Cpred_obs[y, f]), csd_m[y, f], TRUE)
    }
    # discards (biomass; data$discards: year, fleet, obs, cv[, season]): lognormal with SD = cv, or SS3's normal with
    # SD = cv x obs (settings$discard_lik = "normal")
    nll_d <- 0 * R0
    if (!is.null(s$ret) && !is.null(data$discards)) {
      dd <- data$discards; dl <- settings$discard_lik %||% "lognormal"
      for (kd in seq_len(nrow(dd))) {
        y <- match(dd$year[kd], data$years); f <- match(as.character(dd$fleet[kd]), data$fleets)
        if (is.na(y) || is.na(f) || !(dd$obs[kd] > 0)) next
        pr <- if (!is.null(dd$season) && nse > 1) Dps[y, dd$season[kd], f] else Dpred[y, f]
        nll_d <- nll_d - (if (dl == "normal") RTMB::dnorm(dd$obs[kd], pr, dd$cv[kd] * dd$obs[kd], TRUE)
                          else RTMB::dnorm(log(dd$obs[kd]), log(pr + 1e-12), dd$cv[kd], TRUE))
      }
    }
    nll_F <- 0 * R0
    if (!is.null(settings$sigmaF)) for (f in seq_len(nf))
      nll_F <- nll_F - sum(RTMB::dnorm(diff(log_F[(s$nsp + 1):nrow(log_F), f]), 0, settings$sigmaF, TRUE))
    if (s$nsp > 0) {   # spin-up: random walk on log total F, linked to the first data year's total F
      sgF <- settings$spinup$sigmaF
      if (s$nsp > 1) nll_F <- nll_F - sum(RTMB::dnorm(diff(log_Fsp), 0, sgF, TRUE))
      nll_F <- nll_F - RTMB::dnorm(log(Ftot[s$nsp + 1] + 1e-12) - log_Fsp[s$nsp], 0, sgF, TRUE)
      dp <- settings$spinup$dep_prior
      if (!is.null(dp)) nll_F <- nll_F - RTMB::dnorm(log(SSB[1] / SSB0), log(dp[1]), dp[2], TRUE)
      fp <- settings$spinup$F_prior        # e.g. FLicc's F in the first length year: lognormal on the last spin-up F
      if (!is.null(fp)) nll_F <- nll_F - RTMB::dnorm(log_Fsp[s$nsp], log(sum(fp$F)), fp$sd, TRUE)
    }
    if (!is.null(settings$dep_prior)) {   # SSS-style prior on SSB/SSB0 in one year (default: the last year), lognormal
      dq <- settings$dep_prior; yq <- match(dq$year %||% max(data$years), data$years)
      nll_F <- nll_F - RTMB::dnorm(log(SSB[yq] / SSB0), log(dq$median), dq$sd, TRUE)
    }
    # length compositions at each source's within-year timing: unsexed (both sexes), and sexed
    # (joint over length and sex when both sexes are measured, else within the measured sex)
    nll_l <- 0 * R0; Lpred <- LpredF <- LpredM <- list()
    nll_lg <- lapply(data$gears, function(g) 0 * R0)        # by gear, reported as nll_l_gear
    # part of the catch a fleet's samples measure (retained, discarded or whole catch), at length
    cpart <- function(jg, jf, y) {
      f <- match(data$gears[jf], data$fleets)
      if (is.na(f) || is.null(retL[[f]])) return(1)
      switch(s$comp_part[jg] %||% "retained", retained = rL(f, y), discard = 1 - rL(f, y), 1)
    }
    for (j0 in seq_along(data$gears)) {
      cp <- data$comps[[j0]]; tm <- cp$timing
      # gears linked to a fleet (settings$comp_fleet) are predicted with that fleet's selectivity, F and retention
      j <- if (is.na(s$comp_link[j0])) j0 else s$comp_link[j0]
      if (!is.na(s$comp_link[j0])) cp$survey <- !(data$gears[j] %in% data$fleets)
      jfl <- match(data$gears[j], data$fleets)
      # fishery samples from the season's catch (settings$comp_catch: Baranov catch at the season's mid key, per unit
      # F, as SS3), else numbers at the sampling times
      ccat <- isTRUE(settings$comp_catch) && !cp$survey && !is.na(jfl)
      nk <- s$comp_nkeep[j0]
      tl <- s$comp_tail[[j0]]                                           # SS3 tail compression: bins by year, or NULL
      tc <- function(v, y) if (is.null(tl) || !is.na(nk) || is.na(tl[y, 1])) v else flacc_tail(v, tl[y, 1], tl[y, 2])
      Lp <- matrix(0, ny, s$nl) * R0; LpF <- LpM <- Lp
      for (y in which(cp$ess > 0 | cp$ghost %||% FALSE)) {  # ghost: peeled years, predicted but not fitted
        es <- vector("list", ns)
        pv <- cpart(j0, j, y)
        for (i in seq_len(ns)) {
          e <- 0
          if (ccat) {
            q <- if (nse == 1) 1 else flacc_season_of(tm$tau[1], s$sstart)
            nr <- gm(gm(CFse[[y]][[q]], j0), j) * s$ind[[i]]
            if (s$sel_age[j]) nr <- nr * vrow(j, y, s$smid[q])
            e <- tPL[[s$key(s$smid[q])]] %*% nr
          } else {
            ty <- if (!is.null(tm$tau_y) && !is.na(tm$tau_y[y])) list(tau = tm$tau_y[y], w = 1) else tm   # the year's own time
            for (kk in seq_along(ty$tau)) {
              fw <- if (nse > 1 && !cp$survey && length(ty$tau) > 1) F_at(y, ty$tau[kk], jfl) else 1
              nr <- gm(gm(N_at(y, ty$tau[kk]), j0), j) * s$ind[[i]]
              if (s$sel_age[j]) nr <- nr * vrow(j, y, ty$tau[kk])
              e <- e + ty$w[kk] * fw * (tPL[[s$key(kt(ty$tau[kk]))]] %*% nr)
            }
          }
          es[[i]] <- if (s$sel_age[j]) as.vector(e) else as.vector(e) * sel_sex(j, y, i) * pv
          if (!is.null(s$comp_pool)) es[[i]] <- as.vector(es[[i]] %*% s$comp_pool)   # into the wider data bins
          if (!is.na(nk)) es[[i]] <- flacc_compress(es[[i]], nk)      # SS3 CompressBins: upper bins pooled
        }
        eT <- es[[1]]; if (two) eT <- eT + es[[2]]
        pad <- function(v) if (length(v) == s$nl) v else c(v, rep(0 * v[1], s$nl - length(v)))
        Lp[y, ] <- pad(eT / sum(eT))
        if (two) { LpF[y, ] <- pad(es[[1]] / sum(eT)); LpM[y, ] <- pad(es[[2]] / sum(eT)) }
        if (cp$ess_u[y] > 0) {
          nu <- cp$ess_u[y] * s$va_lfd[j0]
          o <- cp$obsU[y, ] / sum(cp$obsU[y, ]) * nu
          if (!is.na(nk)) o <- flacc_compress(o, nk)
          lj <- lam_l[j0] * comp_nll(tc(o, y), tc(eT / sum(eT), y) + 1e-12, nu, settings, log_dm[j0], addc("len", data$gears[j0]))
          nll_l <- nll_l + lj; nll_lg[[j0]] <- nll_lg[[j0]] + lj
        }
        if (two && cp$ess_s[y] > 0) {
          nF <- sum(cp$obsF[y, ]); nM <- sum(cp$obsM[y, ])
          if ((nF > 0 && nM > 0) || isTRUE(settings$comp_sex_joint)) {
            p <- c(tc(es[[1]], y), tc(es[[2]], y)) / sum(eT) + 1e-12; ob <- c(tc(cp$obsF[y, ], y), tc(cp$obsM[y, ], y))
            if (!is.na(nk)) ob <- c(flacc_compress(cp$obsF[y, ], nk), flacc_compress(cp$obsM[y, ], nk))
          } else if (nF > 0) {
            p <- tc(es[[1]], y) / sum(es[[1]]) + 1e-12; ob <- tc(cp$obsF[y, ], y); if (!is.na(nk)) ob <- flacc_compress(cp$obsF[y, ], nk)
          } else {
            p <- tc(es[[2]], y) / sum(es[[2]]) + 1e-12; ob <- tc(cp$obsM[y, ], y); if (!is.na(nk)) ob <- flacc_compress(cp$obsM[y, ], nk)
          }
          nsx <- cp$ess_s[y] * s$va_lfd[j0]
          o <- ob / sum(ob) * nsx
          lj <- lam_l[j0] * comp_nll(o, p, nsx, settings, log_dm[j0], addc("len", data$gears[j0]))
          nll_l <- nll_l + lj; nll_lg[[j0]] <- nll_lg[[j0]] + lj
        }
      }
      Lpred[[j0]] <- Lp; LpredF[[j0]] <- LpF; LpredM[[j0]] <- LpM
    }
    # age-length samples: P(read age | length, sex) of the population at the sample's timing (selectivity
    # at length cancels); multinomial over ages within each length class (as FLicc alk_flicc)
    nll_a <- 0 * R0; Ealk <- list()
    for (al in s$alk) {
      y <- al$y; tm <- al$timing; E <- 0; ja <- match(al$gear, data$gears)
      if (isTRUE(settings$comp_catch) && al$gear %in% data$fleets && !is.na(ja)) {
        # fishery samples from the season's catch at the season's mid key (as the length samples, SS3)
        q <- if (nse == 1) 1 else flacc_season_of(tm$tau[1], s$sstart)
        nn <- gm(CFse[[y]][[q]], ja); if (s$sel_age[ja]) nn <- nn * vrow(ja, y, s$smid[q])
        E <- s$Asex[[al$sex]] %*% ((PL[[s$key(s$smid[q])]] * nn) %*% al$S)
      } else for (kk in seq_along(tm$tau)) {
        nn <- N_at(y, tm$tau[kk]); if (!is.na(ja)) nn <- gm(nn, ja)
        E <- E + tm$w[kk] * (s$Asex[[al$sex]] %*% ((PL[[s$key(kt(tm$tau[kk]))]] * nn) %*% al$S))
      }
      tA <- tAE_of(al); if (!is.null(tA)) E <- tA %*% E
      # selectivity at length of the sample's sex (cancels within a sex; sets the sex ratio at length of joint samples)
      if (!is.na(ja) && !s$sel_age[ja] && al$sex %in% c("F", "M")) {
        sv <- sel_sex(ja, y, if (al$sex == "F") 1 else 2)[al$lc]; E <- E * rep(sv, each = nrow(E)) }
      Ealk[[length(Ealk) + 1]] <- E
    }
    agrp <- s$alk_grp %||% seq_along(s$alk)
    for (gk in unique(agrp)) {
      ks <- which(agrp == gk); E1 <- Ealk[[ks[1]]]
      cs <- matrix(1, 1, nrow(E1)) %*% E1; nlo <- s$alk[[ks[1]]]$nl_obs; nr <- nrow(E1)
      for (ka in ks[-1]) { cs <- cs + matrix(1, 1, nrow(Ealk[[ka]])) %*% Ealk[[ka]]; nlo <- nlo + s$alk[[ka]]$nl_obs; nr <- nr + nrow(Ealk[[ka]]) }
      wa <- settings$lambda.alk * s$va_alk[[s$alk[[ks[1]]]$gear]]
      ad <- addc("age", s$alk[[ks[1]]]$gear)
      if (ad > 0) {          # SS3 addtocomp on the proportions at each length (ages, and sexes of a joint sample)
        csr <- rep(cs, each = nrow(E1))
        nll_a <- nll_a - wa * Reduce(`+`, lapply(ks, function(k) { Nk <- s$alk[[k]]$N; nl <- rep(nlo, each = nrow(Nk))
          o <- (Nk / nl + ad) / (1 + nr * ad); pp <- (Ealk[[k]] / csr + ad) / (1 + nr * ad); sum(nl * o * log(pp)) }))
      } else
      nll_a <- nll_a - wa * (Reduce(`+`, lapply(ks, function(k) sum(s$alk[[k]]$N * log(Ealk[[k]] + 1e-12)))) -
                             sum(nlo * log(cs + nr * 1e-12)))
    }
    # marginal age compositions: catch at read age through the gear's selectivity, at its timing
    nll_aa <- 0 * R0; Ecaa <- list()
    for (ca in data$caas) {
      y <- ca$y; tm <- ca$timing; j <- match(ca$gear, data$gears)
      ea <- list()
      for (code in c("F", "M", "U")) {
        if (sum(ca$obs[, code]) <= 0 && !(code != "U" && sum(ca$obs[, c("F", "M")]) > 0)) next
        e <- 0
        if (isTRUE(settings$comp_catch) && ca$gear %in% data$fleets) {
          # fishery samples: the catch at age (Baranov, by season with the season's F and mid-season selectivity, as SS3)
          ff <- match(ca$gear, data$fleets)
          for (q in seq_len(nse)) e <- e + Fse[[y]][[q]][ff] * (s$Asex[[code]] %*% (gm(CFse[[y]][[q]], j) * vrow(j, y, s$smid[q])))
        } else for (kk in seq_along(tm$tau)) {
          nn <- gm(N_at(y, tm$tau[kk]), j)
          fw <- if (nse > 1 && ca$gear %in% data$fleets) F_at(y, tm$tau[kk], match(ca$gear, data$fleets)) else 1
          e <- e + tm$w[kk] * fw * (s$Asex[[code]] %*% (nn * vrow(j, y, tm$tau[kk])))
        }
        tA <- tAE_of(ca); if (!is.null(tA)) e <- tA %*% e
        ea[[code]] <- as.vector(e)
      }
      Ecaa[[length(Ecaa) + 1]] <- ea
      if (isTRUE(ca$ghost)) next                 # peeled year: predicted only
      wa <- s$va_alk[[ca$gear]] %||% 1
      if (sum(ca$obs[, "U"]) > 0) {
        o <- ca$obs[, "U"] / sum(ca$obs[, "U"]) * ca$ess * wa
        nll_aa <- nll_aa + comp_nll(o, ea$U / sum(ea$U) + 1e-12, ca$ess * wa, settings, log_dm[j], addc("age", ca$gear))
      }
      nF <- sum(ca$obs[, "F"]); nM <- sum(ca$obs[, "M"])
      if (two && nF + nM > 0) {
        if (nF > 0 && nM > 0) { p <- c(ea$F, ea$M) / sum(ea$F + ea$M); ob <- c(ca$obs[, "F"], ca$obs[, "M"]) }
        else if (nF > 0) { p <- ea$F / sum(ea$F); ob <- ca$obs[, "F"] }
        else { p <- ea$M / sum(ea$M); ob <- ca$obs[, "M"] }
        o <- ob / sum(ob) * ca$ess * wa
        nll_aa <- nll_aa + comp_nll(o, p + 1e-12, ca$ess * wa, settings, log_dm[j], addc("age", ca$gear))
      }
    }
    # indices (JABBA3: additive observation error, q and variance groups, q priors, weights)
    nll_i <- 0 * R0; Ilog <- list()
    q <- exp(log_q); sdi <- exp(log_sdi)
    for (i in seq_len(s$ni)) {
      ix <- s$idx[[i]]; tau0 <- ix$tau; j <- match(ix$sel, data$gears)
      Ip <- rep(0, ny) * R0
      for (y in seq_len(ny)) {
        tau <- if (!is.null(ix$tau_y) && !is.na(ix$tau_y[y])) ix$tau_y[y] else tau0     # the year's own time, if given
        nn <- N_at(y, tau)
        if (!is.null(s$area$imask[[i]])) nn <- nn * s$area$imask[[i]]
        if (ix$sel == "SSB") Ip[y] <- sum(nn * fec_at(y))
        else if (ix$sel == "dep") Ip[y] <- sum(nn * fec_at(y)) / SSB0                    # SS3 survey 34
        else if (ix$sel == "rdev") Ip[y] <- exp(rdev[y])                                  # SS3 survey 31
        else if (ix$sel == "SSBrdev") Ip[y] <- sum(nn * fec_at(y)) * exp(rdev[y])         # SS3 survey 32
        else if (ix$sel == "R") Ip[y] <- sum(nn[s$age0])
        else if (ix$sel == "B") Ip[y] <- sum(nn * wt_at(y))
        else {
          v <- vrow(j, y, tau)
          Ip[y] <- if (ix$units == "numbers") sum(nn * v)
                   else if (isTRUE(s$selwt) && !s$sel_age[j] && is.null(wtaa$wt)) sum(nn * vrow_w(j, y, tau))   # selected biomass (as SS3)
                   else sum(nn * v * wt_at(y))
        }
      }
      lI <- log(q[s$sets.q[i]]) + (1 + q_pow[i]) * log(Ip)     # SS3 Q link 3: I = q x^(1 + c)
      Ilog[[i]] <- lI
      ok <- which(!is.na(ix$obs))
      se_i <- ix$se_use[ok] + s$va_index[i]
      sdv <- if (isTRUE(settings$sdi.est) || (length(settings$sdi.est) > 1 && settings$sdi.est[s$sets.var[i]]))
        (if (identical(settings$obs.error, "ss3")) se_i + sdi[s$sets.var[i]] else sqrt(se_i^2 + sdi[s$sets.var[i]]^2)) else se_i
      dist_i <- settings$index_dist[[ix$name]] %||% "lognormal"
      nll_i <- nll_i - lam_i[i] * (
        if (is.numeric(dist_i)) {           # Student's t on the log scale with dist_i degrees of freedom (SS3 error type > 0)
          zz <- (log(ix$obs[ok]) - lI[ok]) / sdv
          sum(lgamma((dist_i + 1) / 2) - lgamma(dist_i / 2) - 0.5 * log(dist_i * pi) - log(sdv) - (dist_i + 1) / 2 * log(1 + zz^2 / dist_i))
        } else if (identical(dist_i, "normal")) sum(RTMB::dnorm(ix$obs[ok], exp(lI[ok]), sdv, TRUE))   # SS3 error type -1 (SD in index units)
        else sum(RTMB::dnorm(log(ix$obs[ok]), lI[ok], sdv, TRUE)))
    }
    if (s$nv > 0 && !is.null(settings$sdi.prior)) {
      tau <- 1 / sdi^2; ab <- settings$sdi.prior
      nll_i <- nll_i - sum((ab[1] * log(tau) - ab[2] * tau)[seq_len(s$nv)])
    }
    if (s$nv > 0) {
      ex <- log(sdi) - log(settings$sdi.bound)
      nll_i <- nll_i + sum(ad_step(ex, 0.01) * 0.5 * (ex / 0.1)^2)
    }
    if (!is.null(qpr)) for (kq in seq_len(nrow(qpr))) if (qpr[kq, 3] > 0)
      nll_i <- nll_i - RTMB::dnorm(log_q[kq], log(qpr[kq, 1]), qpr[kq, 2], TRUE)
    # growth priors (around the input values)
    nll_g <- 0 * R0
    pen <- function(x, mu, sd) if (is.null(sd)) 0 else -sum(RTMB::dnorm(x, mu, rep_len(sd, ns), TRUE))
    gmu <- flacc_growth_pars(g0$linf, g0$k, g0$t0, s)   # input values on the parameter scale (offsets for males)
    if ("linf" %in% settings$est_growth) nll_g <- nll_g + pen(log_linf, gmu$log_linf, settings$linf.sd)
    if ("k" %in% settings$est_growth) nll_g <- nll_g + pen(log_k, gmu$log_k, settings$k.sd)
    if ("L1" %in% settings$est_growth && !is.null(settings$L1.sd)) {
      iL <- if (s$L1_shared) 1 else seq_len(ns)
      nll_g <- nll_g - sum(RTMB::dnorm(log_L1[iL], log(s$L1_in[iL]), rep_len(settings$L1.sd, length(iL)), TRUE))
    }
    if (s$est_Mm && !is.null(settings$Mm.sd)) nll_g <- nll_g - RTMB::dnorm(log_dM, s$dM0, settings$Mm.sd, TRUE)
    if (s$est_M && !is.null(settings$M.prior)) {       # prior on M (at the reference: the median input M of sex 1)
      Mp <- settings$M.prior; Mr <- s$M_ref * Mmult
      nll_g <- nll_g + if (identical(Mp$type %||% "lognormal", "normal")) 0.5 * ((Mr - Mp$mean) / Mp$sd)^2 else 0.5 * ((log(Mr) - Mp$mean) / Mp$sd)^2
    }
    M_est <- s$M_ref * Mmult; RTMB::REPORT(M_est)
    if ("rp" %in% settings$est_growth && !is.null(settings$rp.sd)) nll_g <- nll_g - sum(RTMB::dnorm(log_rp, log(abs(rep_len(settings$rp %||% 1, s$ns))), settings$rp.sd, TRUE))
    if (!is.null(settings$k_change$kmult.sd)) nll_g <- nll_g - RTMB::dnorm(log_kmult, log(settings$k_change$kmult %||% 1), settings$k_change$kmult.sd, TRUE)
    if (s$lor_est && !is.null(s$lor_csd)) nll_g <- nll_g - RTMB::dnorm(log_cM, log(s$lor_c), s$lor_csd, TRUE)
    cM <- exp(log_cM); RTMB::REPORT(cM)
    if ("t0" %in% settings$est_growth) nll_g <- nll_g + pen(t0, g0$t0, settings$t0.sd)
    if ("cvl" %in% settings$est_growth) nll_g <- nll_g + pen(log_cvl, log(g0$cv), settings$cvl.sd)
    if ("cvl_old" %in% settings$est_growth) nll_g <- nll_g + pen(log_cvl2, log(g0$cv2), settings$cvl.sd)
    # recruitment deviations: N(0, sigR) or AR1 (rho_R) over the active years; early devs N(0, sigR)
    nll_r <- 0 * R0
    act <- which(s$rec_on)
    if (length(act)) {
      e <- rdev[act]
      rho <- if (isTRUE(settings$est_rho)) tanh(atanh_rho) else settings$rho_R %||% 0
      if (!isTRUE(settings$est_rho) && rho == 0) nll_r <- nll_r - sum(RTMB::dnorm(e, 0, sigR, TRUE))
      else nll_r <- nll_r - RTMB::dnorm(e[1], 0, sigR, TRUE) -
        sum(RTMB::dnorm(e[-1], rho * e[-length(e)], sigR * sqrt(1 - rho^2), TRUE))
      # soft sum-to-zero of the main deviations (SS3 do_recdev = 1): mean deviation ~ N(0, sd)
      if (is.numeric(settings$rec_sum0)) {
        mi <- if (!is.null(settings$rec_main)) which(s$rec_on & data$years >= settings$rec_main[1] & data$years <= settings$rec_main[2]) else act
        em <- rdev[mi]
        nll_r <- nll_r - RTMB::dnorm(sum(em) / length(em), 0, settings$rec_sum0, TRUE)
      }
    }
    if (s$n_init > 0) nll_r <- nll_r - sum(RTMB::dnorm(rdev_init[seq_len(s$n_init)], 0, sigR, TRUE))
    if (!is.null(s$init_regime)) nll_r <- nll_r - RTMB::dnorm(log_rinit, s$init_regime$prior %||% 0, s$init_regime$sd %||% 1, TRUE)
    if (!is.null(s$area$dev)) nll_r <- nll_r - sum(RTMB::dnorm(area_dev, 0, s$area$dev$sd, TRUE))   # recruitment split deviations
    if (!is.null(s$setl$dev)) nll_r <- nll_r - sum(RTMB::dnorm(set_dev, 0, s$setl$dev$sd, TRUE))    # settlement share deviations
    if (!is.null(settings$sigR.prior) && settings$est_sigR)
      nll_r <- nll_r - RTMB::dnorm(log_sigR, log(settings$sigR.prior[1]), settings$sigR.prior[2], TRUE)
    if (!is.null(settings$rho.prior) && isTRUE(settings$est_rho))      # normal prior on atanh(rho)
      nll_r <- nll_r - RTMB::dnorm(atanh_rho, atanh(settings$rho.prior[1]), settings$rho.prior[2], TRUE)
    nll_s <- 0 * R0
    if (isTRUE(settings$est_h)) {
      if (hs) nll_s <- nll_s - RTMB::dnorm(logit_h, h_to_logit(s$bp0, settings$hs.bounds), s$bp_logitsd, TRUE)
      else if (identical(settings$h.prior_type, "beta") && length(settings$h.prior) >= 2) {
        # SS3 full beta prior (Pr_type 2): mean and SD of h on its bounds
        hb <- settings$h.prior_bounds %||% settings$h.bounds      # SS3: the beta on the parameter's own bounds
        mu <- (settings$h.prior[1] - hb[1]) / (hb[2] - hb[1]); sdx <- settings$h.prior[2] / (hb[2] - hb[1])
        tau <- mu * (1 - mu) / sdx^2 - 1; xh <- (h - hb[1]) / (hb[2] - hb[1])
        nll_s <- nll_s - ((tau * mu - 1) * log(xh) + (tau * (1 - mu) - 1) * log(1 - xh))
      }
      else nll_s <- nll_s - RTMB::dnorm(logit_h, h_to_logit(h_centre(settings, data), settings$h.bounds), s$h_logitsd, TRUE)
    }
    if (s$nreg > 1 && !is.null(settings$rec_regime.sd))
      nll_s <- nll_s - sum(RTMB::dnorm(log_rmult[seq_len(s$nreg - 1)], 0, settings$rec_regime.sd, TRUE))
    if (!is.null(s$spri)) nll_s <- nll_s - sum(RTMB::dnorm(Sm[s$spri[, "idx"]], s$spri[, "mu"], s$spri[, "sd"], TRUE))
    # SS3 soft bounds and symmetric-beta priors on selectivity (flacc_symbeta_terms())
    nll_softbounds <- nll_selprior <- 0 * R0
    for (tb in s$sbeta) {
      v <- if (tb$par == "Sm") Sm[tb$idx] else sel_off[tb$idx]
      pen <- symbeta_nll(v, tb$lo, tb$hi, tb$psd)
      if (tb$kind == "soft") nll_softbounds <- nll_softbounds + sum(pen) else nll_selprior <- nll_selprior + sum(pen)
    }
    nll_s <- nll_s + nll_softbounds + nll_selprior
    # prior on ln(theta) of the Dirichlet-multinomial (SS3 Pr_type 6, normal; settings$dm_prior = c(mean, sd))
    if (!is.null(settings$dm_prior) && length(s$dm_pidx))
      nll_s <- nll_s + 0.5 * sum(((log_dm[s$dm_pidx] - settings$dm_prior[1]) / settings$dm_prior[2])^2)
    RTMB::REPORT(nll_softbounds); RTMB::REPORT(nll_selprior)
    nll_seldev <- 0 * R0
    if (s$ntv > 0) nll_seldev <- -sum(RTMB::dnorm(sel_dev[seq_len(s$ntv)], 0, 1, TRUE))
    nll_s <- nll_s + nll_seldev
    # equilibrium catch (data$C_eq: seasons x fleets) with the initial F: lognormal, SD settings$catch_eq_sd (SS3 form)
    nll_eq <- 0 * R0
    if (!is.null(Ceq) && !is.null(data$C_eq)) for (qs in seq_len(nse)) for (f in seq_len(nf)) if (data$C_eq[qs, f] > 0)   # qs: q is the catchability
      nll_eq <- nll_eq + 0.5 * ((log(data$C_eq[qs, f]) - log(Ceq[qs, f])) / (settings$catch_eq_sd %||% csd_f(f)))^2
    if (!is.null(Ceq)) { RTMB::REPORT(Ceq); RTMB::REPORT(nll_eq) }
    # retention deviations: standard normal (value x se)
    nll_retdev <- if (!is.null(s$ret$ndev) && s$ret$ndev > 0) 0.5 * sum(ret_dev^2) else 0 * R0
    nll <- nll_c + nll_d + nll_eq + nll_retdev + nll_F + nll_l + nll_a + nll_aa + nll_i + nll_g + nll_r + nll_s
    rmult_y <- rmult[s$reg_y]; RTMB::REPORT(rmult); RTMB::REPORT(rmult_y)
    # SS3 time-varying R0: unfished SSB and R by year and of the reference regime (type "R0")
    m_ref <- if (rtype == "R0") rmult[s$reg_ref] else rmult[1]
    SSB0_y <- SSB0 * (if (rtype == "R0") rmult_y else rmult_y * 0 + 1); R0_y <- R0 * (if (rtype == "R0") rmult_y else rmult_y * 0 + 1)
    SSB0_ref <- SSB0 * m_ref; R0_ref <- R0 * m_ref
    RTMB::REPORT(SSB0_y); RTMB::REPORT(R0_y); RTMB::REPORT(SSB0_ref); RTMB::REPORT(R0_ref)
    RTMB::REPORT(SSB); RTMB::REPORT(R); RTMB::REPORT(SSB0); RTMB::REPORT(R0); RTMB::REPORT(Cpred)
    if (!is.null(s$area)) {
      # by area: recruitment shares, SSB and numbers at the start of each year
      SSB_area <- matrix(0, ny, s$area$n) * R0
      for (y in seq_len(ny)) for (a in seq_len(s$area$n)) SSB_area[y, a] <- sum(Nall[[y]] * fec_at(y) * (s$area$row == a))
      RTMB::REPORT(afrac); RTMB::REPORT(afrac_y); RTMB::REPORT(wbt); RTMB::REPORT(SSB_area)
    }
    if (is.null(s$area) && !is.null(s$setl)) { RTMB::REPORT(sfrac); RTMB::REPORT(sfrac_y); RTMB::REPORT(wbt) }
    if (!is.null(s$ret)) {
      # retention at length, discards, and the retained-catch biomass per selected fish by fleet (end year; for the
      # yield in reference points and forecasts: landings)
      yv <- lapply(seq_len(nf), function(f) if (is.null(retL[[f]])) vzf(f, ny) * cwt_at(f, ny) else ret_w(f, ny, P5r))
      RTMB::REPORT(retL); RTMB::REPORT(Dpred); RTMB::REPORT(nll_d); RTMB::REPORT(yv)
      if (!is.null(s$ret$f)) RTMB::REPORT(LDse)
      if (nse > 1) RTMB::REPORT(Dps)
    }
    if (rep_fleet) RTMB::REPORT(LDf)
    RTMB::REPORT(Lpred); RTMB::REPORT(LpredF); RTMB::REPORT(LpredM); RTMB::REPORT(Ealk); RTMB::REPORT(Ecaa)
    # selectivity reported at the end year (reference points, forecasts); by year for time-varying gears
    sel <- lapply(seq_along(data$gears), function(j) selj(j, ny)); vz <- lapply(seq_len(nf), function(f) vzf(f, ny))
    # offset sex's selectivity by gear (last year; numeric(0) without offsets) and which sex it is
    sel_off_sex <- lapply(seq_along(data$gears), function(j) if (s$off$has[j]) seloj(j, ny) else numeric(0))
    RTMB::REPORT(sel_off_sex)
    RTMB::REPORT(sel_y); RTMB::REPORT(vz_y); RTMB::REPORT(nll_seldev)
    RTMB::REPORT(Ilog); RTMB::REPORT(q); RTMB::REPORT(sdi); RTMB::REPORT(sel)
    RTMB::REPORT(vz); RTMB::REPORT(Nall); RTMB::REPORT(Zall); RTMB::REPORT(spr0); RTMB::REPORT(Ftot)
    if (!is.null(wtaa$wt)) {
      by <- wtaa$bio_y; wt_v <- colMeans(wtaa$wt[by, , drop = FALSE]); fec_v <- colMeans(wtaa$fec[by, , drop = FALSE])
      mat_v <- ifelse(wt_v > 0, fec_v / wt_v, 0)
      cn <- lapply(seq_len(nf), function(f) Reduce(`+`, lapply(by, function(y) Fyear[y, f] * vzf(f, y) / Zall[[y]] * Nall[[y]] * (1 - exp(-Zall[[y]])))))
      cwt_v <- Reduce(`+`, Map(function(c, f) c * colMeans(wtaa$cwt[[f]][by, , drop = FALSE]), cn, seq_len(nf))) / (Reduce(`+`, cn) + 1e-12)
      wt_y <- wtaa$wt; fec_y <- wtaa$fec; cwt_y <- wtaa$cwt
      RTMB::REPORT(wt_y); RTMB::REPORT(fec_y); RTMB::REPORT(cwt_y)
    }
    if (selwt) {
      by <- wtaa$bio_y %||% utils::tail(seq_len(ny), 3)
      cwt_y <- lapply(seq_len(nf), function(f) do.call(rbind, lapply(seq_len(ny), function(y) cwt_at(f, y))))
      cn <- lapply(seq_len(nf), function(f) Reduce(`+`, lapply(by, function(y) Fyear[y, f] * vzf(f, y) / Zall[[y]] * Nall[[y]] * (1 - exp(-Zall[[y]])))))
      cwt_v <- Reduce(`+`, Map(function(c, f) c * Reduce(`+`, lapply(by, function(y) cwt_at(f, y))) / length(by), cn, seq_len(nf))) / (Reduce(`+`, cn) + 1e-12)
      RTMB::REPORT(cwt_y)
    }
    if (!is.null(wtaa$M)) {   # M by year; the benchmark M (reference points, forecasts) is the mean over bio.years
      M_y <- sweep(wtaa$M, 2, s$a0f, `*`) * (if (s$est_M) Mmult else 1); M_v <- colMeans(M_y[wtaa$bio_y, , drop = FALSE]); RTMB::REPORT(M_y)
    }
    RTMB::REPORT(Fyear); RTMB::REPORT(wt_v); RTMB::REPORT(cwt_v); RTMB::REPORT(mat_v); RTMB::REPORT(M_v)
    # for FLR conversion and plots: length keys, numbers and Z by season, seasonal catch weights
    RTMB::REPORT(PL); RTMB::REPORT(Nse); RTMB::REPORT(Zse)
    if (nse > 1) {
      RTMB::REPORT(cwts); RTMB::REPORT(Cps); RTMB::REPORT(Fse)
      # last year's seasonal equilibrium inputs (reference points and forecasts): M by season, dead selectivity and
      # yield (retained biomass) per caught fish by season and fleet
      Pms <- lapply(seq_len(nse), function(q) PL[[s$key(s$smid[q])]])
      eqs <- list(M = lapply(seq_len(nse), function(q) { z <- Mq(ny, q); if (!is.null(s$a0s)) z <- z * s$a0s$M[[q]]; z }),
                  vz = lapply(seq_len(nse), function(q) lapply(seq_len(nf), function(f) vzsf(q, f, ny))),
                  yv = lapply(seq_len(nse), function(q) lapply(seq_len(nf), function(f) {
                    a0q <- if (is.null(s$a0s)) 1 else s$a0s$F[[q]] / s$a0f
                    if (!is.null(retL[[f]])) ret_w(f, ny, Pms[[q]]) * a0q else vzsf(q, f, ny) * cwts[[q]] })))
      RTMB::REPORT(eqs)
    }
    RTMB::REPORT(linf); RTMB::REPORT(k); RTMB::REPORT(t0); RTMB::REPORT(cvl); RTMB::REPORT(cvl2)
    L1 <- vb_t0_to_L1(linf, k, t0, s$A1); RTMB::REPORT(L1)
    Mm_mult <- exp(log_dM); RTMB::REPORT(Mm_mult)
    kmult <- exp(log_kmult); a2 <- s$a2; RTMB::REPORT(kmult); RTMB::REPORT(k2); RTMB::REPORT(a2); RTMB::REPORT(linf2); rp_rep <- s$rp_sign * exp(log_rp); RTMB::REPORT(rp_rep)
    nll_l_gear <- do.call(c, nll_lg); RTMB::REPORT(nll_l_gear)
    RTMB::REPORT(nll_s); RTMB::REPORT(nll_c); RTMB::REPORT(nll_l); RTMB::REPORT(nll_i); RTMB::REPORT(nll_r); RTMB::REPORT(nll_F)
    RTMB::REPORT(nll_a); RTMB::REPORT(nll_aa); RTMB::REPORT(nll_g); rhoR <- if (isTRUE(settings$est_rho)) tanh(atanh_rho) else 0 * R0 + (settings$rho_R %||% 0); RTMB::REPORT(rhoR)
    RTMB::REPORT(sigR); RTMB::REPORT(h); RTMB::REPORT(bp)
    h_eq <- srf(0.2 * SSB0, R0, SSB0) / R0; RTMB::REPORT(h_eq)
    log_SSB <- log(SSB); log_dep <- log(SSB / SSB0_ref); log_R <- log(R); log_F <- log(Ftot)
    RTMB::ADREPORT(log_SSB); RTMB::ADREPORT(log_dep); RTMB::ADREPORT(log_R); RTMB::ADREPORT(log_F)
    nll
  }
}

#' Fit FLacc
#'
#' @param data [flacc_data()].
#' @param settings [flacc_settings()] or a list of settings to change.
#' @param sel_init named list by gear of start values of selectivity parameters on the length
#'   scale (all parameters of the gear's function), e.g. from [ss3rep_to_flacc()].
#' @param sel_fixed named list by gear of selectivity parameters on the length scale to fix
#'   (as FLicc `sel_fixed`, e.g. `list(Linefish = list(SL95 = 55))`).
#' @param start optional list of start values (see [flacc_start()]).
#' @param map optional RTMB map (named list of factors) to fix further parameters.
#' @param control passed to [stats::nlminb()].
#' @param newton maximum number of Newton steps after nlminb (taken only while the gradient is above newton_tol, and only
#'   when the step lowers the objective, or leaves it unchanged and lowers the gradient).
#' @param newton_tol Newton steps are taken only while the largest gradient exceeds this.
#' @param se compute standard errors ([RTMB::sdreport()]).
#' @param silent passed to [RTMB::MakeADFun()].
#' @param build_only return the TMB object, start values, map and bounds without fitting.
#' @param pars a parameter table ([flacc_pars()] changed with [par_set()]): values, estimated or fixed, natural-scale
#'   bounds and priors by parameter name. Rows not changed with `par_set()` are ignored.
#' @param fleets a fleet table ([flacc_fleets()] changed with [fleet_set()]): catch SDs, F methods, selectivity forms,
#'   composition and index weights, and q / variance groups by fleet, gear and index. Cells equal to what the
#'   settings give change nothing.
#' @return an object of class `flacc_fit`.
#' @export
fit_flacc <- function(data, settings = flacc_settings(), sel_fixed = NULL, sel_init = NULL, start = NULL, map = NULL,
                      control = list(iter.max = 20000, eval.max = 40000), newton = 3, newton_tol = 1e-3,
                      se = TRUE, silent = TRUE, build_only = FALSE, pars = NULL, fleets = NULL) {
  t0 <- Sys.time(); data_in <- data; start_in <- start
  # atomic matrix products (numeric matrix %*% AD vector); RTMB's default fails for them
  RTMB::TapeConfig(atomic = "enable")
  settings <- do.call(flacc_settings, settings)
  # initial F estimated: a quick first fit with the initial F held at its start values (no SEs), then the full fit with
  # it free from there (as SS3 phases; freed from its start values it can run to a crashed initial state)
  if (identical(settings$init, "F") && !isFALSE(settings$Finit_est) && !isFALSE(settings$Finit_phase) &&
      !build_only && is.null(pars)) {
    s1 <- settings; s1$Finit_est <- FALSE; s1$Finit_phase <- FALSE
    ph1 <- tryCatch(fit_flacc(data, s1, sel_fixed = sel_fixed, sel_init = sel_init, start = start, map = map, control = control,
                              newton = 0, se = FALSE, silent = silent, fleets = fleets), error = function(e) NULL)
    if (!is.null(ph1)) start <- ph1$obj$env$parList(ph1$opt$par)
  }
  settings0 <- settings; sel_fixed0 <- sel_fixed; sel_init0 <- sel_init   # as given, for update_flacc()
  if (!is.null(fleets)) {                           # fleet table (fleet_set()): into settings, selectivity forms into data
    ft <- flacc_fleets_apply(fleets, data, settings); data <- ft$data; settings <- ft$settings
  }
  settings <- flacc_tidy_settings(data, settings)   # names and natural-scale values -> internal forms
  pars_tr <- NULL
  if (!is.null(pars)) {                             # parameter table (par_set()): into settings, sel_fixed / sel_init, start, map
    pars_tr <- flacc_pars_apply(pars, data, settings, sel_fixed, sel_init)
    settings <- pars_tr$settings; sel_fixed <- pars_tr$sel_fixed; sel_init <- pars_tr$sel_init
  }
  if (!is.null(settings$comp_nodes)) data <- flacc_comp_nodes(data, settings$comp_nodes)
  if (!is.null(settings$spinup) && !isFALSE(settings$spinup)) { su <- flacc_spinup_setup(data, settings); data <- su$data; settings <- su$settings }
  settings <- flacc_ssdl_settings(data, settings)
  s <- flacc_setup(data, settings)
  par0 <- flacc_start(data, settings)
  if (length(start)) {  # start values of a different length (e.g. sel_dev of a fit without time-varying selectivity) are not used
    bad <- names(start)[names(start) %in% names(par0) & vapply(names(start), function(k) length(start[[k]]) != length(par0[[k]]), TRUE)]
    start <- start[setdiff(names(start), bad)]
  }
  par <- utils::modifyList(par0, start %||% list())
  for (k in names(pars_tr$start)) { m <- pars_tr$start[[k]]; par[[k]][m[, 1]] <- m[, 2] }   # table values
  # growth-shape values that the settings fix (Richards shape rp, two-phase growth kmult / l2mult) come from the
  # settings, not from a start taken from another fit (whose value can be the default 1 of a fit without them)
  if (!"rp" %in% settings$est_growth) par$log_rp <- par0$log_rp
  if (is.null(settings$k_change) || isFALSE(settings$k_change$est)) par$log_kmult <- par0$log_kmult
  if (!isTRUE(settings$k_change$est_linf2)) par$log_l2mult <- par0$log_l2mult
  if (is.null(start$Sm)) for (g in intersect(names(sel_init), data$gears)) {
    j <- match(g, data$gears); idx <- s$sel_start[j] + seq_len(s$sel_n[j])
    cur <- sel_unpack(data$sel_fun[[j]], par$Sm[idx], s$sel_scale[j])
    par$Sm[idx] <- sel_pack(data$sel_fun[[j]], utils::modifyList(cur, as.list(sel_init[[g]])), s$sel_scale[j])
  }
  # growth-type groups: warm start from the same model with one group (cheap), as a fit with many groups started
  # from the default values can drift to a large-stock solution with F near zero (settings$gtg_warm = FALSE: off)
  if ((settings$ngtg %||% 1) > 1 && is.null(start) && !isFALSE(settings$gtg_warm)) {
    one <- settings; one$ngtg <- 1; one$gtg_warm <- FALSE
    g0 <- tryCatch(suppressWarnings(fit_flacc(data, one, sel_fixed = sel_fixed, sel_init = sel_init, map = map, control = control,
                                              newton = 0, se = FALSE, silent = silent)),
                   error = function(e) { warning("one-group warm start failed: ", conditionMessage(e), call. = FALSE); NULL })
    if (!is.null(g0) && !isTRUE(g0$runaway)) {
      pl <- g0$par; keep <- names(pl)[vapply(names(pl), function(k) k %in% names(par) && length(pl[[k]]) == length(par[[k]]), TRUE)]
      par <- utils::modifyList(par, pl[keep])
    }
  }
  # random-effect deviations: warm start from the penalised fit (same model, sigR fixed at its start),
  # so the Laplace fit starts near the optimum of the fixed effects and the conditional modes
  if (settings$rec_devs == "random" && is.null(start)) {
    pen <- settings; pen$rec_devs <- "penalised"; pen$est_sigR <- FALSE; pen$est_rho <- FALSE
    f0 <- tryCatch(fit_flacc(data, pen, sel_fixed = sel_fixed, sel_init = sel_init, map = map, control = control, newton = 0, se = FALSE,
                             silent = silent), error = function(e) { warning("warm start failed: ", conditionMessage(e), call. = FALSE); NULL })
    if (!is.null(f0)) {
      pl <- f0$obj$env$parList(f0$opt$par)
      par <- utils::modifyList(par, pl[setdiff(names(pl), c("log_sigR", "atanh_rho"))])
    }
  }
  map_user <- map; map <- map %||% list()
  mr <- rep(NA_integer_, s$ny); mr[s$rec_on] <- seq_len(sum(s$rec_on)); par$rdev[!s$rec_on] <- 0
  if (identical(settings$rec_sum0, "exact")) mr[s$rec_mi[length(s$rec_mi)]] <- NA
  if (is.null(map_user$rdev)) map$rdev <- factor(mr)        # a user map of rdev (e.g. fixed deviations) is kept
  if (s$n_init == 0) map$rdev_init <- factor(NA)
  if (!isTRUE(settings$est_sigR)) map$log_sigR <- factor(NA)
  if (!isTRUE(settings$est_rho)) map$atanh_rho <- factor(NA)
  random <- NULL
  if (settings$rec_devs == "random") {
    random <- c(if (any(s$rec_on)) "rdev", if (s$n_init > 0) "rdev_init")
    if (!length(random)) random <- NULL
  }
  if (settings$init == "unfished" || !is.null(settings$Finit)) map$log_Finit <- factor(NA)
  if (s$nsp == 0) map$log_Fsp <- factor(NA)
  if (isTRUE(settings$catch_free)) map$log_R0 <- factor(NA)      # no catch: no scale, R0 fixed (results relative)
  if (s$nreg == 1) map$log_rmult <- factor(NA)
  if (!isTRUE(settings$est_h)) map$logit_h <- factor(NA)
  if (settings$obs_model == "mn") map$log_dm <- factor(rep(NA, length(par$log_dm)))
  if (settings$obs_model == "dm" && is.null(map_user$log_dm)) {
    # Dirichlet-multinomial: start values (e.g. SS3's ln(theta)) and fixed gears from the settings; gears without
    # compositions have no theta to estimate
    lt <- settings$dm_lntheta
    if (length(lt) && is.null(start$log_dm)) {
      if (is.null(names(lt))) lt <- stats::setNames(rep(lt, length.out = length(data$gears)), data$gears)
      k <- match(names(lt), data$gears); par$log_dm[k[!is.na(k)]] <- unname(lt[!is.na(k)])
    }
    has_comp <- vapply(data$gears, function(g) sum(data$comps[[g]]$obs) > 0 ||
                         any(vapply(data$caas %||% list(), function(ca) identical(ca$gear, g) && !isTRUE(ca$ghost), TRUE)), TRUE)
    est <- has_comp & !data$gears %in% settings$dm_fixed
    lev <- ifelse(est, cumsum(est), NA)
    # settings$dm_share (gear = gear whose theta it uses; SS3: one theta per fleet for its retained, discard and
    # whole-catch samples): shared gears take the level and start value of their target
    for (g in names(settings$dm_share)) {
      j <- match(g, data$gears); k <- match(settings$dm_share[[g]], data$gears)
      if (is.na(j) || is.na(k)) next
      lev[j] <- lev[k]; par$log_dm[j] <- par$log_dm[k]
    }
    map$log_dm <- factor(lev, levels = sort(unique(lev[!is.na(lev)])))
    s$dm_pidx <- which(!is.na(lev) & !duplicated(lev))   # one gear per estimated theta (for settings$dm_prior)
  }
  if (s$ntv == 0) map$sel_dev <- factor(NA)
  if (is.null(settings$init_regime) || isFALSE(settings$init_regime$est)) map$log_rinit <- factor(NA)
  cm_on <- data$fleets %in% (settings$catch_mult_est %||% character(0))
  map$log_cmult <- factor(ifelse(cm_on, seq_along(cm_on), NA))
  # catchability power (SS3 Q link 3): estimated for the indices in settings$q_power
  qp_on <- names(data$indices) %in% (settings$q_power %||% character(0))
  map$q_pow <- factor(if (s$ni && any(qp_on)) ifelse(qp_on, seq_len(s$ni), NA) else rep(NA, length(par$q_pow)))
  # indices of model quantities without selectivity (SS3 special surveys 31, 32, 34): q fixed at 1 unless settings$q_est
  if (s$nq > 0) {
    spec <- vapply(s$idx, function(ix) ix$sel %in% c("dep", "rdev", "SSBrdev"), TRUE)
    fixq <- vapply(seq_len(s$nq), function(k) all(spec[s$sets.q == k]) && !isTRUE(settings$q_est), TRUE)
    if (any(fixq)) map$log_q <- factor(ifelse(fixq, NA, seq_len(s$nq)))
  }
  if (is.null(s$area) || !isTRUE(s$area$est)) map$area_x <- factor(rep(NA, length(par$area_x)))
  if (is.null(s$area$dev)) map$area_dev <- factor(NA)
  if (is.null(s$setl) || !isTRUE(s$setl$est)) map$set_x <- factor(rep(NA, length(par$set_x)))
  if (is.null(s$setl$dev)) map$set_dev <- factor(NA)
  if (is.null(s$ret$ndev) || s$ret$ndev == 0) map$ret_dev <- factor(NA)
  if (length(par$log_Finit) > 1) { mFi <- seq_along(par$log_Finit); mFi[as.vector(settings$Finit) <= 0] <- NA; map$log_Finit <- factor(mFi) }
  if (isFALSE(settings$Finit_est)) map$log_Finit <- factor(rep(NA, length(par$log_Finit)))   # initial F fixed at settings$Finit
  if (is.logical(settings$Finit_est) && length(settings$Finit_est) == length(par$log_Finit) && length(par$log_Finit) > 1) {
    mFi <- seq_along(par$log_Finit); mFi[!settings$Finit_est | as.vector(settings$Finit) <= 0] <- NA   # by season and fleet
    map$log_Finit <- factor(mFi)
  }
  map$ret_par <- if (is.null(s$ret$f)) factor(NA) else { m <- seq_along(par$ret_par); m[!as.vector(s$ret$est)] <- NA; factor(m) }
  if (!s$off$n) map$sel_off <- factor(NA) else if (is.null(map_user$sel_off)) {
    fx <- unlist(lapply(settings$sel_sex[data$gears[s$off$j]], function(x) x$fixed %||% rep(FALSE, 5)))
    map$sel_off <- factor(ifelse(fx, NA, cumsum(!fx)))
  }
  for (gp in c("linf", "k", "t0", "L1", "cvl", "cvl_old")) {
    nm <- switch(gp, t0 = "t0", cvl_old = "log_cvl2", paste0("log_", gp))
    if (!gp %in% settings$est_growth || (gp == "cvl_old" && !s$two_cv)) map[[nm]] <- factor(rep(NA, s$ns))
  }
  if ("L1" %in% settings$est_growth && s$L1_shared && is.null(map_user$log_L1)) map$log_L1 <- factor(rep(1, s$ns))
  if (!s$est_Mm) map$log_dM <- factor(NA)
  if (!s$est_M) map$log_Mmult <- factor(NA)
  if (is.null(settings$k_change) || isFALSE(settings$k_change$est)) map$log_kmult <- factor(NA)
  if (!isTRUE(settings$k_change$est_linf2)) map$log_l2mult <- factor(NA)
  if (!"rp" %in% settings$est_growth) map$log_rp <- factor(rep(NA, s$ns))
  if (!isTRUE(s$lor_est)) map$log_cM <- factor(NA)
  if (s$nv > 0) {
    est <- rep_len(settings$sdi.est, s$nv)
    map$log_sdi <- factor(ifelse(est, seq_len(s$nv), NA))
  }
  # indices without observations in the fitted years (e.g. after flacc_cut_years()): nothing informs their catchability,
  # extra SD or power, so these are held at their start values (estimated, they make the Hessian singular)
  if (s$ni > 0) {
    has_obs <- vapply(s$idx, function(ix) any(is.finite(ix$obs)), TRUE)
    if (!all(has_obs)) {
      fixm <- function(m, n, grp) { mm <- if (is.null(m)) seq_len(n) else as.integer(m)
        for (k in seq_len(n)) if (!any(has_obs[grp == k])) mm[k] <- NA
        factor(mm, levels = unique(mm[!is.na(mm)])) }
      if (s$nq > 0) map$log_q <- fixm(map$log_q, s$nq, s$sets.q)
      if (s$nv > 0) map$log_sdi <- fixm(map$log_sdi, s$nv, s$sets.var)
      if (length(par$q_pow) == s$ni) map$q_pow <- fixm(map$q_pow, s$ni, seq_len(s$ni))
      message("fit_flacc: no observations in the fitted years for index ", paste(names(data$indices)[!has_obs], collapse = ", "),
              "; its catchability is not estimated")
    }
  }
  fixF <- if (!is.null(s$Cseason)) matrix(aperm(s$Cseason, c(2, 1, 3)), ncol = s$nf) <= 0 else data$C <= 0
  if (any(s$hybrid)) fixF[, s$hybrid] <- TRUE        # hybrid fleets: F solved from the catch
  if (isTRUE(settings$catch_free)) { fixF[] <- FALSE; fixF[rep(s$spin, each = nrow(fixF) / s$ny), ] <- TRUE }   # no catch (SS-DL "estimate F"): F free by fleet and year
  if (any(fixF)) { par$log_F[fixF & !(col(fixF) %in% which(s$hybrid))] <- -20; mF <- seq_along(par$log_F); mF[fixF] <- NA; map$log_F <- factor(mF) }
  if (!is.null(sel_fixed)) {
    mS <- if (is.null(map$Sm)) seq_along(par$Sm) else as.integer(map$Sm)
    for (g in names(sel_fixed)) {
      j <- match(g, data$gears); idx <- s$sel_start[j] + seq_len(s$sel_n[j])
      cur <- sel_unpack(data$sel_fun[[j]], par$Sm[idx], s$sel_scale[j])
      new <- utils::modifyList(cur, as.list(sel_fixed[[g]]))
      par$Sm[idx] <- sel_pack(data$sel_fun[[j]], new, s$sel_scale[j])
      fx <- names(cur) %in% names(sel_fixed[[g]])
      if (data$sel_fun[[j]] == "logistic") fx[2] <- "SL95" %in% names(sel_fixed[[g]])
      mS[idx[fx]] <- NA
    }
    map$Sm <- factor(mS)
  }
  # specification parameters of SS3 forms that are never estimated: first and offset of the simple double logistic
  # (SS3 9 / 19), first and last of the range form (SS3 11)
  spec <- list(ss3_dlogistic = 5:6, ss3_dlogistic_age = 5:6, ss3_range = 1:2, ss3_range_age = 1:2)
  sj <- which(vapply(data$sel_fun, function(f) f %in% names(spec), TRUE))
  if (length(sj)) {
    mS <- if (is.null(map$Sm)) seq_along(par$Sm) else as.integer(map$Sm)
    for (j in sj) mS[s$sel_start[j] + spec[[data$sel_fun[[j]]]]] <- NA
    map$Sm <- factor(mS)
  }
  # gears whose length compositions are predicted through a fleet (settings$comp_fleet, e.g. discard samples): their
  # own selectivity parameters are not used
  lk <- which(!is.na(s$comp_link))
  if (length(lk)) {
    mS <- if (is.null(map$Sm)) seq_along(par$Sm) else as.integer(map$Sm)
    for (j in lk) mS[s$sel_start[j] + seq_len(s$sel_n[j])] <- NA
    map$Sm <- factor(mS)
  }
  # growth fixed: precompute the length keys and biology (settings$freeze_growth = FALSE keeps them in the tape)
  gpn <- intersect(c("log_linf", "log_k", "t0", "log_L1", "log_cvl", "log_cvl2", "log_kmult", "log_l2mult", "log_rp"), names(par))
  g_fixed <- all(vapply(gpn, function(nm) !is.null(map[[nm]]) && all(is.na(map[[nm]])), TRUE))
  if (s$est_growth && g_fixed && !isFALSE(settings$freeze_growth)) s <- flacc_precompute_growth(s, data, par)
  # one tape; starting log q at its conditional estimate given the other start values
  s$sbeta <- flacc_symbeta_terms(data, settings, s, map)
  # parameter table: values set by the user (after any warm start) and the elements it fixes
  for (k in names(pars_tr$start)) { m <- pars_tr$start[[k]]; par[[k]][m[, 1]] <- m[, 2] }
  for (k in names(pars_tr$fix)) {
    mk <- if (is.null(map[[k]])) seq_along(par[[k]]) else as.integer(map[[k]])
    mk[pars_tr$fix[[k]]] <- NA; map[[k]] <- factor(mk, levels = unique(mk[!is.na(mk)]))
  }
  obj <- RTMB::MakeADFun(flacc_objective(data, settings, s), par, map = map, random = random, silent = silent)
  p0 <- obj$par
  if (s$nq > 0 && is.null(start$log_q)) {        # catchability start: the mean log ratio at the start (unless given)
    r0 <- obj$report(obj$env$last.par)
    iq <- which(names(p0) == "log_q")
    qfree <- if (is.null(map$log_q)) seq_len(s$nq) else which(!is.na(map$log_q))
    for (kk in seq_along(qfree)) {
      k <- qfree[kk]; ii <- which(s$sets.q == k)
      d <- unlist(lapply(ii, function(i) { ok <- !is.na(s$idx[[i]]$obs); log(s$idx[[i]]$obs[ok]) - r0$Ilog[[i]][ok] }))
      d <- d[is.finite(d)]
      if (length(iq) >= kk && length(d)) p0[iq[kk]] <- p0[iq[kk]] + mean(d)   # an index without observations keeps its start
    }
  }
  if (any(!is.finite(p0))) stop("fit_flacc: start values that are not finite for ", paste(unique(names(p0)[!is.finite(p0)]), collapse = ", "),
                                 "; give them in start = list(...)", call. = FALSE)
  t1 <- Sys.time()
  # bounds that keep the optimiser out of regions where the population collapses (F) or overflows
  lo <- rep(-Inf, length(p0)); hi <- rep(Inf, length(p0)); pn <- names(p0)
  lo[pn == "log_F"] <- -25; hi[pn == "log_F"] <- log(10)
  if (s$est_M && !is.null(settings$M.bounds)) { lo[pn == "log_Mmult"] <- log(settings$M.bounds[1] / s$M_ref); hi[pn == "log_Mmult"] <- log(settings$M.bounds[2] / s$M_ref) }
  lo[pn == "rdev"] <- -10; hi[pn == "rdev"] <- 10
  lo[pn == "sel_dev"] <- -10; hi[pn == "sel_dev"] <- 10
  lo[pn %in% c("set_x", "area_x")] <- -10; hi[pn %in% c("set_x", "area_x")] <- 10   # shares between 4.5e-5 and 1
  sbx <- flacc_sel_bounds(data, settings, s)
  if (s$off$n) {   # sex offsets: SS3's bounds
    fm <- map$sel_off; fi <- if (is.null(fm)) seq_along(sbx$off_lo) else as.integer(fm)
    io <- which(pn == "sel_off")
    for (q in seq_along(sbx$off_lo)) if (!is.na(fi[q])) { lo[io[fi[q]]] <- sbx$off_lo[q]; hi[io[fi[q]]] <- sbx$off_hi[q] }
  }
  if (settings$dm_theta == "linear") { lo[pn == "log_dm"] <- -5; hi[pn == "log_dm"] <- 5 }   # SS3's bounds on ln(theta)
  if (!is.null(settings$dm_bounds)) { lo[pn == "log_dm"] <- settings$dm_bounds[1]; hi[pn == "log_dm"] <- settings$dm_bounds[2] }
  # selectivity bounds (flacc_sel_bounds()): SS3-like for the SS3 forms, dome modes and SDs for the FLicc forms
  iS <- which(pn == "Sm")
  if (length(iS)) {
    fm <- map$Sm; free <- if (is.null(fm)) seq_along(sbx$lo) else as.integer(fm)
    for (q in seq_along(sbx$lo)) { fi <- free[q]; if (!is.na(fi)) { lo[iS[fi]] <- sbx$lo[q]; hi[iS[fi]] <- sbx$hi[q] } }
  }

  # initial F: bounded (SS3's InitF bounds when converted; default 1e-6 to 3)
  lo[pn == "log_Finit"] <- log(settings$Finit_bounds[1] %||% 1e-6); hi[pn == "log_Finit"] <- log(settings$Finit_bounds[2] %||% 3)
  for (pb in settings$par_bounds) {                  # bounds from the parameter table (internal scale)
    mk <- if (is.null(map[[pb$internal]])) seq_along(par[[pb$internal]]) else as.integer(map[[pb$internal]])
    ii <- which(pn == pb$internal)
    for (q in pb$idx) if (!is.na(mk[q])) { if (is.finite(pb$lo)) lo[ii[mk[q]]] <- pb$lo; if (is.finite(pb$hi)) hi[ii[mk[q]]] <- pb$hi }
  }
  p0 <- pmin(pmax(p0, lo), hi)
  if (build_only) return(list(obj = obj, par = par, map = map, random = random, lo = lo, hi = hi, p0 = p0, setup = s,
                              data = data, settings = settings, args = list(sel_fixed = sel_fixed, sel_init = sel_init, map = map_user)))
  # hybrid F: a start whose stock cannot take the observed catch (F at the cap, SSB near zero) is a flat region for the
  # optimiser; raise R0 in small steps until the catches are taken (SS3 starts hybrid fits from a large R0 for this)
  if (any(s$hybrid) && any(pn == "log_R0")) {
    crash <- function(p) { rr <- tryCatch(obj$report(p), error = function(e) NULL)
      is.null(rr) || !all(is.finite(rr$SSB)) || min(rr$SSB / rr$SSB0) < 1e-3 || max(rr$Fyear) > 9.9 }
    k <- 0
    while (crash(p0) && k < 50) { p0[pn == "log_R0"] <- p0[pn == "log_R0"] + 0.02; k <- k + 1 }
    if (k > 0) message("fit_flacc: hybrid F start: log R0 raised by ", 0.02 * k, " so that the catches can be taken")
  }
  # preconditioning: scale the parameters by the square root of the Hessian's diagonal at the start, so that the
  # quasi-Newton steps are on comparable scales (log F, selectivity, deviations, q differ in curvature by orders of
  # magnitude); settings$precondition = TRUE
  psc <- 1
  if (isTRUE(settings$precondition)) {
    Hd <- tryCatch(diag(stats::optimHess(p0, obj$fn, obj$gr)), error = function(e) NULL)
    if (!is.null(Hd) && all(is.finite(Hd))) psc <- sqrt(pmax(abs(Hd), 1e-6))
  }
  opt <- stats::nlminb(p0, obj$fn, obj$gr, scale = psc, control = control, lower = lo, upper = hi)
  # nlminb can stop on relative convergence with a sizeable gradient along a ridge (e.g. M and R0): restart it from
  # where it stopped (settings$restarts, default 1), keeping the better solution
  free_grad <- function(par) { g <- as.numeric(obj$gr(par)); ab <- (par <= lo + 1e-8 & g > 0) | (par >= hi - 1e-8 & g < 0)
    if (any(!ab)) max(abs(g[!ab])) else 0 }
  for (k in seq_len(settings$restarts %||% 2)) {
    if (!is.finite(opt$objective) || free_grad(opt$par) <= 0.1) break
    o2 <- tryCatch(stats::nlminb(opt$par, obj$fn, obj$gr, scale = psc, control = control, lower = lo, upper = hi), error = function(e) NULL)
    # a preconditioned restart can stop at once on X-convergence along a ridge (e.g. steepness and R0 with wide bounds):
    # then restart on the unscaled parameters
    if (length(psc) > 1 && (is.null(o2) || o2$iterations <= 2 || o2$objective > opt$objective - 1e-6)) {
      o3 <- tryCatch(stats::nlminb(opt$par, obj$fn, obj$gr, control = control, lower = lo, upper = hi), error = function(e) NULL)
      if (!is.null(o3) && is.finite(o3$objective) && (is.null(o2) || o3$objective < o2$objective)) o2 <- o3
    }
    if (getOption("flacc.debug", FALSE)) message("restart ", k, ": objective ", opt$objective, " -> ", o2$objective, ", grad ", free_grad(o2$par), ", it ", o2$iterations, " ", o2$message)
    if (is.null(o2) || !is.finite(o2$objective) || o2$objective > opt$objective + 1e-8) break
    o2$iterations <- opt$iterations + o2$iterations; opt <- o2
  }
  # Newton steps only while the gradient is above newton_tol; the last Hessian is reused by sdreport
  H <- NULL
  for (i in seq_len(newton)) {
    g <- as.numeric(obj$gr(opt$par))
    # parameters held at a bound by their gradient take no Newton step (their gradient is not zero at the optimum)
    hold <- (opt$par <= lo + 1e-8 & g > 0) | (opt$par >= hi - 1e-8 & g < 0)
    if (!any(!hold) || max(abs(g[!hold])) < newton_tol) break
    H <- tryCatch(stats::optimHess(opt$par, obj$fn, obj$gr), error = function(e) NULL)
    if (is.null(H) || any(!is.finite(H))) { H <- NULL; break }   # no finite Hessian here: keep the fit as it is (not converged)
    step <- numeric(length(g))
    st <- tryCatch(solve(H[!hold, !hold, drop = FALSE], g[!hold]), error = function(e) NULL)
    if (is.null(st)) break
    step[!hold] <- st
    p1 <- pmin(pmax(opt$par - step, lo), hi); f1 <- obj$fn(p1)
    if (getOption("flacc.debug", FALSE)) message("newton ", i, ": objective ", opt$objective, " -> ", f1, ", grad ", free_grad(opt$par), " -> ", free_grad(p1))
    # accept a step that lowers the gradient without raising the objective (a step that only shaves the objective at
    # rounding level while the gradient grows, as on a flat ridge, is not taken)
    if (is.finite(f1) && (f1 < opt$objective - 1e-4 || (f1 <= opt$objective + 1e-8 && free_grad(p1) < free_grad(opt$par)))) {
      opt$par <- p1; opt$objective <- f1 } else break
  }
  t_opt <- as.numeric(difftime(Sys.time(), t1, units = "secs"))
  obj$fn(opt$par)
  rep <- obj$report(obj$env$last.par.best)
  sd <- if (se) tryCatch(RTMB::sdreport(obj, opt$par, hessian.fixed = H), error = function(e) NULL) else NULL
  fit <- structure(list(data = data, settings = settings, setup = s, obj = obj, opt = opt, report = rep,
                        sdrep = sd, maxgrad = max(abs(obj$gr(opt$par))),
                        time = c(total = as.numeric(difftime(Sys.time(), t0, units = "secs")), optim = t_opt)),
                   class = "flacc_fit")
  fit$args <- list(sel_fixed = sel_fixed0, sel_init = sel_init0, pars = pars, fleets = fleets, start = start, map = map_user, control = control, newton = newton, se = se)
  # estimated, Lorenzen or yearly M: the benchmark M of the fit (bio.years mean for yearly M) for reference points etc.
  # areas: the estimated recruitment split enters the equilibria of reference points, forecasts and FLR
  if ((!is.null(fit$setup$area) || !is.null(fit$setup$setl)) && !is.null(fit$report$wbt)) fit$setup$wb <- as.numeric(fit$report$wbt)
  if ((isTRUE(fit$setup$est_Mm) || isTRUE(fit$setup$est_M) || isTRUE(fit$setup$lor) || !is.null(fit$report$M_y)) && !is.null(fit$report$M_v)) fit$setup$M_v <- as.numeric(fit$report$M_v)
  if (fit$setup$nreg > 1 && !is.null(fit$report$SSB0_ref)) {   # time-varying R0: status and refpts against the reference regime
    fit$report$SSB0_base <- fit$report$SSB0; fit$report$R0_base <- fit$report$R0
    fit$report$SSB0 <- fit$report$SSB0_ref; fit$report$R0 <- fit$report$R0_ref
  }
  if (!is.null(pars)) fit$pars_in <- pars
  if (!is.null(pars) || !is.null(fleets)) fit$settings_user <- settings0   # settings before the tables went in
  fit$bounds <- list(lo = stats::setNames(lo, names(opt$par)), hi = stats::setNames(hi, names(opt$par)))
  fit$map <- map
  fit$par <- obj$env$parList(opt$par)  # estimates as a parameter list (usable as start after the fit is saved and reloaded)
  # parameters held at a bound with the gradient pointing out of the box are at a constrained optimum
  gr <- as.numeric(obj$gr(opt$par)); ab <- (opt$par <= lo + 1e-8 & gr > 0) | (opt$par >= hi - 1e-8 & gr < 0)
  fit$at_bound <- names(opt$par)[ab]; fit$maxgrad_free <- if (any(!ab)) max(abs(gr[!ab])) else 0
  if (length(fit$at_bound)) message("fit_flacc: at bounds: ", paste(unique(fit$at_bound), collapse = ", "))
  # fleets with catches but no compositions in the fitted years (e.g. lengths only after a cut's last year): nothing
  # but an index can inform their selectivity, which then often runs to a bound
  nocomp <- vapply(data$gears, function(g) { cm <- data$comps[[g]]; is.null(cm) || !any((cm$n %||% cm$ess %||% 0) > 0) }, TRUE)
  nocomp <- nocomp & data$gears %in% data$fleets & !data$gears %in% names(sel_fixed)
  if (any(nocomp) && "Sm" %in% fit$at_bound)
    message("fit_flacc: no compositions in the fitted years for ", paste(data$gears[nocomp], collapse = ", "),
            ": its selectivity is not informed by the data; fix it (sel_fixed) or share another fleet's")
  if (opt$convergence != 0 || !is.finite(fit$maxgrad_free) || fit$maxgrad_free > 0.1)
    warning("fit_flacc: not converged (", opt$message, "; max gradient ", signif(fit$maxgrad_free, 3),
            "). Refit with start = fit$par, or more iterations in control.", call. = FALSE)
  # runaway: the catches are taken with F near zero, i.e. the stock was scaled up until the catches do not matter
  # (a local solution far from the optimum; refit from another start, e.g. a fit with one growth group)
  Fmx <- suppressWarnings(max(fit$report$Ftot, na.rm = TRUE))
  fit$runaway <- is.finite(Fmx) && Fmx < 1e-3 && sum(data$C, na.rm = TRUE) > 0
  # runaway: refit from other R0 starts (x 2, 0.5, 4) and keep a fit that is not a runaway and has a lower objective
  if (fit$runaway && !isFALSE(settings$runaway_retry) && is.null(start_in) && is.null(pars)) {
    s2 <- settings0; s2$runaway_retry <- FALSE
    for (m in c(2, 0.5, 4)) {
      f2 <- tryCatch(suppressWarnings(fit_flacc(data_in, s2, sel_fixed = sel_fixed0, sel_init = sel_init0,
                                                start = list(log_R0 = par0$log_R0 + log(m)), map = map_user, control = control,
                                                newton = newton, newton_tol = newton_tol, se = se, silent = silent,
                                                fleets = fleets)), error = function(e) NULL)
      if (!is.null(f2) && !isTRUE(f2$runaway) && f2$opt$objective < fit$opt$objective) {
        message("fit_flacc: runaway from the default start (objective ", round(fit$opt$objective, 2), "); refitted from R0 start x ",
                m, " (objective ", round(f2$opt$objective, 2), ")")
        f2$runaway_retry <- c(R0_start_mult = m, objective_runaway = fit$opt$objective)
        return(f2)
      }
    }
  }
  if (fit$runaway)
    warning("fit_flacc: F near zero in all years (max ", signif(Fmx, 2), "), R0 ", signif(fit$report$R0, 3),
            ": a large-stock solution", if (!isFALSE(settings$runaway_retry) && is.null(start_in)) " (also from R0 starts x 2, 0.5, 4)",
            ". Refit from another start (e.g. start = the par of a fit with ngtg = 1, or a lower R0), or add data that ",
            "inform the scale (an index).", call. = FALSE)
  fit$prbrp <- tryCatch(flacc_prbrp(fit), error = function(e) NULL)
  fit$refpts <- tryCatch(flacc_refpts(fit), error = function(e) { warning("reference points: ", conditionMessage(e)); NULL })
  if (requireNamespace("FLCore", quietly = TRUE)) fit$flr <- tryCatch(flacc_flr_basic(fit), error = function(e) {
    warning("FLR output failed: ", conditionMessage(e)); NULL })
  fit
}

#' @export
print.flacc_fit <- function(x, ...) {
  r <- x$report; ny <- length(x$data$years); y <- max(x$data$years)
  cat("FLacc fit:", x$setup$ng, "growth group(s),", x$setup$ns, "sex(es), obs_model", x$settings$obs_model, "| objective",
      round(x$opt$objective, 2), "| max gradient", signif(x$maxgrad, 2), "| convergence", x$opt$convergence, "\n")
  cat("time (s): total", round(x$time["total"], 2), ", optimisation", round(x$time["optim"], 2), "\n")
  cat("SSB/SSB0", y, ":", round(r$SSB[ny] / r$SSB0, 3))
  if (!is.null(x$refpts)) { fb <- tryCatch(flacc_F(x), error = function(e) NULL)
    cat(" | SSB/SSBmsy:", round(r$SSB[ny] / x$refpts[["SSBmsy"]], 3),
        " | F/Fmsy:", round(if (is.null(fb)) r$Ftot[ny] / x$refpts[["Fmsy"]] else fb$F[ny] / attr(fb, "Fmsy"), 3)) }
  cat("\n")
  if (length(x$settings$est_growth)) {
    sx <- x$setup$sexes
    cat("growth:", paste0(sx, ": Linf ", round(r$linf, 1), ", k ", signif(r$k, 3), ", t0 ", round(r$t0, 2),
                          ", CV ", round(r$cvl, 3), if (isTRUE(x$setup$two_cv)) paste0(" (young) ", round(r$cvl2, 3), " (old)"),
                          collapse = " | "), "\n")
  }
  if (isTRUE(x$settings$est_sigR)) cat("sigR:", round(r$sigR, 3), "\n")
  invisible(x)
}

# empirical weight at age (flacc_data(wtatage =)) expanded to the model rows: wt (stock, start of year), fec (spawning
# output: maturity x fecundity), cwt by fleet; bio_y: the years whose mean is the benchmark biology (settings$bio.years,
# default the last 3)
flacc_wtaa_rows <- function(data, row_age, nse, settings) {
  w <- data$wtatage
  if (is.null(w)) return(NULL)
  # with explicit seasons the catch weights come from the season's length keys; stock and spawning weight and M by year
  # apply as in the annual model. Two sexes: M by year only (the same for both sexes)
  if (data$biol$nsex == 2 && (!is.null(w$stock) || !is.null(w$spawn)))
    stop("empirical weight at age by year is not yet available with two sexes (M at age by year is)")
  if (nse > 1) w$catch <- NULL
  ex <- function(m) if (is.null(m)) NULL else m[, row_age, drop = FALSE]
  by <- settings$bio.years
  bio_y <- if (is.null(by)) utils::tail(seq_along(data$years), 3) else which(data$years >= min(by) & data$years <= max(by))
  if (!length(bio_y)) stop("bio.years outside the model years")
  list(wt = ex(w$stock), fec = ex(w$spawn), cwt = if (!is.null(w$stock) && nse == 1) lapply(data$fleets, function(f) ex(w$catch[[f]] %||% w$stock)),
       M = ex(w$M), bio_y = bio_y)
}

# catch SD by fleet: one value, or one per fleet (named by fleet or in fleet order); a years x fleets matrix (SS3's
# catch SE by year) gives the median by fleet here and the values by year in flacc_catch_sd_y()
flacc_catch_sd <- function(csd, fleets) {
  if (is.matrix(csd)) {
    v <- apply(csd, 2, stats::median, na.rm = TRUE)
    if (!is.null(colnames(csd))) { v <- v[fleets]; v[is.na(v)] <- stats::median(csd, na.rm = TRUE) }
    return(unname(rep_len(v, length(fleets))))
  }
  if (length(csd) == 1) return(rep(csd, length(fleets)))
  if (!is.null(names(csd))) { v <- csd[fleets]; v[is.na(v)] <- stats::median(csd); return(unname(v)) }
  rep_len(csd, length(fleets))
}

# catch SD by year and fleet (years x fleets): a matrix as given (columns by fleet name or order), else the SD by fleet
flacc_catch_sd_y <- function(csd, fleets, ny) {
  if (is.matrix(csd)) {
    if (nrow(csd) != ny) stop("catch.sd as a matrix needs one row per model year")
    m <- if (!is.null(colnames(csd))) csd[, fleets, drop = FALSE] else csd[, rep_len(seq_len(ncol(csd)), length(fleets)), drop = FALSE]
    m[!is.finite(m)] <- stats::median(csd, na.rm = TRUE)
    return(unname(m))
  }
  matrix(flacc_catch_sd(csd, fleets), ny, length(fleets), byrow = TRUE)
}

# scale of the packed selectivity parameters by gear: Linf for FLicc forms at length, the oldest age for FLicc forms at
# age, 1 for Stock Synthesis forms (packed = SS3 values)
flacc_sel_scale <- function(data) {
  vapply(data$gears, function(g) { f <- data$sel_fun[[g]]
    if (sel_is_ss3(f)) 1 else if (sel_is_age(f)) max(data$biol$ages) else data$biol$linf }, 1)
}

# SS3 symmetric beta prior (Get_Prior type 1) as a negative log-likelihood, 0 at the middle of the bounds; with
# psd = 0.001 it is SS3's soft bound (starter option), with the parameter's Pr_SD its symmetric-beta prior
symbeta_nll <- function(P, lo, hi, psd) {
  mu <- -(psd * log((hi + lo) * 0.5 - lo)) - (psd * log(0.5))
  -(mu + psd * log(P - lo + 1e-4) + psd * log(1 - (P - lo - 1e-4) / (hi - lo)))
}

# bounds of the selectivity parameters at their full positions (Sm: all gears; off: sex offsets), as fit_flacc()
# applies them: SS3-like for the SS3 forms (settings$sel_bounds overrides), dome modes and SDs for the FLicc forms
flacc_sel_bounds <- function(data, settings, s) {
  nS <- sum(s$sel_n); lo <- rep(-Inf, nS); hi <- rep(Inf, nS)
  bw <- min(diff(data$Lmid))
  for (j in seq_along(data$gears)) {
    sf <- data$sel_fun[[j]]; k0 <- s$sel_start[j]; nq <- s$sel_n[j]
    if (sel_is_ss3(sf)) {
      xs <- s$sel_x[[j]]; A <- max(xs); x0 <- min(xs)
      lb <- switch(sf, ss3_logistic = , ss3_logistic_age = c(x0, 0.01), ss3_rw_age = , ss3_revise_age = rep(-5, nq),
                   ss3_explogistic = , ss3_explogistic_age = c(0.02, 0.01, 0.001), ss3_dlogistic = , ss3_dlogistic_age = c(x0, 1e-3, x0, 1e-3, -Inf, -Inf),
                   ss3_dnormal_plateau = c(x0, -15, -15, -15), ss3_range = , ss3_range_age = c(-Inf, -Inf), c(x0, -15, -15, -15, -1000, -1000))
      ub <- switch(sf, ss3_logistic = , ss3_logistic_age = c(A, A), ss3_rw_age = , ss3_revise_age = rep(9, nq),
                   ss3_explogistic = , ss3_explogistic_age = c(1, 0.99, 0.5), ss3_dlogistic = , ss3_dlogistic_age = c(A, 10, 2 * A, 10, Inf, Inf),
                   ss3_dnormal_plateau = c(0.99 * A, 15, 15, 15), ss3_range = , ss3_range_age = c(Inf, Inf), c(0.99 * A, 5, 15, 15, 5, 5))
      sb <- settings$sel_bounds[[data$gears[j]]]
      nb <- if (!is.null(sb)) sel_bounds_natural(sb, sf, nq, s$sel_scale[j])
      if (!is.null(nb)) { lb[!is.na(nb$lo)] <- nb$lo[!is.na(nb$lo)]; ub[!is.na(nb$hi)] <- nb$hi[!is.na(nb$hi)] }
      else if (!is.null(sb)) { lb <- sb$lo %||% lb; ub <- sb$hi %||% ub }
      lo[k0 + seq_len(nq)] <- lb; hi[k0 + seq_len(nq)] <- ub
      next
    }
    # dome modes bounded at 1e-4 x Linf (else a mode of a curve that only descends over the bins runs off to log 0,
    # a flat direction the optimiser crawls along) and below 1.5 x the largest bin; SDs at least half a bin
    bnd <- switch(sel_base(sf), dsnormal = , dsnormalf = list(mode = 1, sd = 2:3), normal = , hnormal = list(mode = 1, sd = 2),
                  binormal = list(mode = 1, sd = c(2, 4)), bidsnormal = list(mode = 1, sd = c(2, 4, 5)), NULL)
    if (is.null(bnd)) next
    xs <- s$sel_x[[j]]; sc <- s$sel_scale[j]; bwj <- if (sel_is_age(sf)) 0.1 else bw
    lo[k0 + bnd$mode] <- log(1e-4); hi[k0 + bnd$mode] <- log(1.5 * max(xs) / sc)
    lo[k0 + bnd$sd] <- log(bwj / 2 / sc)
  }
  # user bounds by name on the natural scale (all forms; FLicc forms through their packed transform)
  for (j in seq_along(data$gears)) {
    sb <- settings$sel_bounds[[data$gears[j]]]; sf <- data$sel_fun[[j]]
    if (is.null(sb) || sel_is_ss3(sf)) next
    nb <- sel_bounds_natural(sb, sf, s$sel_n[j], s$sel_scale[j]); if (is.null(nb)) next
    k <- s$sel_start[j] + seq_len(s$sel_n[j])
    lo[k][!is.na(nb$lo)] <- nb$lo[!is.na(nb$lo)]; hi[k][!is.na(nb$hi)] <- nb$hi[!is.na(nb$hi)]
  }
  so <- settings$sel_sex[data$gears[s$off$j]]
  list(lo = lo, hi = hi,
       off_lo = unlist(lapply(so, function(x) x$lo %||% c(-100, -15, -15, -15, 0.01))),
       off_hi = unlist(lapply(so, function(x) x$hi %||% c(100, 15, 15, 15, 1))))
}

# symmetric-beta terms on the estimated selectivity parameters with two finite bounds: SS3 soft bounds
# (settings$soft_bounds, Pr_SD 0.001) and SS3's symmetric-beta priors (settings$sel_symbeta[[gear]]: Pr_SD by
# parameter, NA for none; settings$sel_sex[[gear]]$symbeta for the sex offsets)
flacc_symbeta_terms <- function(data, settings, s, map) {
  b <- flacc_sel_bounds(data, settings, s)
  est <- function(m, n) if (is.null(m)) rep(TRUE, n) else !is.na(m)
  eS <- est(map$Sm, length(b$lo)); eO <- if (s$off$n) est(map$sel_off, length(b$off_lo)) else logical(0)
  ok <- function(e, lo, hi) e & is.finite(lo) & is.finite(hi)
  out <- list()
  add <- function(par, idx, lo, hi, psd, kind) if (length(idx)) out[[length(out) + 1]] <<- list(par = par, idx = idx, lo = lo, hi = hi, psd = psd, kind = kind)
  if (isTRUE(settings$soft_bounds)) {
    i <- which(ok(eS, b$lo, b$hi)); add("Sm", i, b$lo[i], b$hi[i], rep(0.001, length(i)), "soft")
    i <- which(ok(eO, b$off_lo, b$off_hi)); add("sel_off", i, b$off_lo[i], b$off_hi[i], rep(0.001, length(i)), "soft")
  }
  psd <- rep(NA_real_, length(b$lo))
  for (g in intersect(names(settings$sel_symbeta), data$gears)) {
    j <- match(g, data$gears); v <- settings$sel_symbeta[[g]]
    if (!sel_is_ss3(data$sel_fun[[j]])) next   # SS3's priors are on SS3's parameters
    psd[s$sel_start[j] + seq_len(min(length(v), s$sel_n[j]))] <- v[seq_len(min(length(v), s$sel_n[j]))]
  }
  i <- which(ok(eS, b$lo, b$hi) & is.finite(psd) & psd > 0); add("Sm", i, b$lo[i], b$hi[i], psd[i], "prior")
  if (s$off$n) {
    po <- unlist(lapply(settings$sel_sex[data$gears[s$off$j]], function(x) x$symbeta %||% rep(NA_real_, 5)))
    i <- which(ok(eO, b$off_lo, b$off_hi) & is.finite(po) & po > 0); add("sel_off", i, b$off_lo[i], b$off_hi[i], po[i], "prior")
  }
  out
}

# ---------------------------------------------------------------------------------------------------------------------
# sex change (sequential hermaphroditism)
# ---------------------------------------------------------------------------------------------------------------------

# settings$sex_change = list(from = "M" (protandry, male to female; "F" protogyny), rate = by age 0..tmax (the fraction
# of fish of that age that change sex; SS3's Herma_Trans), or a50, sd, asym (SS3: asym x pnorm((age - a50) / sd)),
# timing = "age" (on ageing, once a year) or "season" (at the start of every season, SS3 hermaphroditism season -1)).
# Fish entering age a change at the rate of age a - 1 (SS3). Rows: age fastest, then growth group, then sex.
flacc_sexchange_setup <- function(x, sexes, ages, ng, nse = 1, sdur = rep(1 / nse, nse)) {
  if (is.null(x)) return(NULL)
  if (length(sexes) != 2) stop("sex_change needs a two-sex life history")
  from <- match(x$from %||% "M", sexes); if (is.na(from)) stop("sex_change$from must be one of ", paste(sexes, collapse = ", "))
  to <- 3 - from; na <- length(ages)
  rate <- if (!is.null(x$rate)) rep_len(as.numeric(x$rate), na) else (x$asym %||% 1) * stats::pnorm((ages - x$a50) / x$sd)
  if (any(rate < 0 | rate > 1)) stop("sex_change rates must be in [0, 1]")
  h <- c(0, rate[-na])                                     # by age index: entering age a changes at the rate of a - 1
  seasonal <- identical(x$timing, "season") && nse > 1
  # within-year (seasonal) changes in the equilibrium: at the rate of a - 1 as in the dynamics ("consistent"), or at the
  # rate of a (eq = "ss3", SS3's equilibrium rule)
  hw <- if (identical(x$eq, "ss3")) rate else h
  rows <- function(sx) unlist(lapply(seq_len(ng), function(g) (sx - 1) * na * ng + (g - 1) * na + seq_len(na)))
  list(from = rows(from), to = rows(to), h = rep(h, ng), hw = rep(hw, ng), rate = rate, seasonal = seasonal, nse = nse, sdur = sdur,
       na = na, ng = ng, from_sex = sexes[from], to_sex = sexes[to])
}

# apply sex change to numbers N (rows): the changing fraction of the "from" rows moves to the matching "to" rows
sc_apply <- function(N, sc, h = sc$h) {
  if (is.null(sc)) return(N)
  "[<-" <- RTMB::ADoverload("[<-")
  tr <- N[sc$from] * h
  N[sc$from] <- N[sc$from] - tr
  N[sc$to] <- N[sc$to] + tr
  N
}

# equilibrium numbers per recruit (start of the year) with sex change: per age, the year as a map of the two sexes
# (nse seasons of Z / nse with the within-year changes between them), then ageing with the change on entry; the plus
# group solved as a two-state system. Exact for the model's own dynamics. Works with numeric or AD Z.
eq_npr_sc <- function(Z, na, wb, sc, Zs = NULL) {
  "[<-" <- RTMB::ADoverload("[<-")
  # Zs (optional): Z rates by season (list), for seasonal sex change with Z that differs between seasons
  n <- Z * 0; h <- sc$h; nse <- if (isTRUE(sc$seasonal)) sc$nse else 1
  sd <- if (nse > 1) sc$sdur %||% rep(1 / nse, nse) else 1
  if (nse == 1 || is.null(Zs)) Zs <- rep(list(Z), nse)
  for (g in seq_len(sc$ng)) {
    ix <- (g - 1) * na + seq_len(na)
    rf <- sc$from[ix]; rt <- sc$to[ix]
    kf <- (rf[1] - 1) %/% na + 1; kt <- (rt[1] - 1) %/% na + 1
    ymap <- function(a) {                       # f' = mff f; t' = mtf f + mtt t over one year at age a
      hw <- sc$hw[ix[a]]
      mff <- 1; mtf <- 0; mtt <- 1
      for (q in seq_len(nse)) {
        ef <- exp(-Zs[[q]][rf[a]] * sd[q]); et <- exp(-Zs[[q]][rt[a]] * sd[q])
        mff <- mff * ef; mtf <- mtf * et; mtt <- mtt * et
        if (q < nse) { mtf <- mtf + hw * mff; mff <- mff * (1 - hw) }
      }
      list(ff = mff, tf = mtf, tt = mtt)
    }
    n[rf[1]] <- wb[kf]; n[rt[1]] <- wb[kt]
    m <- ymap(1)
    for (a in 2:na) {
      ha <- h[ix[a]]; f0 <- n[rf[a - 1]]; t0 <- n[rt[a - 1]]
      n[rf[a]] <- (1 - ha) * m$ff * f0
      n[rt[a]] <- m$tf * f0 + m$tt * t0 + ha * m$ff * f0
      if (a < na) m <- ymap(a)
    }
    mp <- ymap(na); hp <- h[ix[na]]
    xf <- n[rf[na]] / (1 - (1 - hp) * mp$ff)
    n[rf[na]] <- xf
    n[rt[na]] <- (n[rt[na]] + (mp$tf + hp * mp$ff) * xf) / (1 - mp$tt)
  }
  n
}

# season durations as fractions of the year (equal by default); checked and scaled to sum to one
flacc_season_dur <- function(x, nse) {
  if (is.null(x)) return(rep(1 / nse, nse))
  if (length(x) != nse || any(x <= 0)) stop("season_dur: ", nse, " positive durations needed")
  x / sum(x)
}
# season of within-year times tau (season starts sstart)
flacc_season_of <- function(tau, sstart) pmax(1L, findInterval(tau, sstart, rightmost.closed = FALSE))

# retention (settings$retention, by fleet: infl, width, asym = 1, dmort = 1, est = TRUE): logistic in length,
# r(L) = asym / (1 + exp(-(L - infl) / width)) (SS3 retention pattern 1); discard mortality dmort. Length compositions:
# settings$comp_part (by gear: "retained", the default for fleets with retention, "discard" or "total") and
# settings$comp_fleet (gear = fleet: samples of a gear without its own selectivity, e.g. discard length samples,
# predicted through the fleet's selectivity, F and retention)
flacc_retention_setup <- function(settings, data) {
  rt <- settings$retention; cf <- settings$comp_fleet; cpt <- settings$comp_part
  if (!length(rt) && !length(cf)) return(NULL)
  bad <- setdiff(names(rt), data$fleets); if (length(bad)) stop("retention: unknown fleet(s) ", paste(bad, collapse = ", "))
  f <- match(names(rt), data$fleets)
  for (k in seq_along(f)) { j <- match(data$fleets[f[k]], data$gears)
    if (sel_is_age(data$sel_fun[[j]])) stop("retention needs selectivity at length (", names(rt)[k], ")") }
  g <- function(x, d) vapply(rt, function(r) as.numeric(r[[x]] %||% d), 1)
  if (length(rt) && any(!is.finite(g("infl", NA)) | !is.finite(g("width", NA)))) stop("retention: infl and width needed for each fleet")
  est <- if (length(rt)) matrix(t(vapply(rt, function(r) rep_len(as.logical(r$est %||% TRUE), 2), logical(2))), ncol = 2) else NULL
  link <- rep(NA_integer_, length(data$gears))
  for (pg in names(cf)) {
    jp <- match(pg, data$gears); jf <- match(cf[[pg]], data$gears)
    if (is.na(jp) || is.na(jf)) stop("comp_fleet: ", pg, " = ", cf[[pg]], " needs two gears")
    link[jp] <- jf
  }
  part <- rep("retained", length(data$gears))
  for (pg in names(cpt)) { jp <- match(pg, data$gears); if (is.na(jp)) stop("comp_part: unknown gear ", pg)
    part[jp] <- match.arg(cpt[[pg]], c("retained", "discard", "total")) }
  out <- list(link = link, part = part)
  if (length(rt)) {
    out <- c(out, list(f = f, infl = g("infl", NA), width = g("width", NA), asym = g("asym", 1), dmort = g("dmort", 1), est = est))
    # deviations of the inflection by year: list(years (or values named by year), se, rw = TRUE, start)
    pos <- 0; out$dev <- lapply(rt, function(r) {
      dv <- r$dev; if (is.null(dv)) return(NULL)
      yr <- dv$years; yi <- match(yr, data$years); if (anyNA(yi)) stop("retention dev: years outside the model")
      x <- list(yi = yi, pos = pos + seq_along(yi), se = dv$se %||% 1, rw = !isFALSE(dv$rw), start = rep_len(dv$start %||% 0, length(yi)))
      pos <<- pos + length(yi); x })
    out$ndev <- pos
  }
  out
}

# areas (settings$areas): list(names, fleets = c(fleet = area), gears = c(gear = area), indices = c(index = area),
# rec_frac (base shares of the recruits by area), est = TRUE (estimate the shares), dev = list(years, sd, type = "rw" or
# "iid"): deviations of the shares by year (multinomial logit). Fleets, gears and indices not named take all areas.
# No movement between areas (yet): each area's fish stay where they recruit; one spawning stock (SSB summed).
flacc_area_setup <- function(x, data) {
  if (is.null(x)) return(NULL)
  nm <- x$names %||% paste0("A", seq_len(x$n %||% 2)); n <- length(nm)
  if (n < 2) return(NULL)
  ai <- function(v, keys, what) {
    out <- rep(NA_integer_, length(keys)); if (is.null(v)) return(out)
    bad <- setdiff(names(v), keys); if (length(bad)) stop("areas$", what, ": unknown ", paste(bad, collapse = ", "))
    a <- match(as.character(v), nm); if (anyNA(a)) stop("areas$", what, ": areas must be among ", paste(nm, collapse = ", "))
    out[match(names(v), keys)] <- a; out
  }
  fl <- ai(x$fleets, data$fleets, "fleets"); gr <- ai(x$gears, data$gears, "gears")
  gr[match(data$fleets, data$gears)] <- ifelse(is.na(gr[match(data$fleets, data$gears)]), fl, gr[match(data$fleets, data$gears)])
  inames <- names(data$indices) %||% character(0)
  ix <- ai(x$indices, inames, "indices")
  for (i in seq_along(inames)) if (is.na(ix[i])) { g <- match(data$indices[[i]]$sel %||% inames[i], data$gears); if (!is.na(g)) ix[i] <- gr[g] }
  fr <- rep_len(as.numeric(x$rec_frac %||% rep(1 / n, n)), n)
  if (any(fr <= 0)) stop("areas$rec_frac must be positive")
  dev <- NULL
  if (!is.null(x$dev)) {
    yr <- x$dev$years %||% range(data$years); yi <- which(data$years >= yr[1] & data$years <= yr[2])
    dev <- list(yi = yi, sd = x$dev$sd %||% 0.5, type = match.arg(x$dev$type %||% "rw", c("rw", "iid")))
  }
  list(n = n, names = nm, frac0 = fr / sum(fr), fleet = fl, gear = gr, index = ix, est = !isFALSE(x$est), dev = dev)
}

# SS3 tail compression (mintailcomp): the bins below lo pooled into lo and those above hi into hi (one sex's vector)
flacc_tail <- function(v, lo, hi) {
  "c" <- RTMB::ADoverload("c")
  nl <- length(v); lo <- max(1L, as.integer(lo)); hi <- min(nl, as.integer(hi))
  if (lo <= 1 && hi >= nl) return(v)
  mid <- if (hi - lo > 1) v[(lo + 1):(hi - 1)] else NULL
  c(sum(v[seq_len(lo)]), mid, sum(v[hi:nl]))
}

# settings$comp_tail (by gear: data.frame year, lo, hi in length (lower bin limits), as SS3 reports the used bins after
# tail compression) -> by gear a years x 2 matrix of bin indices (NA: no compression), or NULL
flacc_comp_tail <- function(ct, data, yrs) {
  out <- vector("list", length(data$gears))
  for (g in names(ct)) {
    j <- match(g, data$gears); if (is.na(j)) next
    d <- ct[[g]]; m <- matrix(NA_integer_, length(yrs), 2)
    i <- match(d$year, yrs); ok <- !is.na(i)
    m[i[ok], 1] <- match(d$lo[ok], data$LB); m[i[ok], 2] <- match(d$hi[ok], data$LB)
    out[[j]] <- m
  }
  out
}

# SS3 CompressBins: the bins from nkeep on pooled into bin nkeep (one sex's vector)
flacc_compress <- function(v, nkeep) {
  "c" <- RTMB::ADoverload("c")
  nl <- length(v); if (nkeep >= nl) return(v)
  c(v[seq_len(nkeep - 1)], sum(v[nkeep:nl]))
}
