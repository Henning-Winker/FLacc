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
softfloor <- function(x, lo = 1e-3, eps = 1e-3) lo + 0.5 * ((x - lo) + sqrt((x - lo)^2 + eps^2))

# precompute everything that does not depend on parameters
flacc_setup <- function(data, settings) {
  b <- data$biol; bs <- b$bs %||% list(U = b); ns <- length(bs)
  cvl <- vapply(seq_len(ns), function(i) {
    v <- if (i == 1) settings$CVL else (settings$CVL_m %||% settings$CVL)
    v %||% (if (is.finite(bs[[i]]$cvl %||% NA)) bs[[i]]$cvl else 0.1)
  }, 1)
  gtgs <- lapply(seq_len(ns), function(i)
    flacc_gtg(settings$ngtg, settings$maxsd, cvl[i], if (is.null(settings$cv_res)) NULL else settings$cv_res * cvl[i] / cvl[1]))
  gtg <- gtgs[[1]]; rho <- gtg$cv_res / gtg$cv
  zn <- flacc_timing("continuous", settings$znodes)
  ages <- b$ages; na <- length(ages); ng <- gtg$n; nl <- length(data$LB); ny <- length(data$years)
  nb <- ng * ns; R <- na * nb
  key <- function(t) sprintf("%.6f", t)
  taus <- unique(c(zn$tau, unlist(lapply(data$comps, function(x) x$timing$tau)),
                   unlist(lapply(data$indices, function(x) x$tau)),
                   unlist(lapply(data$alks, function(x) x$timing$tau))))
  growth0 <- lapply(seq_len(ns), function(i) c(linf = bs[[i]]$linf, k = bs[[i]]$k, t0 = bs[[i]]$t0, cv = cvl[i]))
  est_growth <- length(settings$est_growth) > 0
  P <- tP <- NULL
  if (!est_growth) {
    P <- stats::setNames(lapply(taus, function(t) pla_sex(data$LB, ages, gtgs, growth0, t)), key(taus))
    tP <- lapply(P, t)
  }
  np <- sel_npar(data$sel_fun)
  pos <- function(a, k) (k - 1) * na + a
  src <- integer(R); plus_pos <- age0 <- integer(nb)
  for (k in seq_len(nb)) {
    for (a in 2:na) src[pos(a, k)] <- pos(a - 1, k)
    src[pos(1, k)] <- pos(1, k)
    plus_pos[k] <- pos(na, k); age0[k] <- pos(1, k)
  }
  row_sex <- rep(seq_len(ns), each = na * ng); row_age <- rep(rep(seq_len(na), ng), ns)
  ind <- lapply(seq_len(ns), function(i) as.numeric(row_sex == i))
  wb <- rep(gtg$w, ns) * rep(b$sex_ratio %||% 1, each = ng)
  # aggregation of rows to ages: by sex code F, M, U (U = all sexes)
  Asex <- list()
  sx_names <- names(bs)
  for (code in c("F", "M", "U")) {
    keep <- if (code == "U") rep(TRUE, R) else if (code %in% sx_names) row_sex == match(code, sx_names) else rep(FALSE, R)
    A <- matrix(0, na, R); A[cbind(row_age[keep], which(keep))] <- 1
    Asex[[code]] <- A
  }
  # biology by row from each row's length (gtg_bio) or at age; male maturity 0 (female SSB);
  # works with numeric or AD growth parameters (vectors by sex)
  z <- gtg$z
  bio_rows <- function(linf, k, t0, cv) {
    "c" <- RTMB::ADoverload("c")
    wt <- cwt <- mat <- NULL
    for (i in seq_len(ns)) {
      bi <- bs[[i]]
      if (isTRUE(bi$gtg_bio)) {
        lg <- linf[i] * (1 + cv[i] * sqrt(max(1 - rho^2, 0)) * rep(z, each = na))
        l0 <- softfloor(lg * (1 - exp(-k[i] * (rep(ages, ng) - t0[i]))))
        lm <- softfloor(lg * (1 - exp(-k[i] * (rep(ages, ng) + 0.5 - t0[i]))))
        w <- bi$a * l0^bi$b; cw <- bi$a * lm^bi$b
        m <- 1 / (1 + exp(-log(19) * (l0 - bi$L50) / (bi$L95 - bi$L50))) * rep(c(0, rep(1, na - 1)), ng)
      } else {
        w <- rep(bi$wt_a, ng) + 0 * linf[i]; cw <- rep(bi$cwt_a, ng) + 0 * linf[i]; m <- rep(bi$mat_a, ng) + 0 * linf[i]
      }
      if (ns == 2 && i == 2) m <- m * 0
      wt <- if (is.null(wt)) w else c(wt, w); cwt <- if (is.null(cwt)) cw else c(cwt, cw)
      mat <- if (is.null(mat)) m else c(mat, m)
    }
    list(wt = wt, cwt = cwt, mat = mat)
  }
  gv <- function(x) vapply(growth0, function(g) g[[x]], 1)
  bio0 <- bio_rows(gv("linf"), gv("k"), gv("t0"), gv("cv"))
  M_v <- unlist(lapply(seq_len(ns), function(i) rep(bs[[i]]$M_a, ng)))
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
    list(y = x$y, sex = x$sex, timing = x$timing, N = x$N[, lc, drop = FALSE], nl_obs = colSums(x$N)[lc], S = S)
  })
  list(na = na, ng = ng, ns = ns, nb = nb, R = R, nl = nl, ny = ny, nf = length(data$fleets), gtg = gtg, gtgs = gtgs,
       rho = rho, zn = zn, key = key, taus = taus, growth0 = growth0, est_growth = est_growth,
       wt_v = bio0$wt, cwt_v = bio0$cwt, mat_v = bio0$mat, M_v = M_v, bio_rows = bio_rows,
       P = P, tP = tP, sel_start = cumsum(c(0, np[-length(np)])), sel_n = np,
       src = src, plus_pos = plus_pos, age0 = age0, wb = wb, wg = wb, row_sex = row_sex, row_age = row_age,
       ind = ind, Asex = Asex, sexes = sx_names,
       fleet_gear = match(data$fleets, data$gears),
       Linf = b$linf, sigR = settings$sigR %||% b$sigR, ni = ni, idx = idx, alk = alk,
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
    o <- colSums(data$comps[[g]]$obs)
    sel_start(data$sel_fun[[g]], data$Lmid[which.max(o)] / b$linf)
  }))
  bpr <- sum(exp(-cumsum(c(0, b$M_a[-length(b$M_a)]))) * b$wt_a)
  gv <- function(x) vapply(s$growth0, function(g) g[[x]], 1)
  list(log_R0 = log(max(rowSums(data$C)) / 0.15 / bpr),
       log_F = matrix(log(0.2), s$ny, s$nf), rdev = rep(0, s$ny), Sm = Sm, log_Finit = log(0.1),
       log_dm = rep(log(50), length(data$gears)),
       log_q = rep(0, s$nq), log_sdi = rep(log(0.1), s$nv),
       log_linf = log(gv("linf")), log_k = log(gv("k")), t0 = gv("t0"), log_cvl = log(gv("cv")))
}

# equilibrium numbers per recruit by row for total mortality Z (vector over rows; nb blocks of na ages)
eq_npr <- function(Z, na, nb, wb) {
  "[<-" <- RTMB::ADoverload("[<-")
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
comp_nll <- function(o, p, n, settings, log_dm) {
  if (settings$obs_model == "mn") return(-sum(o * log(p)))
  a0 <- if (settings$dm_theta == "linear") exp(log_dm) * n else exp(log_dm)
  -(lgamma(a0) - lgamma(n + a0) + sum(lgamma(o + a0 * p) - lgamma(a0 * p)))
}

flacc_objective <- function(data, settings, s) {
  b <- data$biol
  M_v <- s$M_v
  ztau <- s$zn$tau; zw <- s$zn$w
  lam_l <- vapply(data$gears, function(g) settings$lambda.lfd[[g]] %||% 1, 1)
  lam_i <- vapply(names(data$indices), function(g) settings$lambda[[g]] %||% 1, 1)
  qpr <- if (is.null(settings$q)) NULL else matrix(settings$q, ncol = 3, byrow = !is.matrix(settings$q))
  ns <- s$ns; two <- ns == 2
  gv <- function(x) vapply(s$growth0, function(g) g[[x]], 1)
  g0 <- list(linf = gv("linf"), k = gv("k"), t0 = gv("t0"), cv = gv("cv"))
  tAE <- if (is.null(s$AE)) NULL else t(s$AE)
  function(par) {
    "[<-" <- RTMB::ADoverload("[<-"); "c" <- RTMB::ADoverload("c")
    RTMB::getAll(par)
    R0 <- exp(log_R0); h <- b$h; sigR <- s$sigR
    linf <- exp(log_linf); k <- exp(log_k); cvl <- exp(log_cvl)
    # length keys and biology: precomputed, or in the tape when growth is estimated
    if (s$est_growth) {
      PL <- stats::setNames(lapply(s$taus, function(t)
        pla_ad(data$LB, b$ages, s$gtg$z, s$rho, linf, k, t0, cvl, t)), s$key(s$taus))
      tPL <- lapply(PL, t)
      bio <- s$bio_rows(linf, k, t0, cvl)
      wt_v <- bio$wt; cwt_v <- bio$cwt; mat_v <- bio$mat
    } else {
      PL <- s$P; tPL <- s$tP
      wt_v <- s$wt_v; cwt_v <- s$cwt_v; mat_v <- s$mat_v
    }
    sel <- lapply(seq_along(data$gears), function(j)
      sel_packed(data$Lmid, data$sel_fun[[j]], Sm[s$sel_start[j] + seq_len(s$sel_n[j])], s$Linf))
    vz <- lapply(s$fleet_gear, function(j) {
      v <- 0
      for (kk in seq_along(ztau)) v <- v + zw[kk] * (PL[[s$key(ztau[kk])]] %*% sel[[j]])
      as.vector(v)
    })
    n0 <- eq_npr(M_v, s$na, s$nb, s$wb)
    spr0 <- sum(n0 * wt_v * mat_v); SSB0 <- R0 * spr0
    Z1 <- M_v
    if (settings$init == "F") Z1 <- M_v + exp(log_Finit) * vz[[1]]
    N <- R0 * eq_npr(Z1, s$na, s$nb, s$wb)
    ny <- s$ny; nf <- s$nf
    SSB <- R <- Ftot <- rep(0, ny) * R0
    Cpred <- matrix(0, ny, nf) * R0
    Nall <- Zall <- vector("list", ny)
    for (y in seq_len(ny)) {
      if (y > 1) {
        SSBy <- sum(N * wt_v * mat_v)
        Ry <- 4 * h * R0 * SSBy / (SSB0 * (1 - h) + SSBy * (5 * h - 1)) * exp(rdev[y] - 0.5 * sigR^2)
        N[s$age0] <- Ry * s$wb
      }
      SSB[y] <- sum(N * wt_v * mat_v); R[y] <- sum(N[s$age0])
      Fy <- exp(log_F[y, ]); Ftot[y] <- sum(Fy)
      Z <- M_v
      for (f in seq_len(nf)) Z <- Z + Fy[f] * vz[[f]]
      Nall[[y]] <- N; Zall[[y]] <- Z
      for (f in seq_len(nf)) Cpred[y, f] <- sum(Fy[f] * vz[[f]] / Z * N * (1 - exp(-Z)) * cwt_v)
      surv <- N * exp(-Z)
      nxt <- surv[s$src]
      nxt[s$plus_pos] <- nxt[s$plus_pos] + surv[s$plus_pos]
      N <- nxt
    }
    # catch (FLicc catch.sd)
    nll_c <- 0 * R0
    for (f in seq_len(nf)) for (y in seq_len(ny)) if (data$C[y, f] > 0)
      nll_c <- nll_c - RTMB::dnorm(log(data$C[y, f]), log(Cpred[y, f]), settings$catch.sd, TRUE)
    nll_F <- 0 * R0
    if (!is.null(settings$sigmaF)) for (f in seq_len(nf))
      nll_F <- nll_F - sum(RTMB::dnorm(diff(log_F[, f]), 0, settings$sigmaF, TRUE))
    # length compositions at each source's within-year timing: unsexed (both sexes), and sexed
    # (joint over length and sex when both sexes are measured, else within the measured sex)
    nll_l <- 0 * R0; Lpred <- LpredF <- LpredM <- list()
    for (j in seq_along(data$gears)) {
      cp <- data$comps[[j]]; tm <- cp$timing
      Lp <- matrix(0, ny, s$nl) * R0; LpF <- LpM <- Lp
      for (y in which(cp$ess > 0)) {
        es <- vector("list", ns)
        for (i in seq_len(ns)) {
          e <- 0
          for (kk in seq_along(tm$tau))
            e <- e + tm$w[kk] * (tPL[[s$key(tm$tau[kk])]] %*% (Nall[[y]] * exp(-Zall[[y]] * tm$tau[kk]) * s$ind[[i]]))
          es[[i]] <- as.vector(e) * sel[[j]]
        }
        eT <- es[[1]]; if (two) eT <- eT + es[[2]]
        Lp[y, ] <- eT / sum(eT)
        if (two) { LpF[y, ] <- es[[1]] / sum(eT); LpM[y, ] <- es[[2]] / sum(eT) }
        if (cp$ess_u[y] > 0) {
          o <- cp$obsU[y, ] / sum(cp$obsU[y, ]) * cp$ess_u[y]
          nll_l <- nll_l + lam_l[j] * comp_nll(o, eT / sum(eT) + 1e-12, cp$ess_u[y], settings, log_dm[j])
        }
        if (two && cp$ess_s[y] > 0) {
          nF <- sum(cp$obsF[y, ]); nM <- sum(cp$obsM[y, ])
          if (nF > 0 && nM > 0) {
            p <- c(es[[1]], es[[2]]) / sum(eT) + 1e-12; ob <- c(cp$obsF[y, ], cp$obsM[y, ])
          } else if (nF > 0) {
            p <- es[[1]] / sum(es[[1]]) + 1e-12; ob <- cp$obsF[y, ]
          } else {
            p <- es[[2]] / sum(es[[2]]) + 1e-12; ob <- cp$obsM[y, ]
          }
          o <- ob / sum(ob) * cp$ess_s[y]
          nll_l <- nll_l + lam_l[j] * comp_nll(o, p, cp$ess_s[y], settings, log_dm[j])
        }
      }
      Lpred[[j]] <- Lp; LpredF[[j]] <- LpF; LpredM[[j]] <- LpM
    }
    # age-length samples: P(read age | length, sex) of the population at the sample's timing (selectivity
    # at length cancels); multinomial over ages within each length class (as FLicc alk_flicc)
    nll_a <- 0 * R0
    for (al in s$alk) {
      y <- al$y; tm <- al$timing; E <- 0
      for (kk in seq_along(tm$tau)) {
        nn <- Nall[[y]] * exp(-Zall[[y]] * tm$tau[kk])
        E <- E + tm$w[kk] * (s$Asex[[al$sex]] %*% ((PL[[s$key(tm$tau[kk])]] * nn) %*% al$S))
      }
      if (!is.null(tAE)) E <- tAE %*% E
      cs <- matrix(1, 1, s$na) %*% E
      nll_a <- nll_a - settings$lambda.alk * (sum(al$N * log(E + 1e-12)) - sum(al$nl_obs * log(cs + s$na * 1e-12)))
    }
    # indices (JABBA3: additive observation error, q and variance groups, q priors, weights)
    nll_i <- 0 * R0; Ilog <- list()
    q <- exp(log_q); sdi <- exp(log_sdi)
    for (i in seq_len(s$ni)) {
      ix <- s$idx[[i]]; tau <- ix$tau; j <- match(ix$sel, data$gears)
      Ip <- rep(0, ny) * R0
      for (y in seq_len(ny)) {
        nn <- Nall[[y]] * exp(-Zall[[y]] * tau)
        if (ix$sel == "SSB") Ip[y] <- sum(nn * wt_v * mat_v)
        else if (ix$sel == "B") Ip[y] <- sum(nn * wt_v)
        else {
          v <- as.vector(PL[[s$key(tau)]] %*% sel[[j]])
          Ip[y] <- if (ix$units == "numbers") sum(nn * v) else sum(nn * v * wt_v)
        }
      }
      lI <- log(q[s$sets.q[i]]) + log(Ip)
      Ilog[[i]] <- lI
      ok <- which(!is.na(ix$obs))
      sdv <- if (isTRUE(settings$sdi.est) || (length(settings$sdi.est) > 1 && settings$sdi.est[s$sets.var[i]]))
        sqrt(ix$se_use[ok]^2 + sdi[s$sets.var[i]]^2) else ix$se_use[ok]
      nll_i <- nll_i - lam_i[i] * sum(RTMB::dnorm(log(ix$obs[ok]), lI[ok], sdv, TRUE))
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
    if ("linf" %in% settings$est_growth) nll_g <- nll_g + pen(log_linf, log(g0$linf), settings$linf.sd)
    if ("k" %in% settings$est_growth) nll_g <- nll_g + pen(log_k, log(g0$k), settings$k.sd)
    if ("t0" %in% settings$est_growth) nll_g <- nll_g + pen(t0, g0$t0, settings$t0.sd)
    if ("cvl" %in% settings$est_growth) nll_g <- nll_g + pen(log_cvl, log(g0$cv), settings$cvl.sd)
    nll_r <- -sum(RTMB::dnorm(rdev[-1], 0, sigR, TRUE))
    nll <- nll_c + nll_F + nll_l + nll_a + nll_i + nll_g + nll_r
    RTMB::REPORT(SSB); RTMB::REPORT(R); RTMB::REPORT(SSB0); RTMB::REPORT(R0); RTMB::REPORT(Cpred)
    RTMB::REPORT(Lpred); RTMB::REPORT(LpredF); RTMB::REPORT(LpredM)
    RTMB::REPORT(Ilog); RTMB::REPORT(q); RTMB::REPORT(sdi); RTMB::REPORT(sel)
    RTMB::REPORT(vz); RTMB::REPORT(Nall); RTMB::REPORT(Zall); RTMB::REPORT(spr0); RTMB::REPORT(Ftot)
    RTMB::REPORT(wt_v); RTMB::REPORT(cwt_v); RTMB::REPORT(mat_v); RTMB::REPORT(M_v)
    RTMB::REPORT(linf); RTMB::REPORT(k); RTMB::REPORT(t0); RTMB::REPORT(cvl)
    RTMB::REPORT(nll_c); RTMB::REPORT(nll_l); RTMB::REPORT(nll_i); RTMB::REPORT(nll_r); RTMB::REPORT(nll_F)
    RTMB::REPORT(nll_a); RTMB::REPORT(nll_g)
    log_SSB <- log(SSB); log_dep <- log(SSB / SSB0); log_R <- log(R); log_F <- log(Ftot)
    RTMB::ADREPORT(log_SSB); RTMB::ADREPORT(log_dep); RTMB::ADREPORT(log_R); RTMB::ADREPORT(log_F)
    nll
  }
}

#' Fit FLacc
#'
#' @param data [flacc_data()].
#' @param settings [flacc_settings()] or a list of settings to change.
#' @param sel_fixed named list by gear of selectivity parameters on the length scale to fix
#'   (as FLicc `sel_fixed`, e.g. `list(Linefish = list(SL95 = 55))`).
#' @param start optional list of start values (see [flacc_start()]).
#' @param map optional RTMB map (named list of factors) to fix further parameters.
#' @param control passed to [stats::nlminb()].
#' @param newton maximum number of Newton steps after nlminb.
#' @param newton_tol Newton steps are taken only while the largest gradient exceeds this.
#' @param se compute standard errors ([RTMB::sdreport()]).
#' @param silent passed to [RTMB::MakeADFun()].
#' @return an object of class `flacc_fit`.
#' @export
fit_flacc <- function(data, settings = flacc_settings(), sel_fixed = NULL, start = NULL, map = NULL,
                      control = list(iter.max = 3000, eval.max = 6000), newton = 1, newton_tol = 1e-3,
                      se = TRUE, silent = TRUE) {
  t0 <- Sys.time()
  # atomic matrix products (numeric matrix %*% AD vector); RTMB's default fails for them
  RTMB::TapeConfig(atomic = "enable")
  settings <- do.call(flacc_settings, settings)
  s <- flacc_setup(data, settings)
  par <- utils::modifyList(flacc_start(data, settings), start %||% list())
  map <- map %||% list()
  map$rdev <- factor(c(NA, seq_len(s$ny - 1)))
  if (settings$init == "unfished") map$log_Finit <- factor(NA)
  if (settings$obs_model == "mn") map$log_dm <- factor(rep(NA, length(par$log_dm)))
  for (gp in c("linf", "k", "t0", "cvl")) {
    nm <- if (gp == "t0") "t0" else paste0("log_", gp)
    if (!gp %in% settings$est_growth) map[[nm]] <- factor(rep(NA, s$ns))
  }
  if (s$nv > 0) {
    est <- rep_len(settings$sdi.est, s$nv)
    map$log_sdi <- factor(ifelse(est, seq_len(s$nv), NA))
  }
  fixF <- data$C <= 0
  if (any(fixF)) { par$log_F[fixF] <- -20; mF <- seq_along(par$log_F); mF[fixF] <- NA; map$log_F <- factor(mF) }
  if (!is.null(sel_fixed)) {
    mS <- if (is.null(map$Sm)) seq_along(par$Sm) else as.integer(map$Sm)
    for (g in names(sel_fixed)) {
      j <- match(g, data$gears); idx <- s$sel_start[j] + seq_len(s$sel_n[j])
      cur <- sel_unpack(data$sel_fun[[j]], par$Sm[idx], s$Linf)
      new <- utils::modifyList(cur, as.list(sel_fixed[[g]]))
      par$Sm[idx] <- sel_pack(data$sel_fun[[j]], new, s$Linf)
      fx <- names(cur) %in% names(sel_fixed[[g]])
      if (data$sel_fun[[j]] == "logistic") fx[2] <- "SL95" %in% names(sel_fixed[[g]])
      mS[idx[fx]] <- NA
    }
    map$Sm <- factor(mS)
  }
  # one tape; starting log q at its conditional estimate given the other start values
  obj <- RTMB::MakeADFun(flacc_objective(data, settings, s), par, map = map, silent = silent)
  p0 <- obj$par
  if (s$nq > 0) {
    r0 <- obj$report(obj$env$last.par)
    iq <- which(names(p0) == "log_q")
    for (k in seq_len(s$nq)) {
      ii <- which(s$sets.q == k)
      d <- unlist(lapply(ii, function(i) { ok <- !is.na(s$idx[[i]]$obs); log(s$idx[[i]]$obs[ok]) - r0$Ilog[[i]][ok] }))
      if (length(iq) >= k) p0[iq[k]] <- p0[iq[k]] + mean(d)
    }
  }
  t1 <- Sys.time()
  opt <- stats::nlminb(p0, obj$fn, obj$gr, control = control)
  # Newton steps only while the gradient is above newton_tol; the last Hessian is reused by sdreport
  H <- NULL
  for (i in seq_len(newton)) {
    g <- as.numeric(obj$gr(opt$par))
    if (max(abs(g)) < newton_tol) break
    H <- stats::optimHess(opt$par, obj$fn, obj$gr)
    step <- tryCatch(solve(H, g), error = function(e) NULL)
    if (is.null(step)) break
    p1 <- opt$par - step; f1 <- obj$fn(p1)
    if (is.finite(f1) && f1 <= opt$objective + 1e-8) { opt$par <- p1; opt$objective <- f1 } else break
  }
  t_opt <- as.numeric(difftime(Sys.time(), t1, units = "secs"))
  obj$fn(opt$par)
  rep <- obj$report(opt$par)
  sd <- if (se) tryCatch(RTMB::sdreport(obj, opt$par, hessian.fixed = H), error = function(e) NULL) else NULL
  fit <- structure(list(data = data, settings = settings, setup = s, obj = obj, opt = opt, report = rep,
                        sdrep = sd, maxgrad = max(abs(obj$gr(opt$par))),
                        time = c(total = as.numeric(difftime(Sys.time(), t0, units = "secs")), optim = t_opt)),
                   class = "flacc_fit")
  fit$prbrp <- tryCatch(flacc_prbrp(fit), error = function(e) NULL)
  fit$refpts <- tryCatch(flacc_refpts(fit), error = function(e) NULL)
  if (requireNamespace("FLCore", quietly = TRUE)) fit$flr <- tryCatch(flacc_flr(fit), error = function(e) {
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
  if (!is.null(x$refpts)) cat(" | SSB/SSBmsy:", round(r$SSB[ny] / x$refpts[["SSBmsy"]], 3),
                              " | F/Fmsy:", round(r$Ftot[ny] / x$refpts[["Fmsy"]], 3))
  cat("\n"); invisible(x)
}
