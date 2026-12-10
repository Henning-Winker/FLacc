# The FLacc model in RTMB (stage 1: one sex, growth fixed, catch conditioning with estimated F).
#
# State N[y, (a, g)]: year, age 0:tmax (plus group), growth-type group; vectors over (a, g) with
# ages fastest. Length at age by group and within-year time sits in precomputed matrices
# P_tau [(a, g), length] (growth fixed), so selectivity at age and catch at length are matrix
# products. Annual Z uses the year-mean selectivity at age over `znodes` (as FLOSS GTG OMs).
# Model structure adapted from SAMtool RCM.hpp (Blue Matter Science, GPL-3): age-structured catch
# conditioning with length selectivity mapped to age through length at age; translated to RTMB and
# extended with growth groups, within-year timing by data source, FLicc selectivity and JABBA3
# index observation models.

# precompute everything that does not depend on parameters
flacc_setup <- function(data, settings) {
  b <- data$biol
  gtg <- flacc_gtg(settings$ngtg, settings$maxsd, settings$CVL, settings$cv_res)
  zn <- flacc_timing("continuous", settings$znodes)
  na <- length(b$ages); ng <- gtg$n; nl <- length(data$LB); ny <- length(data$years)
  key <- function(t) sprintf("%.6f", t)
  taus <- unique(c(zn$tau, unlist(lapply(data$comps, function(x) x$timing$tau)),
                   unlist(lapply(data$indices, function(x) x$tau))))
  P <- stats::setNames(lapply(taus, function(t) pla_matrix(data$LB, b$ages, gtg, b$linf, b$k, b$t0, t)), key(taus))
  np <- sel_npar(data$sel_fun)
  pos <- function(a, g) (g - 1) * na + a
  src <- integer(na * ng); plus_pos <- age0 <- integer(ng)
  for (g in seq_len(ng)) {
    for (a in 2:na) src[pos(a, g)] <- pos(a - 1, g)
    src[pos(1, g)] <- pos(1, g)
    plus_pos[g] <- pos(na, g); age0[g] <- pos(1, g)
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
  # weight, catch weight and maturity by (a, g): from each group's length (gtg_bio) or at age
  if (isTRUE(b$gtg_bio)) {
    mu <- function(tau) unlist(lapply(seq_len(ng), function(g)
      pmax(b$linf * (1 + gtg$cv_between * gtg$z[g]) * (1 - exp(-b$k * (b$ages + tau - b$t0))), 0)))
    l0 <- mu(0); lm <- mu(0.5)
    wt_v <- b$a * l0^b$b; cwt_v <- b$a * lm^b$b
    mat_v <- 1 / (1 + exp(-log(19) * (l0 - b$L50) / (b$L95 - b$L50))); mat_v[(seq_len(ng) - 1) * na + 1] <- 0
  } else {
    wt_v <- rep(b$wt_a, ng); cwt_v <- rep(b$cwt_a, ng); mat_v <- rep(b$mat_a, ng)
  }
  list(na = na, ng = ng, nl = nl, ny = ny, nf = length(data$fleets), gtg = gtg, zn = zn, key = key,
       wt_v = wt_v, cwt_v = cwt_v, mat_v = mat_v, M_v = rep(b$M_a, ng),
       P = P, tP = lapply(P, t), sel_start = cumsum(c(0, np[-length(np)])), sel_n = np,
       src = src, plus_pos = plus_pos, age0 = age0, wg = gtg$w,
       rep_a = function(x) rep(x, ng), fleet_gear = match(data$fleets, data$gears),
       Linf = b$linf, sigR = settings$sigR %||% b$sigR, ni = ni, idx = idx,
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
  list(log_R0 = log(max(rowSums(data$C)) / 0.15 / bpr),
       log_F = matrix(log(0.2), s$ny, s$nf), rdev = rep(0, s$ny), Sm = Sm, log_Finit = log(0.1),
       log_dm = rep(log(50), length(data$gears)),
       log_q = rep(0, s$nq), log_sdi = rep(log(0.1), s$nv))
}

# equilibrium numbers per recruit by (a, g) for total mortality Z (vector over (a, g))
eq_npr <- function(Z, na, ng, wg) {
  "[<-" <- RTMB::ADoverload("[<-")
  n <- Z * 0
  for (g in seq_len(ng)) {
    r <- (g - 1) * na
    n[r + 1] <- wg[g]
    for (a in 2:na) n[r + a] <- n[r + a - 1] * exp(-Z[r + a - 1])
    n[r + na] <- n[r + na] / (1 - exp(-Z[r + na]))
  }
  n
}

flacc_objective <- function(data, settings, s) {
  b <- data$biol
  M_v <- s$M_v; wt_v <- s$wt_v; mat_v <- s$mat_v; cwt_v <- s$cwt_v
  ztau <- s$zn$tau; zw <- s$zn$w
  lam_l <- vapply(data$gears, function(g) settings$lambda.lfd[[g]] %||% 1, 1)
  lam_i <- vapply(names(data$indices), function(g) settings$lambda[[g]] %||% 1, 1)
  qpr <- if (is.null(settings$q)) NULL else matrix(settings$q, ncol = 3, byrow = !is.matrix(settings$q))
  function(par) {
    "[<-" <- RTMB::ADoverload("[<-"); "c" <- RTMB::ADoverload("c")
    RTMB::getAll(par)
    R0 <- exp(log_R0); h <- b$h; sigR <- s$sigR
    sel <- lapply(seq_along(data$gears), function(j)
      sel_packed(data$Lmid, data$sel_fun[[j]], Sm[s$sel_start[j] + seq_len(s$sel_n[j])], s$Linf))
    vz <- lapply(s$fleet_gear, function(j) {
      v <- 0
      for (k in seq_along(ztau)) v <- v + zw[k] * (s$P[[s$key(ztau[k])]] %*% sel[[j]])
      as.vector(v)
    })
    n0 <- eq_npr(M_v, s$na, s$ng, s$wg)
    spr0 <- sum(n0 * wt_v * mat_v); SSB0 <- R0 * spr0
    Z1 <- M_v
    if (settings$init == "F") Z1 <- M_v + exp(log_Finit) * vz[[1]]
    N <- R0 * eq_npr(Z1, s$na, s$ng, s$wg)
    ny <- s$ny; nf <- s$nf
    SSB <- R <- Ftot <- rep(0, ny) * R0
    Cpred <- matrix(0, ny, nf) * R0
    Nall <- Zall <- vector("list", ny)
    for (y in seq_len(ny)) {
      if (y > 1) {
        SSBy <- sum(N * wt_v * mat_v)
        Ry <- 4 * h * R0 * SSBy / (SSB0 * (1 - h) + SSBy * (5 * h - 1)) * exp(rdev[y] - 0.5 * sigR^2)
        N[s$age0] <- Ry * s$wg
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
    # length compositions at each source's within-year timing (FLicc obs_model)
    nll_l <- 0 * R0; Lpred <- list()
    for (j in seq_along(data$gears)) {
      cp <- data$comps[[j]]; tm <- cp$timing
      Lp <- matrix(0, ny, s$nl) * R0
      for (y in which(cp$ess > 0)) {
        e <- 0
        for (k in seq_along(tm$tau))
          e <- e + tm$w[k] * (s$tP[[s$key(tm$tau[k])]] %*% (Nall[[y]] * exp(-Zall[[y]] * tm$tau[k])))
        e <- as.vector(e) * sel[[j]]
        p <- e / sum(e) + 1e-12
        Lp[y, ] <- p
        o <- cp$obs[y, ] / sum(cp$obs[y, ]) * cp$ess[y]
        if (settings$obs_model == "mn") {
          nll_l <- nll_l - lam_l[j] * sum(o * log(p))
        } else {
          a0 <- if (settings$dm_theta == "linear") exp(log_dm[j]) * cp$ess[y] else exp(log_dm[j])
          nll_l <- nll_l - lam_l[j] * (lgamma(a0) - lgamma(cp$ess[y] + a0) + sum(lgamma(o + a0 * p) - lgamma(a0 * p)))
        }
      }
      Lpred[[j]] <- Lp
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
          v <- as.vector(s$P[[s$key(tau)]] %*% sel[[j]])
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
    if (!is.null(qpr)) for (k in seq_len(nrow(qpr))) if (qpr[k, 3] > 0)
      nll_i <- nll_i - RTMB::dnorm(log_q[k], log(qpr[k, 1]), qpr[k, 2], TRUE)
    nll_r <- -sum(RTMB::dnorm(rdev[-1], 0, sigR, TRUE))
    nll <- nll_c + nll_F + nll_l + nll_i + nll_r
    RTMB::REPORT(SSB); RTMB::REPORT(R); RTMB::REPORT(SSB0); RTMB::REPORT(R0); RTMB::REPORT(Cpred)
    RTMB::REPORT(Lpred); RTMB::REPORT(Ilog); RTMB::REPORT(q); RTMB::REPORT(sdi); RTMB::REPORT(sel)
    RTMB::REPORT(vz); RTMB::REPORT(Nall); RTMB::REPORT(Zall); RTMB::REPORT(spr0); RTMB::REPORT(Ftot)
    RTMB::REPORT(nll_c); RTMB::REPORT(nll_l); RTMB::REPORT(nll_i); RTMB::REPORT(nll_r); RTMB::REPORT(nll_F)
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
  cat("FLacc fit:", x$setup$ng, "growth group(s), obs_model", x$settings$obs_model, "| objective",
      round(x$opt$objective, 2), "| max gradient", signif(x$maxgrad, 2), "| convergence", x$opt$convergence, "\n")
  cat("time (s): total", round(x$time["total"], 2), ", optimisation", round(x$time["optim"], 2), "\n")
  cat("SSB/SSB0", y, ":", round(r$SSB[ny] / r$SSB0, 3))
  if (!is.null(x$refpts)) cat(" | SSB/SSBmsy:", round(r$SSB[ny] / x$refpts[["SSBmsy"]], 3),
                              " | F/Fmsy:", round(r$Ftot[ny] / x$refpts[["Fmsy"]], 3))
  cat("\n"); invisible(x)
}
