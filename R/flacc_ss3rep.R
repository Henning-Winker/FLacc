# A FLacc fit as an r4ss::SS_output()-like list, so that ss3diags2 (github.com/henning-winker/ss3diags2) diagnostics
# and plots run on FLacc fits unchanged: index and composition fits and residuals, runs and OSA tests, Francis weights,
# selectivity, stock trajectories, recruitment deviations, retrospective (FLStocks), hindcast cross-validation (with the
# peeled observations as SS3 'ghost' data) and MVLN draws (derived quantities and their covariance).

# fleet table: fishing fleets first, then survey gears and indices that are not fleets
flacc_fleet_table <- function(d) {
  nm <- unique(c(d$fleets, d$gears, names(d$indices)))
  data.frame(id = seq_along(nm), name = nm, type = ifelse(nm %in% d$fleets, 1L, 3L), stringsAsFactors = FALSE)
}

#' A FLacc fit as an SS3 report for ss3diags2
#'
#' Builds the parts of an `r4ss::SS_output()` list that ss3diags2 reads: fleet names and types,
#' model years, sexes, `cpue` (observed and expected index, SE, use flag, likelihood), `lendbase`
#' (observed and expected length proportions by fleet, year and sex, with the sample sizes),
#' `agedbase` and `condbase` (age compositions and conditional age at length), `catch`,
#' `timeseries` (SSB, total biomass, recruitment, catch and F by fleet), `derived_quants`
#' (SSB, recruitment, F, SSB/SSB0 by year and the reference points, with standard deviations from
#' the `sdreport`), `CoVar` (covariances of those, for `ss3mvln()`), `sizeselex`, `endgrowth`,
#' `parameters` and the recruitment deviations. Observations in `peel_years` are marked as
#' excluded (cpue `Use = -1`, compositions in `ghostlendbase`), as SS3 does for the peeled years of
#' a retrospective run, so `ss3_hindcast()` can score their predictions.
#'
#' @param fit a `flacc_fit`.
#' @param peel_years years whose observations were excluded from the fit (set by [flacc_retro()]).
#' @return a list with the fields above (class `flacc_ss3rep`).
#' @export
flacc2ss3rep_annual <- function(fit, peel_years = fit$peel_years) {
  d <- fit$data_obs %||% fit$data; r <- fit$report; s <- fit$setup; b <- d$biol; yrs <- d$years; ny <- length(yrs)
  ft <- flacc_fleet_table(d); fid <- function(n) ft$id[match(n, ft$name)]
  ns <- s$ns %||% 1; peeled <- function(y) !is.null(peel_years) & y %in% peel_years
  Fm <- fleet_F(fit)
  # indices
  cpue <- do.call(rbind, lapply(seq_along(d$indices), function(i) {
    ix <- d$indices[[i]]; ok <- which(!is.na(ix$obs))
    if (!length(ok)) return(NULL)
    st <- fit$settings; se_in <- s$idx[[i]]$se_use[ok] + (s$va_index[i] %||% 0)
    est <- isTRUE(st$sdi.est) || (length(st$sdi.est) > 1 && st$sdi.est[s$sets.var[i]])
    se <- if (est && length(r$sdi)) sqrt(se_in^2 + r$sdi[s$sets.var[i]]^2) else se_in
    ex <- exp(r$Ilog[[i]][ok]); dev <- log(ix$obs[ok]) - log(ex)
    data.frame(Fleet = fid(names(d$indices)[i]), Fleet_name = names(d$indices)[i], Area = 1, Yr = yrs[ok], Seas = 1, Subseas = 1,
               Month = 1 + 12 * (ix$tau %||% 0.5), Time = yrs[ok] + (ix$tau %||% 0.5), Obs = ix$obs[ok], Exp = ex,
               Calc_Q = r$q[s$sets.q[i]] %||% NA, SE = se, SE_input = se_in, Dev = dev, Like = 0.5 * (dev / se)^2 + log(se),
               Use = ifelse(peeled(yrs[ok]), -1, 1))
  }))
  # length compositions: one row per fleet x year x sex x bin
  comp_rows <- function(j) {
    cp <- d$comps[[j]]; out <- list()
    for (y in which(cp$n > 0)) {
      add <- function(o, e, sex, sexes, nsamp) {
        if (sum(o) <= 0) return(NULL)
        data.frame(Yr = yrs[y], Month = 7, Seas = 1, Subseas = 1, Time = yrs[y] + 0.5, Fleet = fid(cp$gear), Area = 1, Repl. = 1,
                   Sexes = sexes, Kind = "LEN", Part = 0, Ageerr = 0, Sex = sex, Lbin_lo = -1, Lbin_hi = -1, Bin = d$LB,
                   Obs = unname(as.numeric(o)), Exp = unname(as.numeric(e)), Pearson = unname(as.numeric((o - e) / sqrt(pmax(e * (1 - e), 1e-12) / nsamp))), Nsamp_adj = unname(nsamp), Nsamp_in = unname(nsamp),
                   effN = NA_real_, Like = 0, SuprPer = "No", Used = "yes")
      }
      if (ns == 1 || !cp$sexed) {
        o <- cp$obs[y, ] / sum(cp$obs[y, ]); e <- r$Lpred[[j]][y, ]
        out[[length(out) + 1]] <- add(o, e, 1, 0, cp$ess[y])
      } else {
        if (cp$ess_u[y] > 0) out[[length(out) + 1]] <- add(cp$obsU[y, ] / sum(cp$obsU[y, ]), r$Lpred[[j]][y, ], 1, 0, cp$ess_u[y])
        if (cp$ess_s[y] > 0) {
          tot <- sum(cp$obsF[y, ] + cp$obsM[y, ]); eF <- r$LpredF[[j]][y, ]; eM <- r$LpredM[[j]][y, ]
          out[[length(out) + 1]] <- add(cp$obsF[y, ] / tot, eF, 1, 3, cp$ess_s[y])
          out[[length(out) + 1]] <- add(cp$obsM[y, ] / tot, eM, 2, 3, cp$ess_s[y])
        }
      }
    }
    do.call(rbind, out)
  }
  ld <- do.call(rbind, lapply(seq_along(d$comps), comp_rows))
  ghost <- if (!is.null(ld) && length(peel_years)) ld[ld$Yr %in% peel_years, ] else if (!is.null(ld)) ld[0, ] else data.frame()
  if (nrow(ghost)) ghost$Fleet <- -ghost$Fleet
  if (!is.null(ld)) ld <- ld[!(ld$Yr %in% peel_years), ]
  # conditional age at length (ALK) and age compositions
  abins <- d$age_bins %||% b$ages
  cond <- do.call(rbind, lapply(seq_along(s$alk), function(k) {
    al <- s$alk[[k]]; E <- r$Ealk[[k]]; if (is.null(E)) return(NULL)
    do.call(rbind, lapply(seq_along(al$lc), function(c) {
      o <- al$N[, c]; if (sum(o) <= 0) return(NULL); e <- E[, c] / sum(E[, c])
      data.frame(Yr = yrs[al$y], Month = 7, Seas = 1, Fleet = fid(al$gear), Area = 1, Sexes = if (al$sex == "U") 0 else 3, Kind = "AGE",
                 Part = 0, Ageerr = 1, Sex = if (al$sex == "M") 2 else 1, Lbin_lo = d$LB[al$lc[c]], Lbin_hi = d$LB[al$lc[c]], Bin = abins,
                 Obs = o / sum(o), Exp = e, Nsamp_adj = sum(o), Nsamp_in = sum(o), Like = 0, Used = "yes")
    }))
  }))
  aged <- do.call(rbind, lapply(seq_along(d$caas), function(k) {
    ca <- d$caas[[k]]; ea <- r$Ecaa[[k]]; if (is.null(ea)) return(NULL)
    do.call(rbind, lapply(intersect(c("U", "F", "M"), names(ea)), function(code) {
      o <- ca$obs[, code]; if (sum(o) <= 0) return(NULL); e <- ea[[code]] / sum(ea[[code]])
      mo <- if (identical(ca$timing$type, "point")) 1 + 12 * ca$timing$tau else 7
      data.frame(Yr = yrs[ca$y], Month = mo, Seas = 1, Fleet = fid(ca$gear), Area = 1, Sexes = if (code == "U") 0 else code, Kind = "AGE",
                 Part = 0, Ageerr = 1, Sex = if (code == "M") 2 else 1, Lbin_lo = -1, Lbin_hi = -1, Bin = abins,
                 Obs = o / sum(o), Exp = e, Pearson = (o / sum(o) - e) / sqrt(pmax(e * (1 - e), 1e-12) / ca$ess),
                 Nsamp_adj = ca$ess, Nsamp_in = ca$ess, Like = 0, Used = "yes",
                 ghost = isTRUE(ca$ghost) || peeled(yrs[ca$y]))
    }))
  }))
  # ghost age compositions (peeled years): SS3 ghostagedbase, negative fleet
  ghost_aged <- if (!is.null(aged) && any(aged$ghost)) { g <- aged[aged$ghost, ]; g$Fleet <- -g$Fleet; g$ghost <- NULL; g } else data.frame()
  if (!is.null(aged)) { aged <- aged[!aged$ghost, ]; aged$ghost <- NULL }
  # catch, time series
  catch <- do.call(rbind, lapply(seq_along(d$fleets), function(f)
    data.frame(Fleet = fid(d$fleets[f]), Fleet_Name = d$fleets[f], Area = 1, Yr = yrs, Seas = 1, Time = yrs + 0.5,
               Obs = d$C[, f], Exp = r$Cpred[, f], se = flacc_catch_sd_y(fit$settings$catch.sd, d$fleets, ny)[, f], F = Fm[, f], Like = 0,
               ret_bio = r$Cpred[, f], dead_bio = r$Cpred[, f])))
  wt <- r$wt_v %||% s$wt_v
  ts <- data.frame(Area = 1, Yr = c(yrs[1] - 2, yrs[1] - 1, yrs), Era = c("VIRG", "INIT", rep("TIME", ny)), Seas = 1,
                   Bio_all = c(NA, NA, vapply(seq_len(ny), function(y) sum(r$Nall[[y]] * (if (!is.null(r$wt_y)) r$wt_y[y, ] else wt)), 0)), SpawnBio = c(r$SSB0, r$SSB[1], r$SSB),
                   Recruit_0 = c(r$R0, r$R[1], r$R))
  ts$Bio_all[1:2] <- r$SSB0 / max(r$SSB0, 1e-30) * ts$Bio_all[3]
  ra <- row_ages(fit); a1 <- ra >= 1
  ts$Bio_smry <- c(NA, NA, vapply(r$Nall, function(n) sum((n * wt)[a1]), 0)); ts$Bio_smry[1:2] <- ts$Bio_smry[3]
  # catch and M at age by fleet, year and sex (summed over growth groups), as SS3 catage / M_at_age
  sexrow <- rep(seq_len(ns), each = length(ra) / ns); ages <- b$ages
  catage <- do.call(rbind, lapply(seq_along(d$fleets), function(f) do.call(rbind, lapply(seq_len(ny), function(y) {
    n <- r$Nall[[y]]; z <- r$Zall[[y]]; cn <- vz_at(r, f, y) * Fm[y, f] / z * (1 - exp(-z)) * n
    do.call(rbind, lapply(seq_len(ns), function(sx) {
      v <- vapply(ages, function(a) sum(cn[ra == a & sexrow == sx]), 0)
      data.frame(Area = 1, Fleet = fid(d$fleets[f]), Sex = sx, Type = "dead", Yr = yrs[y], Seas = 1, Era = "TIME",
                 t(stats::setNames(v, ages)), check.names = FALSE)
    }))
  }))))
  M_at_age <- do.call(rbind, lapply(seq_len(ns), function(sx) {
    v <- vapply(ages, function(a) mean(s$M_v[ra == a & sexrow == sx]), 0)
    data.frame(Bio_Pattern = 1, Sex = sx, Yr = yrs, matrix(v, ny, length(ages), byrow = TRUE, dimnames = list(NULL, ages)), check.names = FALSE)
  }))
  for (f in seq_along(d$fleets)) {
    ts[[paste0("dead(B):_", fid(d$fleets[f]))]] <- c(0, 0, r$Cpred[, f])
    ts[[paste0("obs_cat:_", fid(d$fleets[f]))]] <- c(0, 0, d$C[, f])
    ts[[paste0("F:_", fid(d$fleets[f]))]] <- c(0, 0, Fm[, f])
  }
  # derived quantities with standard deviations (delta method from the log-scale sdreport) and covariances
  fb <- flacc_fbar(fit); rp <- fit$refpts
  dq <- data.frame(Label = c("SSB_Virgin", paste0("SSB_", yrs), paste0("Recr_", yrs), paste0("F_", yrs), paste0("Bratio_", yrs)),
                   Value = c(r$SSB0, r$SSB, r$R, fb$Fbar, r$SSB / r$SSB0), StdDev = NA_real_, stringsAsFactors = FALSE)
  cov_tab <- NULL
  if (!is.null(fit$sdrep)) {
    loadNamespace("RTMB")    # registers summary.sdreport: a saved fit read in a new session would fall back to summary.default
    sm <- summary(fit$sdrep, "report"); nm <- rownames(sm)
    pick <- function(lab) which(nm == lab)
    iS <- pick("log_SSB"); iR <- pick("log_R"); iD <- pick("log_dep"); iF <- pick("log_F")
    sdv <- function(i, v) if (length(i) == length(v)) v * sm[i, 2] else NA
    dq$StdDev[match(paste0("SSB_", yrs), dq$Label)] <- sdv(iS, r$SSB)
    dq$StdDev[match(paste0("Recr_", yrs), dq$Label)] <- sdv(iR, r$R)
    dq$StdDev[match(paste0("Bratio_", yrs), dq$Label)] <- sdv(iD, r$SSB / r$SSB0)
    dq$StdDev[match(paste0("F_", yrs), dq$Label)] <- sdv(iF, fb$Fbar)        # CV of apical F applied to Fbar
    V <- fit$sdrep$cov
    if (!is.null(V) && length(iS) == ny && length(iF) == ny) {
      lab <- c(paste0("SSB_", yrs), paste0("F_", yrs), paste0("Bratio_", yrs)); ii <- c(iS, iF, iD)
      Vi <- V[ii, ii]; sdi <- sqrt(pmax(diag(Vi), 0)); sdi[!is.finite(sdi) | sdi == 0] <- NA  # zero variance: no correlation
      C <- Vi / outer(sdi, sdi); k <- which(upper.tri(C), arr.ind = TRUE)
      cov_tab <- data.frame(label.i = lab[k[, 1]], label.j = lab[k[, 2]], corr = C[k], stringsAsFactors = FALSE)
    }
  }
  # reference points in SS3 labels (F in Fbar units; Btgt = 40% SSB0 at F_SB40, SPR target = spr_ref)
  if (!is.null(rp)) {
    tb <- attr(rp, "table"); fbu <- function(q) { v <- tb$Fbar[tb$quantity == q]; if (length(v)) v else NA_real_ }
    pbs <- flacc_prbrp(fit, Fseq = c(0, rp[["Fspr"]]))
    sspr <- eq_recruit(pbs$SBPR[2], fit$settings$sr %||% "bevholt", r$R0, r$SSB0, rp[["h"]], r$bp %||% NA, fit$settings$hs.gamma %||% 0.1, fit$settings$sr.zfrac, fit$settings$sr.beta, list(c = fit$settings$sr.c, gamma = fit$settings$sr.gamma)) * pbs$SBPR[2]
    dq <- rbind(dq, data.frame(Label = c("SSB_unfished", "Recr_unfished", "Recr_Virgin", "SSB_MSY", "Dead_Catch_MSY", "annF_MSY", "SPR_MSY",
                                         "SSB_Btgt", "annF_Btgt", "SSB_SPR", "annF_SPR"),
                               Value = c(r$SSB0, r$R0, r$R0, rp[["SSBmsy"]], rp[["MSY"]], fbu("Fmsy"), rp[["SPRmsy"]],
                                         0.4 * r$SSB0, fbu("F_SB40"), sspr, fbu("Fspr")), StdDev = NA_real_))
  }
  rownames(dq) <- dq$Label
  # selectivity at length (end year), growth and biology at age, parameters, recruitment deviations
  lmid <- d$Lmid
  sel_age <- s$sel_age %||% rep(FALSE, length(d$gears))
  sizeselex <- do.call(rbind, lapply(which(!sel_age), function(j) {
    yy <- if (!is.null(r$sel_y) && length(r$sel_y) >= j && !is.null(r$sel_y[[j]])) seq_len(ny) else c(1, ny)
    do.call(rbind, lapply(rev(yy), function(y) {
      m <- matrix(as.numeric(sel_at(r, j, y)), 1, dimnames = list(NULL, format(lmid, trim = TRUE)))
      data.frame(Factor = "Lsel", Fleet = fid(d$gears[j]), Yr = yrs[y], Sex = 1, Label = paste0(yrs[y], "_", fid(d$gears[j]), "_Lsel"), m, check.names = FALSE)
    }))
  }))
  # selectivity at age (SS3 ageselex, factors Asel and Asel2): directly for gears with selectivity at age; for
  # gears at length, the mean vulnerability at age (rows of that age, mid-year length keys)
  rix <- s$row_age; key5 <- s$key(0.5); P5 <- (r$PL %||% s$P)[[key5]]
  asel_of <- function(j, y) {
    if (sel_age[j]) return(as.numeric(sel_at(r, j, y)))
    v <- as.numeric(P5 %*% sel_at(r, j, y)); as.numeric(tapply(v, rix, mean))
  }
  ageselex <- do.call(rbind, lapply(seq_along(d$gears), function(j) {
    yy <- if (!is.null(r$sel_y) && length(r$sel_y) >= j && !is.null(r$sel_y[[j]])) seq_len(ny) else c(1, ny)
    do.call(rbind, lapply(rev(yy), function(y) {
      m <- matrix(asel_of(j, y), 1, dimnames = list(NULL, as.character(b$ages)))
      rbind(data.frame(Factor = "Asel", Fleet = fid(d$gears[j]), Yr = yrs[y], Seas = 1, Sex = 1, Morph = 1,
                       Label = paste0(yrs[y], "_", fid(d$gears[j]), "Asel"), m, check.names = FALSE),
            data.frame(Factor = "Asel2", Fleet = fid(d$gears[j]), Yr = yrs[y], Seas = 1, Sex = 1, Morph = 1,
                       Label = paste0(yrs[y], "_", fid(d$gears[j]), "Asel2"), m, check.names = FALSE))
    }))
  }))
  # empirical weight at age (SS3 wtatage: fleet 0 stock, -2 spawning output, 1.. fleets)
  wtatage <- NULL
  if (!is.null(d$wtatage)) {
    wrow <- function(m, fl) data.frame(year = yrs, seas = 1, sex = 1, bio_pattern = 1, birthseas = 1, fleet = fl, m, check.names = FALSE)
    wtatage <- rbind(wrow(d$wtatage$spawn, -2), wrow(d$wtatage$stock, 0),
                     do.call(rbind, lapply(d$fleets, function(f) wrow(d$wtatage$catch[[f]], fid(f)))))
  }
  sexes <- if (ns == 2) 1:2 else 1
  # growth by sex as fitted (estimated or input), CV young / old
  grw <- function(sx) {
    g0 <- fit$setup$growth0[[sx]]; rv <- function(nm, d) { v <- r[[nm]]; if (length(v) >= sx) as.numeric(v[sx]) else d }
    G <- list(linf = rv("linf", g0[["linf"]]), k = rv("k", g0[["k"]]), t0 = rv("t0", g0[["t0"]]), cv1 = rv("cvl", g0[["cv"]]),
         cv2 = rv("cvl2", if ("cv2" %in% names(g0)) g0[["cv2"]] else g0[["cv"]]))
    # two-phase (k_change) and Richards/Schnute shape as fitted; von Bertalanffy otherwise
    G$k2 <- if (!is.null(r$k2) && length(r$k2) >= sx) as.numeric(r$k2[sx]) else NULL
    G$a2 <- if (!is.null(r$a2) && length(r$a2) >= sx) as.numeric(r$a2[sx]) else Inf
    G$linf2 <- if (!is.null(r$linf2) && length(r$linf2) >= sx) as.numeric(r$linf2[sx]) else G$linf
    G$p <- if (isTRUE(s$use_rp) && length(r$rp_rep) >= sx) as.numeric(r$rp_rep[sx]) else NULL
    G$ps <- if (!is.null(G$p)) sign(as.numeric(r$rp_rep[sx])) else 1
    G$L <- function(a) as.numeric(vb_mu(a, G$linf, G$k, G$t0, G$k2, G$a2, G$linf2, G$p, G$ps))
    G
  }
  endgrowth <- do.call(rbind, lapply(sexes, function(sx) {
    bs <- if (ns == 2) b$bs[[sx]] else b; G <- grw(sx)
    wbm <- if (!is.null(r$wt_y)) {          # benchmark weights of the fit (mean over bio.years), by age
      k <- s$row_sex == sx; mm <- function(v) as.numeric(tapply(as.numeric(v)[k], rix[k], mean))
      list(wt = mm(r$wt_v), cwt = mm(r$cwt_v), mat = mm(r$mat_v))
    } else list(wt = bs$wt_a, cwt = bs$cwt_a %||% bs$wt_a, mat = bs$mat_a)
    La <- G$L(b$ages + 0.5); Lb <- G$L(b$ages)
    cvb <- cv_at_age(b$ages, G$linf, G$k, G$t0, G$cv1, G$cv2, fit$setup$cvp, G$k2, G$a2, G$linf2, G$p, G$ps)
    cvm <- cv_at_age(b$ages + 0.5, G$linf, G$k, G$t0, G$cv1, G$cv2, fit$setup$cvp, G$k2, G$a2, G$linf2, G$p, G$ps)
    data.frame(Seas = 1, Morph = sx, Sex = sx, int_Age = b$ages, Real_Age = b$ages + 0.5, Age_Beg = b$ages, Age_Mid = b$ages + 0.5,
               M = bs$M_a %||% rep(b$M %||% NA, length(b$ages)), Len_Beg = Lb, Len_Mid = La,
               SD_Beg = Lb * cvb, SD_Mid = La * cvm,
               Wt_Beg = wbm$wt, Wt_Mid = wbm$cwt, Len_Mat = 1, Age_Mat = wbm$mat, `Mat*Fecund` = wbm$mat * wbm$wt,
               check.names = FALSE)
  }))
  pl <- fit$par %||% fit$obj$env$parList(fit$obj$env$last.par.best); sdp <- if (!is.null(fit$sdrep)) summary(fit$sdrep, "fixed") else NULL
  est <- fit$opt$par
  pars <- data.frame(Label = make.unique(names(est)), Value = as.numeric(est),
                     Parm_StDev = if (!is.null(sdp) && nrow(sdp) == length(est)) sdp[, 2] else NA_real_, Phase = 1,
                     Min = -Inf, Max = Inf, stringsAsFactors = FALSE)
  rd <- pl$rdev; on <- s$rec_on
  rd_sd <- pars$Parm_StDev[grepl("^rdev", pars$Label)]; if (length(rd_sd) != sum(on)) rd_sd <- rep(NA_real_, sum(on))
  pars <- rbind(pars[!grepl("^rdev", pars$Label), ],
                data.frame(Label = c("SR_LN(R0)", if (identical(fit$settings$sr, "hockey")) "SR_hockey_bp" else "SR_BH_steep", "SR_sigmaR"),
                           Value = c(log(r$R0), if (identical(fit$settings$sr, "hockey")) r$bp else r$h, r$sigR), Parm_StDev = NA_real_,
                           Phase = c(1, if (isTRUE(fit$settings$est_h)) 1 else -1, if (isTRUE(fit$settings$est_sigR)) 1 else -1), Min = -Inf, Max = Inf),
                data.frame(Label = paste0("Main_RecrDev_", yrs[on]), Value = rd[on], Parm_StDev = rd_sd, Phase = 1, Min = -10, Max = 10))
  rownames(pars) <- pars$Label
  recruitpars <- pars[grepl("RecrDev", pars$Label), ]
  recruitpars$type <- sub("_[0-9]+$", "", recruitpars$Label); recruitpars$Yr <- as.numeric(sub(".*_", "", recruitpars$Label))
  rp_btarg <- 0.4
  # exploitation (Fbar and apical F by fleet), equilibrium yield curve, growth parameters, recruitment
  exploitation <- data.frame(Yr = yrs, Seas = 1, Seas_dur = 1, annual_F = fb$Fbar, check.names = FALSE)
  for (f in seq_along(d$fleets)) exploitation[[d$fleets[f]]] <- Fm[, f]
  equil <- NULL
  if (!is.null(rp)) {
    pb <- flacc_prbrp(fit, Fseq = seq(0, max(3 * rp[["Fmsy"]], rp[["Fcrash"]] %||% 0, na.rm = TRUE), length.out = 201))
    Req <- eq_recruit(pb$SBPR, fit$settings$sr %||% "bevholt", r$R0, r$SSB0, rp[["h"]], r$bp %||% NA, fit$settings$hs.gamma %||% 0.1, fit$settings$sr.zfrac, fit$settings$sr.beta, list(c = fit$settings$sr.c, gamma = fit$settings$sr.gamma))
    ratio <- fbu("Fmsy") / rp[["Fmsy"]]
    equil <- data.frame(SPRloop = 0, Iter = seq_along(pb$Fseq), F_report = pb$Fseq * ratio, F_std = pb$Fseq * ratio,
                        SPR = pb$SBPR / pb$spr0, SSB = Req * pb$SBPR, Tot_Catch = Req * pb$YPR, Recruits = Req)
  }
  gp <- do.call(rbind, lapply(sexes, function(sx) {
    bs <- if (ns == 2) b$bs[[sx]] else b; G <- grw(sx); A <- fit$setup$cvp$A %||% c(0, max(b$ages))
    data.frame(Count = 1, Yr = yrs[ny], Sex = sx, Platoon = 1, A1 = A[1], A2 = A[2], L_a_A1 = G$L(A[1]),
               L_a_A2 = G$L(A[2]), K = G$k, A_a_L0 = G$t0, Linf = G$linf,
               CVmin = G$cv1, CVmax = G$cv2,
               natM_amin = NA, natM_max = NA, M_age0 = NA, M_nages = NA, WtLen1 = bs$a %||% NA, WtLen2 = bs$b %||% NA,
               Mat1 = bs$L50 %||% NA, Mat2 = if (!is.null(bs$L50) && !is.null(bs$L95)) -log(19) / (bs$L95 - bs$L50) else NA)
  }))
  ssb_lag <- c(r$SSB0, r$SSB[-ny])
  recruit <- data.frame(Yr = yrs, SpawnBio = ssb_lag, exp_recr = NA_real_, with_regime = NA_real_, bias_adjusted = NA_real_,
                        pred_recr = r$R, dev = ifelse(s$rec_on, pl$rdev, NA), biasadjuster = s$badj, era = ifelse(s$rec_on, "Main", "Fixed"))
  recruit$exp_recr <- r$R / exp(ifelse(s$rec_on, pl$rdev - 0.5 * s$badj * r$sigR^2, 0))
  recruit$bias_adjusted <- recruit$exp_recr * exp(-0.5 * s$badj * r$sigR^2); recruit$with_regime <- recruit$exp_recr
  structure(list(
    FleetNames = ft$name, fleet_ID = ft$id, fleet_type = ft$type, IsFishFleet = ft$type == 1, nfleets = nrow(ft),
    nfishfleets = sum(ft$type == 1), nsexes = ns, nseasons = 1, seasdurations = 1, nareas = 1, startyr = yrs[1], endyr = yrs[ny],
    Retro_year = if (length(peel_years)) min(peel_years) - 1 else yrs[ny], accuage = max(b$ages), agebins = abins, lbins = d$LB,
    lbinspop = d$LB, SpawnOutputUnits = "biomass", btarg = rp_btarg, sprtarg = (fit$settings$spr_ref %||% 40) / 100,
    F_report_basis = "_abs_F;_with_F=Fbar", F_std_basis = "_abs_F", Bratio_label = "B/B_0", SBzero = r$SSB0,
    exploitation = exploitation, equil_yield = equil, Growth_Parameters = gp, recruit = recruit, catage = catage, M_at_age = M_at_age,
    cpue = cpue, lendbase = ld %||% data.frame(), ghostlendbase = ghost, agedbase = aged %||% data.frame(),
    condbase = cond %||% data.frame(), sizedbase = data.frame(), ghostagedbase = ghost_aged, ghostcondbase = data.frame(),
    catch = catch, timeseries = ts, derived_quants = dq, CoVar = cov_tab, sizeselex = sizeselex %||% data.frame(), endgrowth = endgrowth,
    ageselex = ageselex, wtatage = wtatage, wtatage_switch = !is.null(wtatage), Empirical_wt_at_age = as.numeric(!is.null(wtatage)),
    parameters = pars, recruitpars = recruitpars, sigma_R_in = r$sigR, SRRtype = if (identical(fit$settings$sr, "hockey")) 8 else 3,
    Length_comp_error_controls = data.frame(Fleet = ft$id, CompError = if (identical(fit$settings$obs_model, "dm")) 1 else 0),
    flacc_refpts = rp, flacc_fbar = fb),
    class = c("flacc_ss3rep", "list"))
}

#' A FLacc fit, or a retrospective, as SS3 report(s) for ss3diags2
#'
#' As [flacc2ss3rep_annual()], with seasons, areas, linked gears and retention added where the model has them. Given
#' the result of [flacc_retro()], returns the list of reports of the peels that fitted (named by their last year),
#' ready for `ss3diags2::ss3_mohn()`, `ss3_retro()`, `ss3_hindcast()` and `ss3_scorecard()`.
#' @param fit a `flacc_fit`, or a `flacc_retro` (list of peels).
#' @param peel_years years whose observations were excluded from the fit (set by [flacc_retro()]).
#' @return a `flacc_ss3rep`, or a list of them for a retrospective.
#' @examples
#' \dontrun{
#' ro <- flacc_retro(fit, peels = 0:5)
#' rr <- flacc2ss3rep(ro)
#' ss3diags2::ss3_mohn(rr)
#' }
#' @export
flacc2ss3rep <- function(fit, peel_years = fit$peel_years) {
  if (inherits(fit, "flacc_retro")) {   # a retrospective: one report per peel that fitted, named by its end year
    ok <- vapply(fit, function(f) !is.null(f) && !is.null(f$report), TRUE)
    if (any(!ok)) message("flacc2ss3rep: ", sum(!ok), " of ", length(fit), " peels did not fit and are left out (",
                          paste(names(fit)[!ok], collapse = ", "), ")")
    return(lapply(fit[ok], flacc2ss3rep))
  }
  out <- flacc2ss3rep_annual(fit, peel_years)
  s <- fit$setup
  if ((s$nse %||% 1) > 1 || !is.null(s$area) || any(!is.na(s$comp_link %||% NA)) || !is.null(s$ret$f))
    out <- flacc_ss3rep_struct(fit, out, peel_years)
  out
}

# Seasons, areas, retention and linked sample gears in the SS3 report (internal): fleets are the fishing fleets and
# the survey gears (gears that only hold a fleet's samples are mapped back to that fleet, with season and partition);
# catch, discards, indices and compositions by season and area; time series by area and season; retention in
# sizeselex (Ret, Keep, Dead); F and catch at age by season.
flacc_ss3rep_struct <- function(fit, out, peel_years = NULL) {
  d <- fit$data_obs %||% fit$data; r <- fit$report; s <- fit$setup; b <- d$biol; yrs <- d$years; ny <- length(yrs)
  nse <- s$nse %||% 1; dur <- s$sdur %||% rep(1 / nse, nse); sst <- s$sstart %||% ((seq_len(nse) - 1) / nse)
  ns <- s$ns %||% 1; na <- s$area$n %||% 1
  link <- s$comp_link %||% rep(NA_integer_, length(d$gears))
  real <- d$gears[is.na(link)]
  nm <- unique(c(d$fleets, real, names(d$indices)[!(names(d$indices) %in% real)]))
  ft <- data.frame(id = seq_along(nm), name = nm, type = ifelse(nm %in% d$fleets, 1L, 3L), stringsAsFactors = FALSE)
  fid <- function(n) ft$id[match(n, ft$name)]
  garea <- function(g) { j <- match(g, d$gears); a <- if (is.na(j) || is.null(s$area)) NA else s$area$gear[j]; ifelse(is.na(a), 1L, a) }
  iarea <- function(i) { a <- if (is.null(s$area)) NA else s$area$index[i]; ifelse(is.na(a), 1L, a) }
  seas_of <- function(tau) if (nse == 1) 1L else as.integer(flacc_season_of(tau, sst))
  peeled <- function(y) !is.null(peel_years) & y %in% peel_years
  dm <- rep(1, length(d$fleets)); if (!is.null(s$ret$f)) dm[s$ret$f] <- s$ret$dmort
  Fq <- function(y, q, f) if (!is.null(r$Fse)) as.numeric(r$Fse[[y]][[q]])[f] else fleet_F(fit)[y, f]
  # fleets
  definitions <- data.frame(Fleet = ft$id, fleet_type = ft$type, timing = ifelse(ft$type == 1, -1, 1),
                            area = vapply(ft$name, function(g) if (g %in% names(d$indices) && !(g %in% d$gears)) iarea(match(g, names(d$indices))) else garea(g), 1L),
                            catch_units = 1, catch_mult = 0, survey_units = 1, survey_error = 0, Fleet_name = ft$name)
  # indices: season, month and area of their time
  cpue <- out$cpue
  if (!is.null(cpue) && nrow(cpue)) {
    ii <- match(cpue$Fleet_name, names(d$indices)); tau <- vapply(ii, function(i) d$indices[[i]]$tau %||% 0.5, 0)
    cpue$Fleet <- fid(cpue$Fleet_name); cpue$Area <- vapply(ii, iarea, 1L); cpue$Seas <- vapply(tau, seas_of, 1L)
    cpue$Month <- 1 + 12 * tau; cpue$Time <- cpue$Yr + tau
  }
  # length compositions: fleet, season, partition (0 whole, 1 discard, 2 retained), sex
  pcode <- c(total = 0L, discard = 1L, retained = 2L)
  comp_rows <- function(j0) {
    cp <- d$comps[[j0]]; jj <- if (is.na(link[j0])) j0 else link[j0]; g <- d$gears[jj]; isf <- g %in% d$fleets
    tau <- cp$timing$tau[1] %||% 0.5; q <- seas_of(tau)
    part <- if (!isf) 0L else if (!is.null(s$ret$f) && match(g, d$fleets) %in% s$ret$f) pcode[[s$comp_part[j0] %||% "retained"]] else 0L
    out <- list()
    for (y in which(cp$n > 0)) {
      add <- function(o, e, sex, sexes, nsamp) {
        if (sum(o) <= 0) return(NULL)
        data.frame(Yr = yrs[y], Month = 1 + 12 * tau, Seas = q, Subseas = 1, Time = yrs[y] + tau, Fleet = fid(g), Area = garea(g), Repl. = 1,
                   Sexes = sexes, Kind = "LEN", Part = part, Ageerr = 0, Sex = sex, Lbin_lo = -1, Lbin_hi = -1, Bin = d$LB,
                   Obs = unname(as.numeric(o)), Exp = unname(as.numeric(e)), Pearson = unname(as.numeric((o - e) / sqrt(pmax(e * (1 - e), 1e-12) / nsamp))), Nsamp_adj = unname(nsamp), Nsamp_in = unname(nsamp),
                   effN = NA_real_, Like = 0, SuprPer = "No", Used = "yes")
      }
      if (ns == 1 || !isTRUE(cp$sexed)) {
        out[[length(out) + 1]] <- add(cp$obs[y, ] / sum(cp$obs[y, ]), r$Lpred[[j0]][y, ], 1, 0, cp$ess[y])
      } else {
        if (cp$ess_u[y] > 0) out[[length(out) + 1]] <- add(cp$obsU[y, ] / sum(cp$obsU[y, ]), r$Lpred[[j0]][y, ], 1, 0, cp$ess_u[y])
        if (cp$ess_s[y] > 0) {
          tot <- sum(cp$obsF[y, ] + cp$obsM[y, ])
          out[[length(out) + 1]] <- add(cp$obsF[y, ] / tot, r$LpredF[[j0]][y, ], 1, 3, cp$ess_s[y])
          out[[length(out) + 1]] <- add(cp$obsM[y, ] / tot, r$LpredM[[j0]][y, ], 2, 3, cp$ess_s[y])
        }
      }
    }
    do.call(rbind, out)
  }
  ld <- do.call(rbind, lapply(seq_along(d$comps), comp_rows))
  ghost <- if (!is.null(ld) && length(peel_years)) ld[ld$Yr %in% peel_years, ] else if (!is.null(ld)) ld[0, ] else data.frame()
  if (nrow(ghost)) ghost$Fleet <- -ghost$Fleet
  if (!is.null(ld)) ld <- ld[!(ld$Yr %in% peel_years), ]
  # catch (retained; dead = retained + discards x discard mortality) and discards by season
  Cp <- r$Cps %||% array(r$Cpred, c(ny, 1, length(d$fleets)))
  Cs <- d$C_season %||% {
    if (dim(Cp)[2] == 1) array(d$C, c(ny, 1, length(d$fleets)))
    else {   # seasonal model with annual catch: the observed catch split by the predicted seasonal shares
      sh <- sweep(Cp, c(1, 3), pmax(apply(Cp, c(1, 3), sum), 1e-12), "/")
      sweep(sh, c(1, 3), matrix(d$C, ny, length(d$fleets)), "*")
    }
  }
  Dp <- r$Dps %||% (if (!is.null(r$Dpred)) array(r$Dpred, c(ny, 1, length(d$fleets))) else array(0, dim(Cp)))
  csd <- flacc_catch_sd(fit$settings$catch.sd, d$fleets)
  catch <- do.call(rbind, lapply(seq_along(d$fleets), function(f) do.call(rbind, lapply(seq_len(nse), function(q)
    data.frame(Fleet = fid(d$fleets[f]), Fleet_Name = d$fleets[f], Area = garea(d$fleets[f]), Yr = yrs, Seas = q, Time = yrs + sst[q] + dur[q] / 2,
               Obs = Cs[, q, f], Exp = Cp[, q, f], Mult = 1, `Exp*Mult` = Cp[, q, f], se = flacc_catch_sd_y(fit$settings$catch.sd, d$fleets, ny)[, f],
               F = vapply(seq_len(ny), function(y) Fq(y, q, f), 0), Like = 0,
               sel_bio = Cp[, q, f] + Dp[, q, f], dead_bio = Cp[, q, f] + dm[f] * Dp[, q, f], ret_bio = Cp[, q, f], check.names = FALSE)))))
  discard <- data.frame()
  if (!is.null(d$discards) && nrow(d$discards)) {
    dd <- d$discards; f <- match(as.character(dd$fleet), d$fleets); y <- match(dd$year, yrs); q <- dd$season %||% rep(1L, nrow(dd))
    ex <- if (nse > 1 && !is.null(dd$season)) Dp[cbind(y, q, f)] else (r$Dpred %||% matrix(NA, ny, length(d$fleets)))[cbind(y, f)]
    sdv <- if (identical(fit$settings$discard_lik, "normal")) dd$cv * dd$obs else dd$cv
    discard <- data.frame(Fleet = fid(d$fleets[f]), Fleet_Name = d$fleets[f], Area = vapply(d$fleets[f], garea, 1L), Yr = dd$year, Seas = q,
                          Subseas = 1, Month = 1 + 12 * (sst[q] + dur[q] / 2), Time = dd$year + sst[q] + dur[q] / 2, Obs = dd$obs, Exp = ex,
                          Std_in = sdv, Std_use = sdv, Dev = dd$obs - ex, Like = 0, `Like+log(s)` = 0, SuprPer = "No",
                          Use = ifelse(peeled(dd$year), -1, 1), check.names = FALSE)
  }
  # time series by area and season
  rarea <- s$area$row %||% rep(1L, length(s$row_age)); wt <- as.numeric(r$wt_v %||% s$wt_v)
  fec <- function(y) as.numeric(if (!is.null(r$fec_y)) r$fec_y[y, ] else (r$wt_v %||% s$wt_v) * (r$mat_v %||% s$mat_v))
  af <- r$afrac_y %||% matrix(1, ny, 1)
  Nq <- function(y, q) as.numeric(if (!is.null(r$Nse)) r$Nse[[y]][[q]] else r$Nall[[y]])
  ts <- do.call(rbind, lapply(seq_len(na), function(a) do.call(rbind, lapply(seq_len(nse), function(q) {
    k <- rarea == a
    x <- data.frame(Area = a, Yr = yrs, Era = "TIME", Seas = q,
                    Bio_all = vapply(seq_len(ny), function(y) sum((Nq(y, q) * wt)[k]), 0),
                    Bio_smry = vapply(seq_len(ny), function(y) sum((Nq(y, q) * wt)[k & s$row_age > 1]), 0),
                    SpawnBio = if (q == 1) vapply(seq_len(ny), function(y) sum((Nq(y, 1) * fec(y))[k]), 0) else NA_real_,
                    Recruit_0 = if (q == 1) r$R * af[, min(a, ncol(af))] else 0)
    for (f in seq_along(d$fleets)) {
      on <- garea(d$fleets[f]) == a
      x[[paste0("sel(B):_", fid(d$fleets[f]))]] <- if (on) Cp[, q, f] + Dp[, q, f] else 0
      x[[paste0("dead(B):_", fid(d$fleets[f]))]] <- if (on) Cp[, q, f] + dm[f] * Dp[, q, f] else 0
      x[[paste0("retain(B):_", fid(d$fleets[f]))]] <- if (on) Cp[, q, f] else 0
      x[[paste0("obs_cat:_", fid(d$fleets[f]))]] <- if (on) Cs[, q, f] else 0
      x[[paste0("F:_", fid(d$fleets[f]))]] <- if (on) vapply(seq_len(ny), function(y) Fq(y, q, f), 0) else 0
    }
    x
  }))))
  v0 <- ts[ts$Yr == yrs[1], ]; v0$Era <- "VIRG"; v0$Yr <- yrs[1] - 2
  if (any(v0$Seas == 1)) v0$SpawnBio[v0$Seas == 1] <- r$SSB0 * (r$afrac %||% 1)[pmin(v0$Area[v0$Seas == 1], length(r$afrac %||% 1))]
  ts <- rbind(v0, ts)
  # selectivity at length with retention (SS3 sizeselex: Lsel, Ret, Mort, Keep, Dead), by sex
  lm <- format(d$Lmid, trim = TRUE)
  srow <- function(fac, g, y, sx, v) data.frame(Factor = fac, Fleet = fid(g), Yr = yrs[y], Sex = sx, Label = paste0(yrs[y], "_", fid(g), "_", fac),
                                               matrix(as.numeric(v), 1, dimnames = list(NULL, lm)), check.names = FALSE)
  sel_age <- s$sel_age %||% rep(FALSE, length(d$gears))
  sizeselex <- do.call(rbind, lapply(which(is.na(link) & !sel_age), function(j) {
    g <- d$gears[j]; f <- match(g, d$fleets)
    do.call(rbind, lapply(c(ny, 1), function(y) do.call(rbind, lapply(seq_len(ns), function(sx) {
      sv <- as.numeric(sel_at(r, j, y)); rows <- srow("Lsel", g, y, sx, sv)
      if (!is.na(f) && !is.null(r$retL) && length(r$retL) >= f && !is.null(r$retL[[f]])) {
        rt <- as.numeric(r$retL[[f]])
        rows <- rbind(rows, srow("Ret", g, y, sx, rt), srow("Mort", g, y, sx, rep(dm[f], length(rt))),
                      srow("Keep", g, y, sx, sv * rt), srow("Dead", g, y, sx, sv * (rt + (1 - rt) * dm[f])))
      }
      rows
    }))))
  }))
  ageselex <- out$ageselex[out$ageselex$Fleet %in% fid(real), ]
  # F and catch at age by season (rows of the fleet's area; mean over growth groups)
  ra <- s$row_age; ages <- b$ages; sexrow <- s$row_sex %||% rep(1L, length(ra))
  fatage <- catage <- list()
  for (f in seq_along(d$fleets)) for (y in seq_len(ny)) for (q in seq_len(nse)) for (sx in seq_len(ns)) {
    v <- as.numeric(vz_at(r, f, y)); k <- sexrow == sx & rarea == garea(d$fleets[f])
    fa <- vapply(seq_along(ages), function(ia) { kk <- k & ra == ia; if (any(kk)) mean(v[kk]) else 0 }, 0) * Fq(y, q, f)
    N <- Nq(y, q); Z <- as.numeric(if (!is.null(r$Zse)) r$Zse[[y]][[q]] else r$Zall[[y]])
    cn <- Fq(y, q, f) * v / Z * N * (1 - exp(-Z * dur[q]))
    cv <- vapply(seq_along(ages), function(ia) sum(cn[k & ra == ia]), 0)
    hd <- data.frame(Area = garea(d$fleets[f]), Fleet = fid(d$fleets[f]), Sex = sx, Morph = sx, Yr = yrs[y], Seas = q, Era = "TIME")
    fatage[[length(fatage) + 1]] <- cbind(hd, t(stats::setNames(fa, ages)))
    catage[[length(catage) + 1]] <- cbind(hd[, c("Area", "Fleet", "Sex")], Type = "dead", hd[, c("Yr", "Seas", "Era")], t(stats::setNames(cv, ages)))
  }
  fatage <- do.call(rbind, fatage); catage <- do.call(rbind, catage)
  names(fatage) <- c("Area", "Fleet", "Sex", "Morph", "Yr", "Seas", "Era", ages)
  names(catage) <- c("Area", "Fleet", "Sex", "Type", "Yr", "Seas", "Era", ages)
  exploitation <- do.call(rbind, lapply(seq_len(nse), function(q) {
    x <- data.frame(Yr = yrs, Seas = q, Seas_dur = dur[q], annual_F = out$exploitation$annual_F)
    for (f in seq_along(d$fleets)) x[[d$fleets[f]]] <- vapply(seq_len(ny), function(y) Fq(y, q, f), 0)
    x
  }))
  recdist <- if (!is.null(r$afrac_y)) data.frame(Yr = yrs, r$afrac_y) else NULL
  out[c("FleetNames", "fleet_ID", "fleet_type", "IsFishFleet", "nfleets", "nfishfleets", "definitions", "cpue", "lendbase",
        "ghostlendbase", "catch", "discard", "timeseries", "sizeselex", "ageselex", "fatage", "catage", "exploitation",
        "nseasons", "seasdurations", "nareas", "spawnseas", "flacc_recr_dist")] <-
    list(ft$name, ft$id, ft$type, ft$type == 1, nrow(ft), sum(ft$type == 1), definitions, cpue, ld %||% data.frame(),
         ghost, catch, discard, ts, sizeselex, ageselex, fatage, catage, exploitation, nse, dur, na, 1L, recdist)
  out$Length_comp_error_controls <- data.frame(Fleet = ft$id, CompError = if (identical(fit$settings$obs_model, "dm")) 1 else 0)
  out
}
