# FLacc seasonal, spatial and sex-changing model (season x area x sex x age x length).
#
# A length-based age-structured model for stocks that SS3 assesses with several seasons, areas without movement,
# two sexes with hermaphroditism, fleets by area with retention and discards. Biology (growth by season, M by age and
# season, maturity x fecundity, sex change by age) is fixed; estimated are R0, recruitment deviations (early and main),
# the recruitment split between areas (base and random-walk deviations), selectivity and retention by fleet (logistic
# in length; random-walk deviations of the retention inflection), initial F by fleet and season, and F by fleet,
# season and year (hybrid: solved to take the retained catch). Data: retained catch, discards, length compositions
# (retained, discarded or whole catch; sexes combined or both sexes) and indices (analytical q).
#
# ss3rep_to_flacc_ssa() builds the inputs from an SS3 report (r4ss::SS_output()); fit_flacc_ssa() fits the model;
# flacc_ssa_vs_ss3() compares with SS3.
#
# Retired (Dec 2026): the core model (fit_flacc()) now has seasons, areas, sex change, retention and discards, and
# reproduces this engine and SS3 for pra.27.3a4a (ssa_to_flacc()). The engine is kept, internal, as a test of the
# core model (tests/testthat/test-ssa-bridge.R); ss3rep_to_flacc_ssa() stays exported as the SS3 reader.

# ---------------------------------------------------------------------------------------------------------------
# inputs from an SS3 report
# ---------------------------------------------------------------------------------------------------------------

#' SS3 report to the FLacc seasonal-spatial (ssa) model
#'
#' Builds the inputs of [fit_flacc_ssa()] from an SS3 report with several seasons, areas (no movement), two sexes
#' with hermaphroditism, fleets by area with retention and discards: catch, discards, length compositions and
#' indices as SS3 used them, and the biology at SS3's estimates (length at age and its SD at the start and middle of
#' each season, M by age and season, maturity x fecundity, sex change by age).
#' @param rep an `r4ss::SS_output()` list or the path of an `.rds` holding one.
#' @param verbose print the notes.
#' @return a list of class `flacc_ssa_input`.
#' @export
ss3rep_to_flacc_ssa <- function(rep, verbose = TRUE) {
  if (is.character(rep)) rep <- readRDS(rep)
  notes <- character(0); note <- function(...) notes <<- c(notes, paste0(...))
  years <- rep$startyr:rep$endyr; ny <- length(years)
  nseas <- rep$nseasons; nareas <- rep$nareas; nsex <- rep$nsexes; A <- rep$accuage; ages <- 0:A; na <- A + 1
  dur <- rep$seasdurations %||% rep(1 / nseas, nseas)
  mps <- 12 * dur                                      # months per season
  sstart <- 1 + c(0, cumsum(mps))[seq_len(nseas)]      # first month of each season
  fn <- rep$FleetNames; nf <- length(fn); ftype <- rep$fleet_type; farea <- rep$fleet_area
  fish <- which(ftype %in% c(1, 2)); surv <- which(ftype == 3)
  p <- rep$parameters; pv <- function(lab, d = NA) if (lab %in% p$Label) p$Value[p$Label == lab] else d
  pest <- function(lab) lab %in% p$Label && !is.na(p$Active_Cnt[p$Label == lab])
  # length bins (population = data bins here), midpoints as SS3 3.30 (lower edge + half the bin width)
  lb <- rep$lbinspop; nl <- length(lb); bw <- stats::median(diff(lb)); lmid <- lb + bw / 2
  if (!isTRUE(all.equal(lb, rep$lbins))) stop("data and population length bins differ: not supported yet")
  # biology at SS3's end-year values, by season and sex
  eg <- rep$endgrowth
  sexes <- seq_len(nsex)
  egs <- function(s, x) { d <- eg[eg$Seas == s & eg$Sex == x, ]; d[order(d$int_Age), ][seq_len(na), ] }
  alk_from <- function(mu, sd) {
    # P(length bin | age): normal with SS3's mean and SD; first bin open below, last open above
    t(vapply(seq_along(mu), function(a) {
      cdf <- stats::pnorm((lb[-1] - mu[a]) / sd[a])
      diff(c(0, cdf, 1))
    }, numeric(nl)))
  }
  wl <- lapply(sexes, function(x) {
    a <- if (x == 1) pv("Wtlen_1_Fem_GP_1") else pv("Wtlen_1_Mal_GP_1", pv("Wtlen_1_Fem_GP_1"))
    b <- if (x == 1) pv("Wtlen_2_Fem_GP_1") else pv("Wtlen_2_Mal_GP_1", pv("Wtlen_2_Fem_GP_1"))
    a * lmid^b })
  bio <- lapply(seq_len(nseas), function(s) lapply(sexes, function(x) {
    d <- egs(s, x)
    list(M = d$M, alk_beg = alk_from(d$Len_Beg, d$SD_Beg), alk_mid = alk_from(d$Len_Mid, d$SD_Mid),
         herm = if ("Herma_Trans" %in% names(d)) ifelse(is.finite(d$Herma_Trans), d$Herma_Trans, 0) else rep(0, na))
  }))
  sps <- rep$spawnseas %||% 1
  fec <- lapply(sexes, function(x) { v <- egs(sps, x)$`Mat*Fecund`; ifelse(is.finite(v), v, 0) })
  # sex change: SS3 hermaphroditism option (-1 male to female, 1 female to male); rate by age, each season
  hopt <- 0; hseas <- -1
  if (nsex == 2 && any(vapply(bio, function(b) any(b[[2]]$herm > 0) || any(b[[1]]$herm > 0), TRUE))) {
    hopt <- if (any(vapply(bio, function(b) any(b[[2]]$herm > 0), TRUE))) -1 else 1
    note("hermaphroditism ", if (hopt == -1) "male to female" else "female to male", ": SS3's transition rate by age (",
         paste(round(bio[[1]][[if (hopt == -1) 2 else 1]]$herm, 3), collapse = ", "), ") applied at the start of every season")
  }
  hrate <- lapply(seq_len(nseas), function(s) bio[[s]][[if (hopt == 1) 1 else min(2, nsex)]]$herm)
  frac_fem <- if (nsex == 2) pv("FracFemale_GP_1", 0.5) else 1
  sexratio <- if (nsex == 2) c(frac_fem, 1 - frac_fem) else 1
  # recruitment distribution among areas: SS3 RecrDist parameters (area 1 the reference), random-walk deviations
  rd_base <- vapply(seq_len(nareas), function(k) pv(paste0("RecrDist_GP_1_area_", k, "_month_1"), 0), 0)
  rd_est <- vapply(seq_len(nareas), function(k) pest(paste0("RecrDist_GP_1_area_", k, "_month_1")), TRUE)
  rdd <- p[grepl("^RecrDist_GP_1_area_[0-9]+_month_1_DEV", p$Label), ]
  rd_dev <- NULL
  if (nrow(rdd)) {
    rd_area <- as.integer(sub("^RecrDist_GP_1_area_([0-9]+)_.*", "\\1", rdd$Label))
    rd_yr <- as.integer(sub(".*_([0-9]{4})$", "\\1", rdd$Label))
    rw <- grepl("DEVrwalk", rdd$Label)
    rd_dev <- list(area = unique(rd_area), years = rd_yr[rd_area == rd_area[1]], value = rdd$Value[rd_area == rd_area[1]],
                   se = pv(paste0("RecrDist_GP_1_area_", rd_area[1], "_month_1_dev_se"), 1), rwalk = all(rw))
    note("recruitment split between areas: base and ", if (rd_dev$rwalk) "random-walk" else "additive", " deviations ",
         min(rd_dev$years), "-", max(rd_dev$years), " (SD ", rd_dev$se, ") for area ", rd_dev$area)
  }
  # stock-recruitment and recruitment deviations
  rt <- rep$recruit; rt <- rt[rt$Yr %in% years, ]
  dev_y <- rt$Yr[rt$era %in% c("Early", "Main")]; main_y <- rt$Yr[rt$era == "Main"]
  badj <- stats::setNames(ifelse(is.finite(rt$biasadjuster), rt$biasadjuster, 0), rt$Yr)
  sr <- list(lnR0 = pv("SR_LN(R0)"), h = pv("SR_BH_steep"), sigR = pv("SR_sigmaR"), rho = pv("SR_autocorr", 0),
             dev_years = dev_y, main_years = main_y, sum0 = TRUE, badj = badj[as.character(years)],
             dev_start = stats::setNames(rt$dev[rt$Yr %in% dev_y], dev_y[dev_y %in% rt$Yr]))
  if (!is.null(rep$SRRtype) && rep$SRRtype != 3) note("stock-recruitment type ", rep$SRRtype, " read as Beverton-Holt")
  # selectivity (SS3 size pattern 1: logistic, inflection and 95% width) and retention (logistic, asymptote 1)
  fl <- function(f) paste0(fn[f], "(", f, ")")
  sel <- lapply(seq_len(nf), function(f) {
    i1 <- paste0("Size_inflection_", fl(f)); i2 <- paste0("Size_95%width_", fl(f))
    if (!i1 %in% p$Label) return(NULL)
    list(par = c(pv(i1), pv(i2)), est = c(pest(i1), pest(i2)), lo = c(p$Min[p$Label == i1], p$Min[p$Label == i2]),
         hi = c(p$Max[p$Label == i1], p$Max[p$Label == i2]))
  })
  if (any(vapply(sel, is.null, TRUE))) stop("selectivity other than SS3 size pattern 1 (logistic): not supported yet")
  ret <- lapply(seq_len(nf), function(f) {
    i1 <- paste0("Retain_L_infl_", fl(f)); i2 <- paste0("Retain_L_width_", fl(f)); i3 <- paste0("Retain_L_asymptote_logit_", fl(f))
    if (!i1 %in% p$Label) return(NULL)
    asy <- pv(i3, 999); asy <- if (asy > 100) 1 else 1 / (1 + exp(-asy))
    dv <- p[grepl(paste0("^Retain_L_infl_", fn[f], "\\(", f, "\\)_DEV"), p$Label), ]
    list(par = c(pv(i1), pv(i2)), est = c(pest(i1), pest(i2)), asym = asy,
         lo = c(p$Min[p$Label == i1], p$Min[p$Label == i2]), hi = c(p$Max[p$Label == i1], p$Max[p$Label == i2]),
         dev_years = if (nrow(dv)) as.integer(sub(".*_([0-9]{4})$", "\\1", dv$Label)) else integer(0),
         dev_value = if (nrow(dv)) dv$Value else numeric(0),
         dev_se = pv(paste0("Retain_L_infl_", fl(f), "_dev_se"), 1), rwalk = nrow(dv) > 0 && all(grepl("DEVrwalk", dv$Label)))
  })
  # retention deviations: one flat vector, positions by fleet
  pos <- 0
  for (f in seq_len(nf)) if (!is.null(ret[[f]])) { n <- length(ret[[f]]$dev_years); ret[[f]]$dev_idx <- pos + seq_len(n); pos <- pos + n }
  # catch (retained, biomass) by year, season and fleet; equilibrium catch (year startyr - 1)
  ct <- rep$catch
  C <- array(0, c(ny, nseas, nf)); Ceq <- matrix(0, nseas, nf)
  for (i in seq_len(nrow(ct))) {
    f <- ct$Fleet[i]; s <- ct$Seas[i]
    if (ct$Yr[i] %in% years) C[ct$Yr[i] - years[1] + 1, s, f] <- C[ct$Yr[i] - years[1] + 1, s, f] + ct$Obs[i]
    else if (ct$Yr[i] == years[1] - 1) Ceq[s, f] <- Ceq[s, f] + ct$Obs[i]
  }
  if (any(rep$catch_units[fish] == 2)) stop("catch in numbers: not supported yet")
  catch_se <- stats::median(ct$se[ct$Obs > 0], na.rm = TRUE)
  # F as parameters (SS3 F method 2, or 4 for the fleets switched to parameters): start values and positions;
  # the other fleets take the hybrid F (solved to the catch)
  fp <- p[grepl("^F_fleet_[0-9]+_YR_[0-9]+_s_[0-9]+$", p$Label), ]
  Fpar <- NULL; Fidx <- array(0L, c(ny, nseas, nf))
  if (nrow(fp)) {
    Fpar <- data.frame(f = as.integer(sub("^F_fleet_([0-9]+)_.*", "\\1", fp$Label)),
                       y = as.integer(sub(".*_YR_([0-9]+)_.*", "\\1", fp$Label)) - years[1] + 1,
                       s = as.integer(sub(".*_s_([0-9]+)$", "\\1", fp$Label)), F = fp$Value)
    Fpar <- Fpar[Fpar$y >= 1 & Fpar$y <= ny, ]
    Fidx[cbind(Fpar$y, Fpar$s, Fpar$f)] <- seq_len(nrow(Fpar))
    note("F as parameters for ", paste(fn[sort(unique(Fpar$f))], collapse = ", "), " (catch fitted, lognormal SE ", catch_se,
         "); hybrid F for ", paste(fn[setdiff(fish, Fpar$f)], collapse = ", "))
  }
  Cse <- array(catch_se, c(ny, nseas, nf))
  for (i in which(ct$Yr %in% years)) Cse[ct$Yr[i] - years[1] + 1, ct$Seas[i], ct$Fleet[i]] <- ct$se[i]
  initF <- p[grepl("^InitF_seas_", p$Label), ]
  initF <- data.frame(seas = as.integer(sub("^InitF_seas_([0-9]+)_flt_.*", "\\1", initF$Label)),
                      fleet = as.integer(sub("^InitF_seas_[0-9]+_flt_([0-9]+).*", "\\1", initF$Label)), F = initF$Value)
  # discards (biomass): SS3 error type 0 = normal with the input as CV
  dd <- rep$discard
  disc <- if (!is.null(dd) && nrow(dd)) data.frame(y = dd$Yr - years[1] + 1, s = dd$Seas, f = dd$Fleet, obs = dd$Obs,
                                                   sd = dd$Std_use, used = is.na(dd$SuprPer) | TRUE) else NULL
  if (!is.null(disc)) {
    disc <- disc[disc$y >= 1 & disc$y <= ny, ]
    et <- rep$discard_spec$errtype
    if (any(et != 0)) note("discard error types ", paste(unique(et), collapse = ", "), ": read as normal with SS3's SD")
    note("discards (biomass) of ", length(unique(disc$f)), " fleets: normal likelihood, SD = SS3's (CV x observation)")
  }
  # length compositions: one observation per fleet, year, season, partition and sex type
  ld <- rep$lendbase; ld <- ld[ld$Yr %in% years, ]
  ld$key <- paste(ld$Fleet, ld$Yr, ld$Seas, ld$Subseas, ld$Part, ld$Sexes, sep = "_")
  # SS3 compression of the upper tail (CompressBins: the last bins pooled) and the constant added to every bin
  # (addtocomp), by fleet, read from the bins SS3 used and the value of an empty bin (c / (1 + nbins c))
  cinfo <- lapply(split(ld, ld$Fleet), function(d) {
    nb <- length(unique(d$Bin)); k1 <- d$key[1]; dk <- d[d$key == k1, ]
    o0 <- min(dk$Obs); nbt <- nrow(dk)
    list(nkeep = nb, add = if (o0 > 0 && o0 * nbt < 1) o0 / (1 - nbt * o0) else 0)
  })
  for (f in names(cinfo)) if (cinfo[[f]]$nkeep < nl || cinfo[[f]]$add > 0)
    note("length compositions of ", fn[as.integer(f)], ": ", nl - cinfo[[f]]$nkeep, " upper bins pooled into the last, ",
         signif(cinfo[[f]]$add, 2), " added to every bin (SS3 CompressBins, addtocomp)")
  comps <- lapply(split(ld, ld$key), function(d) {
    d <- d[order(d$Sex, d$Bin), ]
    sx <- d$Sexes[1]
    o <- if (sx == 3 && nsex == 2) c(d$Obs[d$Sex == 1][match(lb, d$Bin[d$Sex == 1])], d$Obs[d$Sex == 2][match(lb, d$Bin[d$Sex == 2])])
         else d$Obs[match(lb, d$Bin)]
    o[!is.finite(o)] <- 0
    ci <- cinfo[[as.character(d$Fleet[1])]]
    # observed proportions as given to SS3: remove the added constant from SS3's reported values
    o <- pmax(o * (1 + ci$add * sum(!is.na(d$Obs))) - ci$add, 0)
    o <- ssa_compress(o, nl, ci$nkeep, sx == 3 && nsex == 2)
    list(f = d$Fleet[1], y = d$Yr[1] - years[1] + 1, s = d$Seas[1], u = d$Subseas[1], part = d$Part[1], sexes = sx,
         month = d$Month[1], obs = o / sum(o), N = d$Nsamp_adj[1], nkeep = ci$nkeep, add = ci$add,
         like_ss3 = sum(d$Like, na.rm = TRUE))
  })
  names(comps) <- NULL
  note(length(comps), " length compositions (partitions ", paste(sort(unique(ld$Part)), collapse = ", "),
       "; sexes ", paste(sort(unique(ld$Sexes)), collapse = ", "), "), multinomial with SS3's sample sizes")
  # indices: SS3 cpue, used points; timing within the season; analytical q (float) as SS3
  cp <- rep$cpue; cp <- cp[cp$Yr %in% years & cp$Use > 0, ]
  idx <- lapply(split(cp, cp$Fleet), function(d) {
    f <- d$Fleet[1]
    list(f = f, y = d$Yr - years[1] + 1, s = d$Seas, u = d$Subseas, tf = pmin(pmax((d$Month - sstart[d$Seas]) / mps[d$Seas], 0), 1),
         obs = d$Obs, se = d$SE, units = if (rep$survey_units[f] == 0) "numbers" else "biomass")
  })
  names(idx) <- fn[as.integer(names(idx))]
  note("indices: ", paste(names(idx), collapse = ", "), " (", paste(vapply(idx, `[[`, "", "units"), collapse = ", "),
       "), lognormal with SS3's SE, analytical q")
  out <- list(years = years, ny = ny, nseas = nseas, dur = dur, nareas = nareas, nsex = nsex, ages = ages, na = na,
              lbin = lb, lmid = lmid, nl = nl, fleets = fn, nf = nf, fish = fish, surv = surv, farea = farea,
              bio = bio, wl = wl, fec = fec, spawn_seas = sps, hopt = hopt, hrate = hrate, sexratio = sexratio,
              rd_base = rd_base, rd_est = rd_est, rd_dev = rd_dev, sr = sr, sel = sel, ret = ret,
              C = C, Cse = Cse, Ceq = Ceq, catch_se = catch_se, initF = initF, Fpar = Fpar, Fidx = Fidx, disc = disc, comps = comps, idx = idx,
              addtocomp = 1e-4, notes = notes,
              ss3 = list(SSB = stats::aggregate(SpawnBio ~ Yr, rep$timeseries[rep$timeseries$Era == "TIME" & rep$timeseries$Seas == sps, ], sum),
                         R = stats::aggregate(Recruit_0 ~ Yr, rep$timeseries[rep$timeseries$Era == "TIME", ], sum),
                         SSB0 = rep$derived_quants["SSB_Virgin", "Value"], like = rep$likelihoods_used))
  if (verbose) cat(paste("-", notes), sep = "\n")
  class(out) <- "flacc_ssa_input"
  out
}

# ---------------------------------------------------------------------------------------------------------------
# dynamics (plain R and RTMB alike)
# ---------------------------------------------------------------------------------------------------------------

# logistic selectivity (SS3 size pattern 1: inflection and 95% width) and retention (inflection, width, asymptote)
ssa_logistic95 <- function(x, p) 1 / (1 + exp(-log(19) * (x - p[1]) / p[2]))
ssa_retention <- function(x, infl, width, asym) asym / (1 + exp(-(x - infl) / width))

# random-walk path by model year from deviations (SS3 dev_link 3 / 23: the value after the last year is kept)
ssa_rwalk <- function(years, dev_years, dev, se) {
  out <- vector("list", length(years)); cur <- 0 * se
  for (i in seq_along(years)) {
    m <- match(years[i], dev_years)
    if (!is.na(m)) cur <- cur + dev[m] * se
    out[[i]] <- cur
  }
  out
}

# one season of mortality: numbers N (list area -> sex -> ages), Z by area and sex; returns survivors and the
# Baranov factor N (1 - exp(-Z dur)) / Z
ssa_season <- function(N, Z, dur) {
  lapply(seq_along(N), function(k) lapply(seq_along(N[[k]]), function(x) {
    z <- Z[[k]][[x]]; n <- N[[k]][[x]]
    list(surv = n * exp(-z * dur), cf = n * (1 - exp(-z * dur)) / z)
  }))
}

# sex change at the start of a season (SS3 hermaphroditism: fish entering age a change sex at the rate of age a - 1)
ssa_herm <- function(Nk, rate, hopt, lag = 1) {
  if (hopt == 0) return(Nk)
  from <- if (hopt == -1) 2 else 1; to <- 3 - from
  na <- length(Nk[[from]])
  r <- if (lag == 1) c(0, rate[seq_len(na - 1)]) else c(0, rate[-1])   # lag 0 (SS3 equilibria): the rate of age a
  tr <- Nk[[from]] * r
  Nk[[from]] <- Nk[[from]] - tr; Nk[[to]] <- Nk[[to]] + tr
  Nk
}

# ageing at the end of the year with a plus group; age 0 empty until recruitment
ssa_age <- function(n) { na <- length(n); c(0 * n[1], n[seq_len(na - 2)], n[na - 1] + n[na]) }

# the population model: d inputs (flacc_ssa_input), pr parameters (list); Fgiven (optional array year x season x
# fleet) replaces the hybrid F (to check against SS3's F)
ssa_run <- function(d, pr, Fgiven = NULL, hyb_iter = 8, Fmax = d$Fmax %||% 20) {
  "[<-" <- RTMB::ADoverload("[<-"); "c" <- RTMB::ADoverload("c")
  ny <- d$ny; ns <- d$nseas; nk <- d$nareas; nx <- d$nsex; na <- d$na; nf <- d$nf; dur <- d$dur
  R0 <- exp(pr$lnR0)
  i2 <- function(s, f) (s - 1) * nf + f; i3 <- function(y, s, f) ((y - 1) * ns + (s - 1)) * nf + f
  # selectivity, retention (by year), and per season and sex: dead and retained / discarded weight at age by fleet
  selL <- lapply(seq_len(nf), function(f) ssa_logistic95(d$lmid, pr$sel[f, ]))
  rinfl <- lapply(seq_len(nf), function(f) {
    rt <- d$ret[[f]]; if (is.null(rt)) return(NULL)
    if (length(rt$dev_years)) { rw <- ssa_rwalk(d$years, rt$dev_years, pr$ret_dev[rt$dev_idx], rt$dev_se); lapply(rw, function(z) pr$ret[f, 1] + z) }
    else rep(list(pr$ret[f, 1]), ny)
  })
  retL <- function(f, y) if (is.null(d$ret[[f]])) rep(1, d$nl) else ssa_retention(d$lmid, rinfl[[f]][[y]], pr$ret[f, 2], d$ret[[f]]$asym)
  # at-age vectors through the mid-season key (fishery catch over the season)
  atage <- function(s, x, v) (d$bio[[s]][[x]]$alk_mid %*% v)[, 1]
  Dsel <- lapply(seq_len(ns), function(s) lapply(seq_len(nx), function(x) lapply(seq_len(nf), function(f) atage(s, x, selL[[f]]))))
  # year-dependent retained weight: compute for distinct retention curves only (years with the same inflection)
  RW <- function(f, s, x, y) atage(s, x, selL[[f]] * retL(f, y) * d$wl[[x]])
  DW <- function(f, s, x, y) atage(s, x, selL[[f]] * (1 - retL(f, y)) * d$wl[[x]])
  fleets_k <- lapply(seq_len(nk), function(k) intersect(d$fish, which(d$farea == k)))
  # recruitment split among areas by year
  rdpar <- rep(list(d$rd_base), ny)
  if (any(d$rd_est)) for (y in seq_len(ny)) rdpar[[y]] <- pr$rd_base
  if (!is.null(d$rd_dev)) {
    rw <- ssa_rwalk(d$years, d$rd_dev$years, pr$rd_dev, d$rd_dev$se)
    for (y in seq_len(ny)) { v <- rdpar[[y]]; v[d$rd_dev$area] <- v[d$rd_dev$area] + rw[[y]]; rdpar[[y]] <- v }
  }
  rdist <- lapply(rdpar, function(v) exp(v) / sum(exp(v)))
  rd0 <- { v <- if (any(d$rd_est)) pr$rd_base else d$rd_base; exp(v) / sum(exp(v)) }
  zero <- 0 * R0
  newN <- function() lapply(seq_len(nk), function(k) lapply(seq_len(nx), function(x) rep(zero, na)))
  recruit <- function(N, R, dist) {
    for (k in seq_len(nk)) for (x in seq_len(nx)) { v <- N[[k]][[x]]; v[1] <- R * dist[k] * d$sexratio[x]; N[[k]][[x]] <- v }
    N
  }
  ssb_of <- function(N) { s <- zero; for (k in seq_len(nk)) for (x in seq_len(nx)) s <- s + sum(N[[k]][[x]] * d$fec[[x]]); s }
  # annual cycle at constant F by fleet and season (equilibria): Fm season x fleet
  cycle <- function(N, Fm, R, dist, y = 1, keep = FALSE, lag = d$herm_lag_eq %||% 0) {
    N <- recruit(N, R, dist); S <- ssb_of(N); Cret <- rep(zero, ns * nf)
    for (s in seq_len(ns)) {
      Z <- lapply(seq_len(nk), function(k) lapply(seq_len(nx), function(x) {
        z <- d$bio[[s]][[x]]$M; for (f in fleets_k[[k]]) z <- z + Fm[i2(s, f)] * Dsel[[s]][[x]][[f]]; z }))
      sv <- ssa_season(N, Z, dur[s])
      if (keep) for (k in seq_len(nk)) for (f in fleets_k[[k]]) for (x in seq_len(nx))
        Cret[i2(s, f)] <- Cret[i2(s, f)] + Fm[i2(s, f)] * sum(sv[[k]][[x]]$cf * RW(f, s, x, y))
      N <- lapply(seq_len(nk), function(k) lapply(seq_len(nx), function(x) sv[[k]][[x]]$surv))
      if (s == ns) N <- lapply(N, function(Nk) lapply(Nk, ssa_age))
      sn <- if (s == ns) 1 else s + 1
      N <- lapply(N, function(Nk) ssa_herm(Nk, d$hrate[[sn]], d$hopt, if (s == ns) 1 else lag))
    }
    list(N = N, SSB = S, Cret = Cret)
  }
  equil <- function(Fm, R, dist, nit = 60) {
    N <- newN()
    for (i in seq_len(nit)) N <- cycle(N, Fm, R, dist)$N
    last <- cycle(N, Fm, R, dist, keep = TRUE)
    list(N = recruit(N, R, dist), SSB = last$SSB, Cret = last$Cret)
  }
  # virgin and initial equilibria
  F0 <- rep(zero, ns * nf)
  vir <- equil(F0, 1, rd0); spr0 <- vir$SSB; SSB0 <- R0 * spr0
  Fi <- F0
  if (nrow(d$initF)) for (i in seq_len(nrow(d$initF))) Fi[i2(d$initF$seas[i], d$initF$fleet[i])] <- exp(pr$lninitF[i])
  ini <- equil(Fi, R0, rd0)
  N <- ini$N
  # recruitment deviations by model year
  h <- d$sr$h; sigR <- d$sr$sigR
  dev <- rep(zero, ny); dyi <- match(d$sr$dev_years, d$years)
  # deviations: early and main; with sum0 the last main deviation is minus the sum of the others (SS3 dev vector)
  dv <- if (d$sr$sum0) { ne <- length(d$sr$dev_years) - length(d$sr$main_years); nm <- length(d$sr$main_years)
    mf <- pr$rdev[ne + seq_len(nm - 1)]; c(pr$rdev[seq_len(ne)], mf, -sum(mf)) } else pr$rdev
  dev[dyi] <- dv
  SSB <- R <- rep(zero, ny); Fys <- Cpred <- Dpred <- rep(zero, ny * ns * nf)
  Nstart <- vector("list", ny); CF <- vector("list", ny); ZZ <- vector("list", ny)
  for (y in seq_len(ny)) {
    S <- ssb_of(N); SSB[y] <- S
    Ry <- 4 * h * R0 * S / (SSB0 * (1 - h) + S * (5 * h - 1)) * (if (y %in% dyi) exp(dev[y] - 0.5 * d$sr$badj[y] * sigR^2) else 1)
    R[y] <- Ry
    N <- recruit(N, Ry, rdist[[y]])
    Nstart[[y]] <- CF[[y]] <- ZZ[[y]] <- vector("list", ns)
    for (s in seq_len(ns)) {
      Nstart[[y]][[s]] <- N
      Fm <- rep(zero, nf)
      if (!is.null(Fgiven)) { for (f in d$fish) Fm[f] <- Fgiven[y, s, f] }
      else {
        # hybrid F: start from the catch over the mid-season exploitable retained biomass, then scale to the catch
        for (f in d$fish) if (d$Fidx[y, s, f] > 0) Fm[f] <- exp(pr$lnF[d$Fidx[y, s, f]])
        hyb <- function(f) d$C[y, s, f] > 0 && d$Fidx[y, s, f] == 0
        for (k in seq_len(nk)) for (f in fleets_k[[k]]) if (hyb(f)) {
          eb <- zero; for (x in seq_len(nx)) eb <- eb + sum(N[[k]][[x]] * exp(-d$bio[[s]][[x]]$M * dur[s] / 2) * RW(f, s, x, y))
          Fm[f] <- ssa_cap(d$C[y, s, f] / (eb * dur[s]), Fmax)
        }
        for (it in seq_len(hyb_iter)) {
          Z <- lapply(seq_len(nk), function(k) lapply(seq_len(nx), function(x) {
            z <- d$bio[[s]][[x]]$M; for (f in fleets_k[[k]]) z <- z + Fm[f] * Dsel[[s]][[x]][[f]]; z }))
          for (k in seq_len(nk)) for (f in fleets_k[[k]]) if (hyb(f)) {
            cp <- zero
            for (x in seq_len(nx)) { z <- Z[[k]][[x]]; cp <- cp + Fm[f] * sum(N[[k]][[x]] * (1 - exp(-z * dur[s])) / z * RW(f, s, x, y)) }
            Fm[f] <- Fm[f] * d$C[y, s, f] / cp
            Fm[f] <- ssa_cap(Fm[f], Fmax)      # smooth cap (SS3 max F)
          }
        }
      }
      Z <- lapply(seq_len(nk), function(k) lapply(seq_len(nx), function(x) {
        z <- d$bio[[s]][[x]]$M; for (f in fleets_k[[k]]) z <- z + Fm[f] * Dsel[[s]][[x]][[f]]; z }))
      sv <- ssa_season(N, Z, dur[s])
      for (k in seq_len(nk)) for (f in fleets_k[[k]]) {
        cr <- zero; dw <- zero
        for (x in seq_len(nx)) { cr <- cr + Fm[f] * sum(sv[[k]][[x]]$cf * RW(f, s, x, y)); dw <- dw + Fm[f] * sum(sv[[k]][[x]]$cf * DW(f, s, x, y)) }
        Cpred[i3(y, s, f)] <- cr; Dpred[i3(y, s, f)] <- dw
      }
      for (f in seq_len(nf)) Fys[i3(y, s, f)] <- Fm[f]
      CF[[y]][[s]] <- lapply(seq_len(nk), function(k) lapply(seq_len(nx), function(x) sv[[k]][[x]]$cf))
      ZZ[[y]][[s]] <- Z
      N <- lapply(seq_len(nk), function(k) lapply(seq_len(nx), function(x) sv[[k]][[x]]$surv))
      if (s == ns) N <- lapply(N, function(Nk) lapply(Nk, ssa_age))
      sn <- if (s == ns) 1 else s + 1
      N <- lapply(N, function(Nk) ssa_herm(Nk, d$hrate[[sn]], d$hopt))
    }
  }
  list(SSB = SSB, R = R, SSB0 = SSB0, spr0 = spr0, R0 = R0, Ceq = ini$Cret, SSBinit = ini$SSB, F = Fys, Cpred = Cpred,
       Dpred = Dpred, Nstart = Nstart, CF = CF, Z = ZZ, selL = selL, retL = retL, rdist = rdist, dev = dev, Fi = Fi)
}

# expected composition at length of one observation (vector, sexes stacked when sexes = 3) and expected index
ssa_expected_len <- function(d, o, cm, pr) {
  f <- cm$f; y <- cm$y; s <- cm$s; k <- d$farea[f]; sL <- o$selL[[f]]
  if (f %in% d$fish) {
    rl <- o$retL(f, y)
    pf <- if (cm$part == 1) sL * (1 - rl) else if (cm$part == 2) sL * rl else sL
    el <- lapply(seq_len(d$nsex), function(x) (o$CF[[y]][[s]][[k]][[x]] %*% d$bio[[s]][[x]]$alk_mid)[1, ] * pf)   # per unit F (SS3: also without catch)
  } else {
    tf <- (cm$month - (1 + 12 * sum(d$dur[seq_len(s - 1)]))) / (12 * d$dur[s]); tf <- min(max(tf, 0), 1)
    el <- lapply(seq_len(d$nsex), function(x) {
      nt <- o$Nstart[[y]][[s]][[k]][[x]] * exp(-o$Z[[y]][[s]][[k]][[x]] * tf * d$dur[s])
      alk <- if (cm$u == 1) d$bio[[s]][[x]]$alk_beg else d$bio[[s]][[x]]$alk_mid
      (nt %*% alk)[1, ] * sL })
  }
  if (cm$sexes == 3 && d$nsex == 2) c(el[[1]], el[[2]]) else Reduce(`+`, el)
}
ssa_index_pred <- function(d, o, ix) {
  "[<-" <- RTMB::ADoverload("[<-")
  f <- ix$f; k <- d$farea[f]; sL <- o$selL[[f]]
  out <- rep(0 * sL[1], length(ix$y))
  for (i in seq_along(ix$y)) {
    y <- ix$y[i]; s <- ix$s[i]; e <- 0
    for (x in seq_len(d$nsex)) {
      nt <- o$Nstart[[y]][[s]][[k]][[x]] * exp(-o$Z[[y]][[s]][[k]][[x]] * ix$tf[i] * d$dur[s])
      alk <- if (ix$u[i] == 1) d$bio[[s]][[x]]$alk_beg else d$bio[[s]][[x]]$alk_mid
      v <- if (ix$units == "biomass") sL * d$wl[[x]] else sL
      e <- e + sum(nt * (alk %*% v)[, 1])
    }
    out[i] <- e
  }
  out
}

# negative log-likelihood by component (SS3 forms)
ssa_nll <- function(d, pr, o) {
  "[<-" <- RTMB::ADoverload("[<-"); "c" <- RTMB::ADoverload("c")
  zero <- 0 * o$R0
  # indices: lognormal with SS3's SE, analytical q (weighted mean of log(obs / exp)), log(se) included
  nll_i <- zero; q <- list(); Ipred <- list()
  for (nm in names(d$idx)) {
    ix <- d$idx[[nm]]; e <- ssa_index_pred(d, o, ix)
    w <- 1 / ix$se^2; lq <- sum(w * (log(ix$obs) - log(e))) / sum(w)
    q[[nm]] <- exp(lq); Ipred[[nm]] <- exp(lq) * e
    nll_i <- nll_i + sum(0.5 * ((log(ix$obs) - lq - log(e)) / ix$se)^2 + log(ix$se))
  }
  # length compositions: multinomial with SS3's added constant, offset by the observed (SS3's reported form)
  nll_l <- zero; cc <- d$addtocomp
  nll_lf <- rep(zero, d$nf)
  for (cm in d$comps) {
    e <- ssa_expected_len(d, o, cm, pr)
    e <- ssa_compress(e, d$nl, cm$nkeep, cm$sexes == 3 && d$nsex == 2); e <- e / (sum(e) + 1e-30)
    cc <- cm$add
    op <- (cm$obs + cc) / sum(cm$obs + cc); ep <- (e + cc) / sum(e + cc)
    v <- -cm$N * sum(op * log(ep / op))
    nll_l <- nll_l + v; nll_lf[cm$f] <- nll_lf[cm$f] + v
  }
  # discards: normal with SS3's SD
  nll_d <- zero
  if (!is.null(d$disc)) for (i in seq_len(nrow(d$disc))) {
    dd <- d$disc[i, ]; pd <- o$Dpred[ssa_i3(d, dd$y, dd$s, dd$f)]
    nll_d <- nll_d + 0.5 * ((dd$obs - pd) / dd$sd)^2 + log(dd$sd)
  }
  # catch of the fleets with F as parameters: SS3's robust lognormal, 0.5 ((log(1.1 obs) - log(exp + 0.1 obs)) / se)^2
  nll_c <- zero
  if (!is.null(d$Fpar)) for (i in seq_len(nrow(d$Fpar))) {
    y <- d$Fpar$y[i]; s <- d$Fpar$s[i]; f <- d$Fpar$f[i]; ob <- d$C[y, s, f]
    if (ob > 0) { se <- d$Cse[y, s, f]; nll_c <- nll_c + 0.5 * ((log(1.1 * ob) - log(o$Cpred[ssa_i3(d, y, s, f)] + 0.1 * ob)) / se)^2 }
  }
  # equilibrium catch: lognormal with the catch SE
  nll_eq <- zero
  for (i in seq_len(nrow(d$initF))) { s <- d$initF$seas[i]; f <- d$initF$fleet[i]
    if (d$Ceq[s, f] > 0) nll_eq <- nll_eq + 0.5 * ((log(d$Ceq[s, f]) - log(o$Ceq[(s - 1) * d$nf + f])) / d$catch_se)^2 }
  # recruitment deviations (SS3: 0.5 sum dev^2 / sigmaR^2 + sum(bias adj) log sigmaR, AR1 with rho)
  sigR <- d$sr$sigR; rho <- d$sr$rho; dv <- o$dev[match(d$sr$dev_years, d$years)]
  nb <- sum(d$sr$badj[match(d$sr$dev_years, d$years)])
  nll_r <- if (rho == 0) 0.5 * sum(dv^2) / sigR^2 + nb * log(sigR) else {
    e1 <- dv[1]; ee <- dv[-1] - rho * dv[-length(dv)]
    0.5 * (e1^2 * (1 - rho^2) + sum(ee^2)) / (sigR^2 * (1 - rho^2)) + nb * log(sigR) }
  # random-walk deviations of the recruitment split and the retention inflection (standard normal)
  nll_dev <- 0.5 * sum(pr$rd_dev^2) + 0.5 * sum(pr$ret_dev^2)
  list(index = nll_i, length = nll_l, length_fleet = nll_lf, discard = nll_d, catch = nll_c, equil_catch = nll_eq,
       recruitment = nll_r, devs = nll_dev, q = q, Ipred = Ipred,
       total = nll_i + nll_l + nll_d + nll_c + nll_eq + nll_r + nll_dev)
}

# pool the upper tail of a length composition into its last kept bin (SS3 CompressBins), by sex when stacked
ssa_compress <- function(v, nl, nkeep, two) {
  if (nkeep >= nl) return(v)
  one <- function(w) c(w[seq_len(nkeep - 1)], sum(w[nkeep:nl]))
  if (two) c(one(v[seq_len(nl)]), one(v[nl + seq_len(nl)])) else one(v)
}

ssa_i3 <- function(d, y, s, f) ((y - 1) * d$nseas + (s - 1)) * d$nf + f
# flat year x season x fleet vector to an array
ssa_arr3 <- function(d, v) aperm(array(as.numeric(v), c(d$nf, d$nseas, d$ny)), 3:1)

# ---------------------------------------------------------------------------------------------------------------
# fitting
# ---------------------------------------------------------------------------------------------------------------

# start values (SS3's estimates) and which parameters are estimated (as in SS3)
ssa_start <- function(d) {
  sr <- d$sr; dv <- unname(d$sr$dev_start)
  if (sr$sum0) dv <- dv[-length(dv)]
  list(lnR0 = sr$lnR0, rdev = dv,
       rd_base = d$rd_base, rd_dev = if (!is.null(d$rd_dev)) d$rd_dev$value else numeric(0),
       sel = do.call(rbind, lapply(d$sel, `[[`, "par")),
       ret = do.call(rbind, lapply(seq_len(d$nf), function(f) if (is.null(d$ret[[f]])) c(1, 1) else d$ret[[f]]$par)),
       ret_dev = unlist(lapply(d$ret, function(z) if (is.null(z)) numeric(0) else z$dev_value)),
       lninitF = log(pmax(d$initF$F, 1e-6)), lnF = if (!is.null(d$Fpar)) log(pmax(d$Fpar$F, 1e-6)) else numeric(0))
}
ssa_map <- function(d, pr) {
  m <- list(rd_base = factor(ifelse(d$rd_est, seq_along(d$rd_base), NA)))
  se <- do.call(rbind, lapply(d$sel, `[[`, "est")); m$sel <- factor(ifelse(se, seq_along(se), NA))
  re <- do.call(rbind, lapply(seq_len(d$nf), function(f) if (is.null(d$ret[[f]])) c(FALSE, FALSE) else d$ret[[f]]$est))
  m$ret <- factor(ifelse(re, seq_along(re), NA))
  m
}
ssa_bounds <- function(d) {
  b <- function(lst, w) do.call(rbind, lapply(seq_len(d$nf), function(f) if (is.null(lst[[f]])) c(-Inf, -Inf) else lst[[f]][[w]]))
  list(sel_lo = b(d$sel, "lo"), sel_hi = b(d$sel, "hi"), ret_lo = b(d$ret, "lo"), ret_hi = b(d$ret, "hi"))
}

#' Fit the FLacc seasonal-spatial (ssa) model
#'
#' Fits the season x area x sex x age x length model to the data of a [ss3rep_to_flacc_ssa()] input, by maximum
#' likelihood with RTMB. Estimated, as in SS3: R0, recruitment deviations (early and main, the main ones summing to
#' zero), the recruitment split between areas (base and random-walk deviations), logistic selectivity and retention
#' by fleet (random-walk deviations of the retention inflection), initial F by fleet and season; F by fleet, season
#' and year is solved to take the retained catch (hybrid). Biology is fixed at SS3's estimates.
#' @param d a `flacc_ssa_input`.
#' @param start optional list of start values (default SS3's estimates, see `ssa_start()`); `jitter` > 0 moves them.
#' @param soft_bounds SS3's soft bounds (symmetric beta, SD 0.001) on selectivity and retention parameters.
#' @param se compute standard errors (sdreport) of SSB, recruitment and the ratio to SSB0.
#' @param control passed to `nlminb()`.
#' @param jitter SD of normal noise added to the start values (log scale for positive parameters).
#' @return a list of class `flacc_ssa_fit`: `opt`, `obj`, `report` (the dynamics and likelihood components), `par`.
#' @keywords internal
fit_flacc_ssa <- function(d, start = NULL, soft_bounds = TRUE, se = FALSE, control = list(iter.max = 3000, eval.max = 6000),
                          jitter = 0, newton = 1) {
  t0 <- Sys.time()
  RTMB::TapeConfig(atomic = "enable")
  pr0 <- utils::modifyList(ssa_start(d), start %||% list())
  map <- ssa_map(d, pr0); bd <- ssa_bounds(d)
  if (jitter > 0) {
    pr0$lnR0 <- pr0$lnR0 + stats::rnorm(1, 0, jitter)
    pr0$sel <- pmin(pmax(pr0$sel * exp(stats::rnorm(length(pr0$sel), 0, jitter)), bd$sel_lo + 1e-3), bd$sel_hi - 1e-3)
    pr0$lninitF <- pr0$lninitF + stats::rnorm(length(pr0$lninitF), 0, jitter)
  }
  sbi <- which(!is.na(map$sel)); rbi <- which(!is.na(map$ret))
  f <- function(pr) {
    "[<-" <- RTMB::ADoverload("[<-"); "c" <- RTMB::ADoverload("c")
    o <- ssa_run(d, pr); L <- ssa_nll(d, pr, o)
    sb <- 0 * L$total
    if (soft_bounds) {
      if (length(sbi)) sb <- sb + sum(symbeta_nll(pr$sel[sbi], bd$sel_lo[sbi], bd$sel_hi[sbi], 0.001))
      if (length(rbi)) sb <- sb + sum(symbeta_nll(pr$ret[rbi], bd$ret_lo[rbi], bd$ret_hi[rbi], 0.001))
    }
    SSB <- o$SSB; R <- o$R; SSB0 <- o$SSB0; Bratio <- SSB / SSB0
    nll_catch <- L$catch; RTMB::REPORT(nll_catch)
    nll_index <- L$index; nll_length <- L$length; nll_discard <- L$discard; nll_equil <- L$equil_catch
    nll_recr <- L$recruitment; nll_devs <- L$devs; nll_soft <- sb
    RTMB::REPORT(SSB); RTMB::REPORT(R); RTMB::REPORT(SSB0); RTMB::REPORT(nll_index); RTMB::REPORT(nll_length)
    RTMB::REPORT(nll_discard); RTMB::REPORT(nll_equil); RTMB::REPORT(nll_recr); RTMB::REPORT(nll_devs); RTMB::REPORT(nll_soft)
    Fys <- o$F; Cpred <- o$Cpred; Dpred <- o$Dpred; Ceq <- o$Ceq; dev <- o$dev
    RTMB::REPORT(Fys); RTMB::REPORT(Cpred); RTMB::REPORT(Dpred); RTMB::REPORT(Ceq); RTMB::REPORT(dev)
    rdist <- do.call(rbind, o$rdist); RTMB::REPORT(rdist)
    q <- unlist(L$q); RTMB::REPORT(q)
    nll_length_fleet <- L$length_fleet; RTMB::REPORT(nll_length_fleet)
    if (se) { RTMB::ADREPORT(SSB); RTMB::ADREPORT(Bratio); RTMB::ADREPORT(R) }
    L$total + sb
  }
  obj <- RTMB::MakeADFun(f, pr0, map = map, silent = TRUE)
  lo <- rep(-Inf, length(obj$par)); hi <- rep(Inf, length(obj$par)); nm <- names(obj$par)
  lo[nm == "sel"] <- bd$sel_lo[sbi] + 1e-6; hi[nm == "sel"] <- bd$sel_hi[sbi] - 1e-6
  lo[nm == "ret"] <- bd$ret_lo[rbi] + 1e-6; hi[nm == "ret"] <- bd$ret_hi[rbi] - 1e-6
  lo[nm == "rdev"] <- -5; hi[nm == "rdev"] <- 5
  opt <- stats::nlminb(obj$par, obj$fn, obj$gr, lower = lo, upper = hi, control = control)
  # Newton steps on the free parameters to polish the optimum
  for (i in seq_len(newton)) {
    g <- obj$gr(opt$par); H <- try(stats::optimHess(opt$par, obj$fn, obj$gr), silent = TRUE)
    if (inherits(H, "try-error")) break
    st <- try(solve(H, as.numeric(g)), silent = TRUE); if (inherits(st, "try-error")) break
    p1 <- pmin(pmax(opt$par - st, lo), hi); v1 <- obj$fn(p1)
    if (is.finite(v1) && v1 < opt$objective) { opt$par <- p1; opt$objective <- v1 } else break
  }
  rep <- obj$report(opt$par)
  sdr <- if (se) RTMB::sdreport(obj, opt$par) else NULL
  out <- list(opt = opt, obj = obj, report = rep, sdrep = sdr, par = obj$env$parList(opt$par), data = d,
              maxgrad = max(abs(obj$gr(opt$par))), seconds = as.numeric(difftime(Sys.time(), t0, units = "secs")))
  class(out) <- "flacc_ssa_fit"
  out
}

#' Compare an FLacc ssa fit with SS3
#' @param fit a `flacc_ssa_fit`.
#' @return a data frame by year: SSB and recruitment of both, and their ratio.
#' @keywords internal
flacc_ssa_vs_ss3 <- function(fit) {
  d <- fit$data; r <- fit$report
  data.frame(year = d$years, SSB = as.numeric(r$SSB), SSB_SS3 = d$ss3$SSB$SpawnBio[match(d$years, d$ss3$SSB$Yr)],
             R = as.numeric(r$R), R_SS3 = d$ss3$R$Recruit_0[match(d$years, d$ss3$R$Yr)],
             SSB_ratio = as.numeric(r$SSB) / d$ss3$SSB$SpawnBio[match(d$years, d$ss3$SSB$Yr)],
             R_ratio = as.numeric(r$R) / d$ss3$R$Recruit_0[match(d$years, d$ss3$R$Yr)])
}

# smooth upper limit: identity well below cap, cap above (x - softplus(k (x - cap)) / k)
ssa_cap <- function(x, cap, k = 4) x - log(1 + exp(k * (x - cap))) / k

#' Full report of an FLacc ssa fit
#'
#' Reruns the model at the fitted parameters (plain R) and returns the dynamics and the fits to the data: SSB and
#' recruitment (total and by area), F by fleet, season and year, retained catch and discards (observed and predicted),
#' indices, length compositions (observed and expected), numbers at age by area and sex, and the likelihood components.
#' @param fit a `flacc_ssa_fit` (or a list with `data` and `par`).
#' @return a list.
#' @keywords internal
flacc_ssa_report <- function(fit) {
  d <- fit$data; pr <- fit$par
  o <- ssa_run(d, pr); L <- ssa_nll(d, pr, o)
  yrs <- d$years
  # recruitment by area and SSB by area (start of the spawning season)
  Rk <- t(vapply(seq_len(d$ny), function(y) o$R[y] * o$rdist[[y]], numeric(d$nareas)))
  Sk <- t(vapply(seq_len(d$ny), function(y) vapply(seq_len(d$nareas), function(k)
    sum(o$Nstart[[y]][[d$spawn_seas]][[k]][[1]] * d$fec[[1]]), 0), numeric(d$nareas)))
  key <- expand.grid(fleet = seq_len(d$nf), seas = seq_len(d$nseas), year = yrs)
  catch <- data.frame(year = key$year, seas = key$seas, fleet = d$fleets[key$fleet],
                      F = as.numeric(o$F), obs = as.numeric(aperm(d$C, 3:1)), pred = as.numeric(o$Cpred),
                      disc_pred = as.numeric(o$Dpred))
  disc <- if (!is.null(d$disc)) data.frame(year = yrs[d$disc$y], seas = d$disc$s, fleet = d$fleets[d$disc$f], obs = d$disc$obs,
                                           sd = d$disc$sd, pred = as.numeric(o$Dpred)[ssa_i3(d, d$disc$y, d$disc$s, d$disc$f)]) else NULL
  idx <- do.call(rbind, lapply(names(d$idx), function(nm) { ix <- d$idx[[nm]]
    data.frame(index = nm, year = yrs[ix$y], obs = ix$obs, se = ix$se, pred = as.numeric(L$Ipred[[nm]])) }))
  comps <- lapply(d$comps, function(cm) {
    e <- ssa_compress(ssa_expected_len(d, o, cm, pr), d$nl, cm$nkeep, cm$sexes == 3 && d$nsex == 2)
    list(fleet = d$fleets[cm$f], year = yrs[cm$y], seas = cm$s, part = cm$part, sexes = cm$sexes, N = cm$N,
         obs = cm$obs, exp = e / sum(e), nkeep = cm$nkeep) })
  like <- c(catch = L$catch, equil_catch = L$equil_catch, index = L$index, length = L$length, discard = L$discard,
            recruitment = L$recruitment, devs = L$devs, total = L$total)
  list(years = yrs, SSB = o$SSB, R = o$R, SSB0 = o$SSB0, R0 = o$R0, SSB_area = Sk, R_area = Rk, rdist = do.call(rbind, o$rdist),
       catch = catch, discards = disc, indices = idx, comps = comps, q = unlist(L$q), like = like,
       selL = o$selL, retL = o$retL, Nstart = o$Nstart, dev = o$dev)
}

#' Check the FLacc ssa model at SS3's estimates
#'
#' Runs the FLacc seasonal-spatial model at SS3's parameter estimates (and SS3's F by fleet, season and year for the
#' hybrid fleets) and compares the dynamics and each likelihood component with SS3's: a test that FLacc's structure
#' and likelihood are SS3's.
#' @param d a `flacc_ssa_input` from [ss3rep_to_flacc_ssa()].
#' @param rep the SS3 report the input came from (for SS3's likelihood components).
#' @return a list: `years` (SSB and recruitment of both and their ratio) and `like` (components of both).
#' @keywords internal
flacc_ssa_check <- function(d, rep) {
  pr <- ssa_start(d); o <- ssa_run(d, pr); L <- ssa_nll(d, pr, o)
  lu <- rep$likelihoods_used
  g <- function(k) if (k %in% rownames(lu)) lu[k, "values"] else NA
  like <- data.frame(component = c("Catch", "Equil_catch", "Survey", "Length_comp", "Discard", "Recruitment", "Parm_devs"),
                     FLacc = c(L$catch, L$equil_catch, L$index, L$length, L$discard, L$recruitment, L$devs),
                     SS3 = c(g("Catch"), g("Equil_catch"), g("Survey"), g("Length_comp"), g("Discard"), g("Recruitment"), g("Parm_devs")))
  yrs <- data.frame(year = d$years, SSB = o$SSB, SSB_SS3 = d$ss3$SSB$SpawnBio[match(d$years, d$ss3$SSB$Yr)],
                    R = o$R, R_SS3 = d$ss3$R$Recruit_0[match(d$years, d$ss3$R$Yr)])
  yrs$SSB_ratio <- yrs$SSB / yrs$SSB_SS3; yrs$R_ratio <- yrs$R / yrs$R_SS3
  list(years = yrs, like = like, SSB0 = c(FLacc = o$SSB0, SS3 = d$ss3$SSB0))
}
