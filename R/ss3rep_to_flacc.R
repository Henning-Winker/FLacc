# Stock Synthesis report (r4ss::SS_output()) -> FLacc inputs, and comparison with the SS3 fit.

#' Convert a Stock Synthesis report to FLacc inputs
#'
#' Builds FLacc inputs from a fitted Stock Synthesis model as read by `r4ss::SS_output()` (the
#' `replist`, for example a saved `.rds`), for when the input files are not at hand. The data are
#' taken from the report's data tables, and the biology from SS3's end-year values. This makes the
#' conversion a test of FLacc's structure against SS3 with the same data, data weights and biology:
#'
#' * catch by fishing fleet (`catch`, seasons summed). Catch in numbers is converted with SS3's
#'   retained biomass for that fleet and year (noted);
#' * length compositions from `lendbase` (SS3 sex codes 0-3; whole and retained catch, discards
#'   dropped), as counts `Obs x N` with N the tuned sample size (`Nsamp_adj`, or `Nsamp_DM` under the
#'   Dirichlet-multinomial);
#' * conditional age-at-length from `condbase` and marginal ages from `agedbase` (counts with the
#'   tuned N), with SS3's first ageing error definition (`age_error_mean`, `age_error_sd`);
#' * indices from `cpue` (used points; final SE including any estimated extra SD; units numbers or
#'   biomass; timing from the month);
#' * biology at age by sex from `endgrowth` (M, weight at mid-year for catch and at the start of
#'   the year for SSB, maturity x fecundity), growth (Linf, K, age at L = 0, mean CV of length at
#'   age) from `Growth_Parameters` and `endgrowth`, maturity L50 and slope, weight-length, female
#'   fraction, steepness and sigmaR at their SS3 values;
#' * recruitment deviation years, early deviations and the bias-adjustment ramp;
#' * selectivity by fleet: SS3's own parameters for size patterns 24 (double normal, as
#'   `dsnormal`, `hnormal` or `dsnormalf`) and 1 (logistic), with SS3's fixed parameters fixed;
#'   for fleets with retention and other patterns, the simplest FLicc function that matches SS3's
#'   end-year retained-catch curve within an RMSE of 0.03, else the best; Fleets
#'   whose selectivity equals another fleet's (mirrors) share it for their index.
#'
#' Areas are pooled and seasons summed (catch) or placed at their month (samples). FLacc estimates
#' its own selectivity, F, R0 and recruitment deviations; growth, M and maturity are fixed.
#'
#' @param rep an `r4ss::SS_output()` list, or the path of an `.rds` holding one.
#' @param h_prior `"ss3"` (default): SS3's prior on steepness as it is (a full beta, Pr_type 2, peaks above its mean when
#'   the mean is above the middle of its bounds, so the fit is pulled upward; the notes give the peak). `"logitnormal"`:
#'   a logit-normal prior (FLSRTMB) with SS3's mean and SD, centred at the mean on the estimation scale.
#' @param retention `TRUE` (default): SS3 logistic retention (pattern 1) by fleet, with random-walk deviations of the
#'   inflection, is read into `settings$retention`; retained, discard and whole-catch length samples are kept apart
#'   (discard and whole-catch samples as gears `<fleet>_disc`, `<fleet>_whole` linked to the fleet), and SS3's discard
#'   amounts are fitted (SS3's normal likelihood). `FALSE`: the older approximation (retained lengths read as whole
#'   catch, discards dropped).
#' @param sel how selectivity is set up: `"ss3"` (default) estimates what SS3 estimates and fixes
#'   what SS3 fixes, starting from SS3's values; `"fixed"` fixes every parameter at SS3's values
#'   (isolates differences in structure other than selectivity); `"estimated"` estimates all,
#'   starting from SS3's values. Fleets with size pattern 24 or 1 and no retention take SS3's
#'   parameters directly (see [sel_functions()] for the reduced double-normal forms); fleets with
#'   retention, and other patterns, take the FLicc function matched to SS3's retained-catch curve.
#' @param sel_form `"flicc"` (default): SS3 size patterns 24 and 1 as the FLicc forms (`dsnormal`, `hnormal`,
#'   `dsnormalf`, `logistic`); `"ss3"`: as the SS3 forms in SS3's parameters (`ss3_dnormal`, `ss3_logistic`; see
#'   [sel_functions()]), with SS3's fixed parameters, bounds and random-walk deviations. Age patterns 12 and 20 are always
#'   the SS3 forms.
#' @param nseason use SS3's seasons in the dynamics (catch, F and samples by season) when SS3 has more than one (default);
#'   FALSE collapses them to an annual model.
#' @param comp_error composition likelihood: `"mn"` (default) the multinomial with SS3's effective sample sizes
#'   (`Nsamp_DM` where SS3 uses the Dirichlet-multinomial); `"dm"` the Dirichlet-multinomial as in SS3: input sample
#'   sizes (`Nsamp_adj`), SS3's ln(theta) by fleet as start values, fixed where SS3 fixes them (negative phase).
#'   Without DM parameters in SS3, `"dm"` estimates ln(theta) for every gear with compositions (linear form).
#' @param verbose print the notes.
#' @return a list of class `flacc_ss3` as [ss3_to_flacc()], plus `ss3`: SS3's SSB, SSB0,
#'   recruitment and F by year for comparison ([flacc_vs_ss3()]).
#' @export
ss3rep_to_flacc <- function(rep, nseason = TRUE, sel = c("ss3", "fixed", "estimated"), sel_form = c("flicc", "ss3"),
                            comp_error = c("mn", "dm"), retention = TRUE, h_prior = c("ss3", "logitnormal"), verbose = TRUE) {
  sel <- match.arg(sel); sel_form <- match.arg(sel_form); comp_error <- match.arg(comp_error); h_prior <- match.arg(h_prior)
  if (is.character(rep)) rep <- readRDS(rep)
  notes <- character(0); note <- function(...) notes <<- c(notes, paste0(...))
  years <- rep$startyr:rep$endyr; ny <- length(years)
  fnames <- rep$FleetNames; ftype <- rep$fleet_type
  fish <- which(ftype %in% c(1, 2)); surv <- which(ftype == 3)
  nsex <- if (rep$nsexes == 2) 2 else 1
  nse <- if (isTRUE(nseason)) rep$nseasons else 1
  if (rep$nareas > 1) note("areas (", rep$nareas, "): pooled")
  if (rep$nseasons > 1 && nse == 1) note("seasons (", rep$nseasons, "): catch summed; samples at their month")
  # catch
  ct <- rep$catch; ct <- ct[ct$Yr %in% years & ct$Fleet %in% fish, ]
  cu <- rep$catch_units %||% rep(1, length(fnames))
  ct$cb <- ifelse(cu[ct$Fleet] == 2, ct$ret_bio, ct$Obs)
  for (f in unique(ct$Fleet[cu[ct$Fleet] == 2])) note("fleet ", fnames[f], ": catch in numbers converted with SS3's retained biomass")
  fish <- fish[fish %in% ct$Fleet[ct$cb > 0]]
  catch <- FLCore::FLQuants(stats::setNames(lapply(fish, function(f) {
    d <- ct[ct$Fleet == f, ]
    q <- FLCore::FLQuant(0, dimnames = list(age = "all", year = years, season = seq_len(nse)))
    for (i in seq_len(nrow(d))) {
      s <- if (nse > 1) d$Seas[i] else 1
      q[, as.character(d$Yr[i]), , s] <- q[, as.character(d$Yr[i]), , s] + d$cb[i]
    }
    q
  }), fnames[fish]))
  catch_se <- stats::median(rep$catch_se[fish], na.rm = TRUE)
  # tuned sample size column
  ncol_n <- function(d) {
    if (comp_error == "dm") return(d$Nsamp_adj)   # input sample sizes; the DM's theta weights them
    if ("Nsamp_DM" %in% names(d) && any(is.finite(d$Nsamp_DM))) ifelse(is.finite(d$Nsamp_DM), d$Nsamp_DM, d$Nsamp_adj)
    else if ("DM_effN" %in% names(d) && any(is.finite(d$DM_effN))) ifelse(is.finite(d$DM_effN), d$DM_effN, d$Nsamp_adj)   # older r4ss
    else d$Nsamp_adj
  }
  # length compositions
  # length grid: SS3's population bins when they extend beyond the data bins (SS3 accumulates the expected
  # composition outside the data bins into the first and last data bin; here through the tail pooling below)
  lbin <- rep$lbins
  lpop <- rep$lbinspop
  inner <- lpop[lpop >= min(lbin) - 1e-6 & lpop <= max(lbin) + 1e-6]
  comp_bins <- NULL; sel_minL <- NULL
  if (length(lpop) > length(lbin) && !anyNA(match(round(lbin, 4), round(lpop, 4)))) {   # data bins among the pop bins
    if (length(inner) != length(lbin)) comp_bins <- lbin    # wider data bins: pop bins pooled into them (settings$comp_bins)
    note("length grid: SS3's population bins (", signif(min(lpop), 3), "-", max(lpop), "); the data bins (", min(lbin), "-", max(lbin),
         if (!is.null(comp_bins)) ", some wider than the population bins" else "", ") take the expected numbers outside them, as in SS3")
    lbin <- lpop
    sel_minL <- if (length(rep$lbins) > 1) rep$lbins[1] + (rep$lbins[2] - rep$lbins[1]) / 2 else NULL   # SS3's small-fish rule
  }
  nlb <- length(lbin)
  lb <- rep$lendbase
  lb <- if (is.null(lb) || !nrow(lb)) data.frame() else lb[!is.na(lb$Yr) & lb$Yr %in% years, ]
  ack <- intersect(c("Fleet", "Yr", "Seas", "Month", "Part", "Sexes", "Ageerr", "Lbin_lo"), names(lb))
  acl <- ss3_addtocomp(lb, ack, ss3_info_add(rep$len_data_info %||% rep$Length_comp_error_controls, rep$FleetNames)); lb <- acl$d
  # SS3 logistic retention (pattern 1) by fleet: inflection, width, asymptote (logit), discard mortality, deviations
  ret_ss3 <- list(); p <- rep$parameters
  if (retention) for (f in fish) {
    lab <- function(x) paste0(x, "_", fnames[f], "(", f, ")")
    ii <- match(lab("Retain_L_infl"), p$Label); iw <- match(lab("Retain_L_width"), p$Label)
    if (is.na(ii) || is.na(iw)) next
    ia <- match(lab("Retain_L_asymptote_logit"), p$Label)
    asym <- if (is.na(ia) || p$Value[ia] > 20) 1 else stats::plogis(p$Value[ia])
    im <- match(lab("Retain_L_maleoffset"), p$Label)
    if (!is.na(im) && abs(p$Value[im]) > 1e-8) note("fleet ", fnames[f], ": SS3 male retention offset ", signif(p$Value[im], 3), " not represented")
    idm <- match(lab("DiscMort_L_infl"), p$Label)
    if (!is.na(idm)) note("fleet ", fnames[f], ": SS3 discard mortality at length not represented (all discards die)")
    dvl <- which(startsWith(p$Label, paste0(lab("Retain_L_infl"), "_DEV")) & grepl("_DEV(rwalk|add|mult)_[0-9]+$", p$Label))
    dev <- NULL
    if (length(dvl)) {
      dse <- p$Value[match(paste0(lab("Retain_L_infl"), "_dev_se"), p$Label)]
      dev <- list(years = as.integer(sub(".*_", "", p$Label[dvl])), se = if (is.finite(dse)) dse else 1,
                  rw = grepl("rwalk", p$Label[dvl[1]]), start = p$Value[dvl])
      dev$start <- dev$start[dev$years %in% years]; dev$years <- dev$years[dev$years %in% years]
      if (!length(dev$years)) dev <- NULL
    }
    est <- c(isTRUE(p$Phase[ii] > 0), isTRUE(p$Phase[iw] > 0))
    ret_ss3[[fnames[f]]] <- list(infl = p$Value[ii], width = p$Value[iw], asym = asym, dmort = 1, est = est, dev = dev)
    note("fleet ", fnames[f], ": SS3 retention (inflection ", round(p$Value[ii], 2), ", width ", round(p$Value[iw], 2),
         if (!is.null(dev)) paste0("; ", if (dev$rw) "random walk" else "deviations", " ", paste(range(dev$years), collapse = "-")), ")")
  }
  rfl <- names(ret_ss3)
  # gear of each length sample: retained (and whole catch of fleets without retention) under the fleet's name;
  # discards and whole catch of retention fleets as linked gears
  if (nrow(lb)) {
    fn_r <- fnames[lb$Fleet]; isr <- fn_r %in% rfl
    if (any(lb$Part == 1 & !isr)) { note("discard length compositions of fleets without SS3 retention dropped"); lb <- lb[!(lb$Part == 1 & !isr), ]; fn_r <- fnames[lb$Fleet]; isr <- fn_r %in% rfl }
    if (!retention && any(lb$Part == 2)) note("retained-catch length compositions read as whole catch (retention = FALSE)")
    lb$gear <- ifelse(isr & lb$Part == 1, paste0(fn_r, "_disc"), ifelse(isr & lb$Part == 0, paste0(fn_r, "_whole"), fn_r))
  }
  if (nrow(lb)) {
    lb$N <- lb$Obs * ncol_n(lb)
    if (comp_error == "mn" && "Nsamp_DM" %in% names(lb) && any(is.finite(lb$Nsamp_DM))) note("Dirichlet-multinomial in SS3: its effective sample sizes used with the multinomial")
    lb$unit <- if (nsex == 1) "U" else ifelse(lb$Sexes == 0, "U", ifelse(lb$Sex == 1, "F", "M"))
  }
  lfd <- list(); timing <- list(); link_gears <- character(0)
  for (gn in if (nrow(lb)) unique(lb$gear[order(lb$Fleet, lb$Part)]) else character(0)) {   # none for age-only reports
    d <- lb[lb$gear == gn, ]; f <- d$Fleet[1]
    un <- intersect(c("F", "M", "U"), unique(d$unit))
    a <- array(0, c(nlb, ny, length(un)), dimnames = list(len = lbin, year = years, unit = un))
    ii <- cbind(match(d$Bin, lbin), match(d$Yr, years), match(d$unit, un))
    ok <- stats::complete.cases(ii)
    for (k in which(ok)) a[ii[k, 1], ii[k, 2], ii[k, 3]] <- a[ii[k, 1], ii[k, 2], ii[k, 3]] + d$N[k]
    dn <- dimnames(a)
    lfd[[gn]] <- FLCore::FLQuant(array(a, c(dim(a), 1, 1, 1)), dimnames = list(len = dn$len, year = dn$year, unit = dn$unit), units = "cm")
    timing[[gn]] <- if (!f %in% surv) "continuous" else if (length(unique(d$Month)) > 1) {   # survey month by year
      mo <- stats::aggregate(Month ~ Yr, d, function(m) m[1]); data.frame(year = mo$Yr, tau = (mo$Month - 1) / 12)
    } else (d$Month[1] - 1) / 12
    if (gn != fnames[f]) link_gears <- c(link_gears, gn)
  }
  # a retention fleet whose samples are all discards or whole catch still needs its own gear (its selectivity)
  for (g in rfl) if (!g %in% names(lfd) && any(paste0(g, c("_disc", "_whole")) %in% names(lfd))) {
    lfd[[g]] <- lfd[[intersect(paste0(g, c("_whole", "_disc")), names(lfd))[1]]] * 0; timing[[g]] <- "continuous" }
  # gears with SS3 age-based selectivity (age patterns 12, 20) and no length data: empty length compositions on SS3's
  # population bins, so they are gears with selectivity at age (catch, indices and age compositions)
  lbz <- if (nrow(lb)) lbin else rep$lbinspop
  ab0 <- rep$agedbase; cpf <- if (!is.null(rep$cpue)) unique(rep$cpue$Fleet) else integer(0)
  for (f in seq_along(fnames)) {
    if (fnames[f] %in% names(lfd) || is.null(ss3_sel_age(rep$parameters, fnames[f], f))) next
    used <- f %in% fish || f %in% cpf || (!is.null(ab0) && f %in% ab0$Fleet)
    if (!used) next
    lfd[[fnames[f]]] <- FLCore::FLQuant(0, dimnames = list(len = lbz, year = years, unit = "U"), units = "cm")
    mo <- c(if (!is.null(ab0)) ab0$Month[ab0$Fleet == f], if (!is.null(rep$cpue)) rep$cpue$Month[rep$cpue$Fleet == f])
    timing[[fnames[f]]] <- if (f %in% surv) (stats::median(mo) - 1) / 12 else "continuous"
    note("fleet ", fnames[f], ": no length data; selectivity at age (SS3 age pattern)")
  }
  gears <- setdiff(names(lfd), link_gears)
  # selectivity shape and mirrors from SS3's end-year length selectivity
  # selectivity of the retained catch (SS3 "Keep" = size selectivity x retention), as FLacc fits retained catch
  ss_all <- rep$sizeselex
  ss <- ss_all[ss_all$Factor == "Lsel" & ss_all$Sex == 1, ]
  kp <- ss_all[ss_all$Factor == "Keep" & ss_all$Sex == 1, ]
  lcols <- which(!is.na(suppressWarnings(as.numeric(names(ss)))))
  selcurve <- function(f, keep = TRUE) {
    d <- if (keep && f %in% kp$Fleet) kp[kp$Fleet == f & kp$Yr <= rep$endyr, ] else ss[ss$Fleet == f & ss$Yr <= rep$endyr, ]
    if (!nrow(d)) return(NULL)
    as.numeric(d[which.max(d$Yr), lcols])
  }
  as_ <- rep$ageselex; as_ <- if (!is.null(as_)) as_[as_$Factor == "Asel" & as_$Sex == 1, ] else NULL
  acols <- if (!is.null(as_)) which(!is.na(suppressWarnings(as.numeric(names(as_))))) else integer(0)
  agecurve <- function(f) {
    if (is.null(as_)) return(NULL)
    d <- as_[as_$Fleet == f & as_$Yr <= rep$endyr, ]
    if (!nrow(d)) return(NULL)
    as.numeric(d[which.max(d$Yr), acols])
  }
  sel_fun <- c(); sel_ss3 <- list(); sel_rmse <- c(); sel_fix <- list(); sel_src <- c()
  Ls <- as.numeric(names(ss)[lcols])
  linf_ref <- max(rep$Growth_Parameters$Linf)
  binw <- stats::median(diff(rep$lbinspop))
  sel_tv <- list(); sel_devs <- list(); sel_bnd <- list(); sel_sex <- list(); sel_sb <- list()
  for (g in gears) {
    f <- match(g, fnames)
    sa <- ss3_sel_age(rep$parameters, g, f)
    if (!is.null(sa)) {
      sel_fun[g] <- sa$sel_fun; sel_ss3[[g]] <- sa$pars; sel_fix[[g]] <- sa$pars[sa$fixed]; sel_src[g] <- "SS3 age parameters"
      if (all(is.finite(unlist(sa$bounds)))) sel_bnd[[g]] <- sa$bounds
      if (any(is.finite(sa$symbeta))) sel_sb[[g]] <- sa$symbeta
      ac <- agecurve(f); y0 <- if (!is.null(as_)) min(as_$Yr[as_$Fleet == f]) else NA
      a1 <- if (!is.null(as_)) as.numeric(as_[as_$Fleet == f & as_$Yr == y0, acols][1, ]) else NULL
      sel_rmse[g] <- if (!is.null(a1)) sqrt(mean((sel_flacc(0:rep$accuage, sa$sel_fun, sa$pars) - a1)^2)) else NA
      if (length(sa$tv)) { sel_tv[[g]] <- sa$tv; sel_devs[[g]] <- sa$devs
        note("fleet ", g, ": SS3 time variation (deviations or blocks) on ", paste(names(sa$devs), collapse = ", "), " (", paste(range(sa$tv[[1]]$years), collapse = "-"), ")") }
      next
    }
    sc <- selcurve(f); sl <- selcurve(f, keep = FALSE)
    if (g %in% rfl) sc <- sl          # retention modelled: SS3's whole-catch (size) selectivity
    retained <- !(g %in% rfl) && !is.null(sl) && max(abs(sl - sc)) > 0.05
    sz <- if (sel_form == "ss3" && !retained) ss3_sel_age(rep$parameters, g, f, "size") else NULL
    if (!is.null(sz)) {
      sel_fun[g] <- sz$sel_fun; sel_ss3[[g]] <- sz$pars; sel_fix[[g]] <- sz$pars[sz$fixed]; sel_src[g] <- "SS3 size parameters"
      if (all(is.finite(unlist(sz$bounds)))) sel_bnd[[g]] <- sz$bounds
      if (any(is.finite(sz$symbeta))) sel_sb[[g]] <- sz$symbeta
      # SS3 sex offsets of the double normal (male offsets from the female curve, or female offsets from the male one)
      so <- if (nsex == 2 && sz$sel_fun == "ss3_dnormal") ss3_sel_offsets(rep$parameters, g, f) else NULL
      if (!is.null(so)) { sel_sex[[g]] <- so
        note("fleet ", g, ": SS3 ", if (so$sex == "M") "male" else "female", " selectivity offsets (", paste(round(so$off, 3), collapse = ", "), ")") }
      cf <- sel_flacc(Ls, sz$sel_fun, sz$pars)
      if (!is.null(so) && so$sex == "F") cf <- so$off[5] * ss3_dnormal(Ls, sz$pars + c(so$off[1], 0, so$off[2], so$off[3], 0, so$off[4]))
      sel_rmse[g] <- sqrt(mean((cf - sc)^2))   # against SS3's female curve, at SS3's bin midpoints (sizeselex)
      if (length(sz$tv)) { sel_tv[[g]] <- sz$tv; sel_devs[[g]] <- sz$devs }
      next
    }
    dm <- if (!retained) ss3_sel_direct(rep$parameters, g, f, max(Ls), binw) else NULL
    if (!is.null(dm)) {
      sel_fun[g] <- dm$sel_fun; sel_ss3[[g]] <- dm$pars; sel_fix[[g]] <- dm$pars[dm$fixed]; sel_src[g] <- "SS3 parameters"
      sel_rmse[g] <- sqrt(mean((sel_flacc(Ls, dm$sel_fun, dm$pars) - sc / max(sc))^2))
      for (n in dm$notes) note("fleet ", g, ": ", n)
    } else {
      if (retained) note("fleet ", g, ": retention in SS3; selectivity matched to the retained catch, dead discards not removed")
      fitc <- ss3_sel_match(Ls, sc / max(sc), linf_ref)
      sel_fun[g] <- fitc$sel_fun; sel_ss3[[g]] <- fitc$pars; sel_rmse[g] <- fitc$rmse; sel_src[g] <- "matched curve"
      if (fitc$rmse > 0.05) note("fleet ", g, ": SS3 length selectivity matched by ", fitc$sel_fun, " with RMSE ", round(fitc$rmse, 3))
    }
    ac <- agecurve(f)
    if (!is.null(ac) && min(ac[-1]) < 0.99) note("fleet ", g, ": age-based selectivity in SS3 not represented")
  }
  # gears with length data and no SS3 selectivity parameters whose curve equals another gear's in every year (SS3
  # mirror, size pattern 5 / 15): the gear takes the source gear's selectivity (settings$sel_mirror), its own form fixed
  cfy <- function(ff) { d <- ss_all[ss_all$Factor == "Lsel" & ss_all$Fleet == ff & ss_all$Yr <= rep$endyr, ]
    if (!nrow(d)) NULL else as.matrix(d[order(d$Sex, d$Yr), lcols]) }
  sel_mir <- list()
  for (g in names(sel_src)[sel_src == "matched curve"]) {
    a <- cfy(match(g, fnames)); if (is.null(a)) next
    for (h in setdiff(names(sel_src)[sel_src != "matched curve"], g)) {
      b <- cfy(match(h, fnames))
      if (!is.null(b) && identical(dim(a), dim(b)) && max(abs(a - b)) < 1e-4) { sel_mir[[g]] <- h; break }
    }
    if (!is.null(sel_mir[[g]])) {
      h <- sel_mir[[g]]; sel_fun[g] <- sel_fun[[h]]; sel_ss3[[g]] <- sel_ss3[[h]]; sel_fix[[g]] <- sel_ss3[[h]]; sel_src[g] <- paste("mirror of", h)
      note("fleet ", g, ": selectivity mirrors ", h, " (SS3 mirror): the source's curve")
    }
  }
  # linked sample gears (discards, whole catch of retention fleets): predicted through their fleet; their own
  # selectivity parameters are not used (mapped off in fit_flacc), the form is the fleet's
  comp_fleet <- list(); comp_part <- list()
  for (gn in link_gears) {
    pf <- sub("_(disc|whole)$", "", gn); sel_fun[gn] <- sel_fun[[pf]]; sel_ss3[[gn]] <- sel_ss3[[pf]]
    comp_fleet[[gn]] <- pf; comp_part[[gn]] <- if (grepl("_disc$", gn)) "discard" else "total"
  }
  for (g in rfl) if (g %in% gears) comp_part[[g]] <- "retained"
  # catch fleets without length data whose selectivity mirrors a gear's (SS3 size pattern 5; same curve for both
  # sexes): their catch is added to that gear's fleet (the same dynamics as two fleets with one selectivity)
  f_merged <- list()
  for (f in fish) {
    nm <- fnames[f]; if (nm %in% gears) next
    cf <- function(ff, sx) { d <- ss_all[ss_all$Factor == "Lsel" & ss_all$Fleet == ff & ss_all$Sex == sx & ss_all$Yr <= rep$endyr, ]
      if (!nrow(d)) NULL else as.numeric(d[which.max(d$Yr), lcols]) }
    mir <- NA
    for (g in gears) { ok <- TRUE
      for (sx in seq_len(nsex)) { a <- cf(f, sx); b <- cf(match(g, fnames), sx); if (is.null(a) || is.null(b) || max(abs(a - b)) > 1e-4) ok <- FALSE }
      if (ok) { mir <- g; break } }
    if (is.na(mir)) next
    catch[[mir]] <- catch[[mir]] + catch[[nm]]; catch <- catch[setdiff(names(catch), nm)]; fish <- setdiff(fish, f)
    f_merged[[nm]] <- c(from = f, to = match(mir, fnames))
    note("fleet ", nm, ": no length data, selectivity mirrors ", mir, " (SS3 pattern 5): catch added to ", mir)
  }
  # indices
  cp <- rep$cpue; indices <- list(); index.sel <- c(); index.units <- c(); index.time <- c(); xsd <- list()
  idist <- list(); qpow <- character(0); qpow_start <- list()
  if (!is.null(cp) && nrow(cp)) {
    cp <- cp[cp$Yr %in% years & cp$Use > 0, ]
    su <- rep$survey_units; se_type <- rep$survey_error
    for (f in sort(unique(cp$Fleet))) {
      nm <- fnames[f]; d <- stats::aggregate(cbind(Obs, SE, Month) ~ Yr, cp[cp$Fleet == f, ], mean)
      if (su[f] == 2) { note("index ", nm, " in F units ignored"); next }
      if (se_type[f] > 0) { idist[[nm]] <- se_type[f]; note("index ", nm, ": Student's t with ", se_type[f], " df (SS3 error type)") }
      else if (se_type[f] == -1) { idist[[nm]] <- "normal"; note("index ", nm, ": normal error (SS3 error type -1)") }
      else if (se_type[f] != 0) note("index ", nm, ": error type ", se_type[f], " read as lognormal")
      # SS3 Q power (link 3): Q_power parameter estimated
      ipw <- which(p$Label == paste0("Q_power_", nm, "(", f, ")"))
      if (length(ipw) == 1) { qpow <- c(qpow, nm); qpow_start[[nm]] <- p$Value[ipw]
        note("index ", nm, ": SS3 Q power, I = q x^(1 + c), c ", round(p$Value[ipw], 3), if (isTRUE(p$Phase[ipw] > 0)) " (estimated)" else " (fixed)") }
      # SS3 extra SD (Q_extraSD) estimated: input SE here, the extra SD estimated in FLacc (SS3's additive form)
      ixs <- which(p$Label == paste0("Q_extraSD_", nm, "(", f, ")"))
      xsd_est <- length(ixs) == 1 && isTRUE(p$Phase[ixs] > 0)
      if (xsd_est) {
        # input SE: SS3's SE_input, or (older reports) the final SE less the extra SD (SS3 adds it to the SE)
        if ("SE_input" %in% names(cp)) { d2 <- stats::aggregate(SE_input ~ Yr, cp[cp$Fleet == f, ], mean); d$SE <- d2$SE_input[match(d$Yr, d2$Yr)] }
        else d$SE <- pmax(d$SE - p$Value[ixs], 1e-4)
        xsd[[nm]] <- c(value = p$Value[ixs], lo = p$Min[ixs], hi = p$Max[ixs])
      }
      indices[[nm]] <- data.frame(year = d$Yr, value = d$Obs, se = d$SE)
      if (length(unique(d$Month)) > 1) indices[[nm]]$tau <- (d$Month - 1) / 12    # survey month by year
      index.units[nm] <- if (su[f] == 0) "numbers" else "biomass"
      index.time[nm] <- (stats::median(d$Month) - 1) / 12
      # SS3 special surveys (units 30-34): model quantities without selectivity
      if (su[f] %in% 30:34) { index.sel[nm] <- c("30" = "SSB", "31" = "rdev", "32" = "SSBrdev", "33" = "R", "34" = "dep")[[as.character(su[f])]]
        note("index ", nm, ": SS3 special survey ", su[f], " (index.sel \"", index.sel[[nm]], "\")"); next }
      ac <- agecurve(f)
      if (!is.null(ac) && ac[1] > 0.5 && all(ac[-1] < 0.01)) { index.sel[nm] <- "R"; next }
      if (nm %in% gears) { index.sel[nm] <- nm; next }
      sc <- selcurve(f); mir <- NA
      if (!is.null(sc)) for (g in gears) { sg <- selcurve(match(g, fnames)); if (!is.null(sg) && max(abs(sg - sc)) < 1e-4) { mir <- g; break } }
      if (!is.na(mir)) index.sel[nm] <- mir else { index.sel[nm] <- "B"; note("index ", nm, ": no length data or mirror; fitted to total biomass") }
    }
  }
  # biology
  eg <- rep$endgrowth; eg <- eg[eg$Seas == 1, ]
  gpar <- rep$Growth_Parameters
  sexes <- if (nsex == 2) c(F = 1, M = 2) else c(U = 1)
  tmax <- rep$accuage
  at_age <- list(); lh <- list(); cv_ages <- NULL
  for (sx in names(sexes)) {
    e <- eg[eg$Sex == sexes[[sx]], ]; e <- e[e$Morph == min(e$Morph), ]; e <- e[order(e$int_Age), ]
    g <- gpar[gpar$Sex == sexes[[sx]], ][1, ]
    if (!is.finite(g$Linf)) {
      # no growth row for this sex (e.g. morph-specific output): von Bertalanffy fitted to SS3's mean length at age
      vb <- function(q) sum((q[1] * (1 - exp(-q[2] * (e$Age_Mid - q[3]))) - e$Len_Mid)^2)
      q <- stats::optim(c(max(e$Len_Mid) * 1.1, 0.2, 0), vb)$par
      g <- gpar[1, ]; g$Linf <- q[1]; g$K <- q[2]; g$A_a_L0 <- q[3]
      note("growth of sex ", sx, ": von Bertalanffy fitted to SS3 mean length at age (Linf ", round(q[1], 1), ", K ", round(q[2], 3), ")")
    }
    mat <- if (sx == "M") rep(0, nrow(e)) else e[["Mat*Fecund"]] / pmax(e$Wt_Beg, 1e-12)
    at_age[[sx]] <- list(M = e$M, wt = e$Wt_Beg, mat = pmin(pmax(mat, 0), 1), cwt = e$Wt_Mid)
    # SS3 growth other than von Bertalanffy from L at A1 (age-specific K, Richards), or a VB that does not give SS3's
    # mean length at age: SS3's mean length and SD at age (start and middle of the year) as the growth of the length keys
    gm <- rep$GrowthModel_option %||% 1
    vbL <- g$Linf * (1 - exp(-g$K * (e$Age_Mid - g$A_a_L0)))
    rel <- max(abs(vbL / e$Len_Mid - 1)[e$int_Age >= 1], na.rm = TRUE)
    if (!isTRUE(gm == 1) || !is.finite(rel) || rel > 0.01) {
      at_age[[sx]]$laa <- list(beg = e$Len_Beg, mid = e$Len_Mid, sd_beg = e$SD_Beg, sd_mid = e$SD_Mid)
      # SS3 growth option 1 with its parameters: exact lengths and SDs at any time of the year (survey months), where
      # they reproduce SS3's lengths at the start and middle of the year
      cvt <- rep$growthCVtype %||% ""
      if (isTRUE(gm == 1) && all(is.finite(c(g$L_a_A1, g$A1, g$K, g$Linf, g$CVmin, g$CVmax))) && cvt %in% c("CV=f(LAA)", "CV=f(A)")) {
        L2 <- if (is.finite(g$L_a_A2 %||% NA)) g$L_a_A2 else g$Linf; A2 <- min(g$A2 %||% tmax, tmax)
        g3 <- list(Lmin = rep$lbinspop[1], L1 = g$L_a_A1, A1 = g$A1, Linf = g$Linf, K = g$K, CVmin = g$CVmin, CVmax = g$CVmax,
                   L2 = L2, A2 = A2, cvtype = if (cvt == "CV=f(A)") "age" else "length")
        a3 <- e$int_Age; ok3 <- a3 < max(a3) & a3 >= 0
        f3 <- function(x) ifelse(x >= g3$A1, g3$Linf + (g3$L1 - g3$Linf) * exp(-g3$K * (x - g3$A1)), g3$Lmin + (g3$L1 - g3$Lmin) * x / g3$A1)
        err <- max(abs(c(f3(a3) / e$Len_Beg, f3(a3 + 0.5) / e$Len_Mid)[c(ok3, ok3)] - 1), na.rm = TRUE)
        if (is.finite(err) && err < 1e-3) {
          at_age[[sx]]$laa$ss3 <- g3
          note("growth of sex ", sx, ": SS3 growth (L1 at A1, K, Linf; ", cvt, ") at the exact sampling times (plus group: SS3's values interpolated)")
        }
      }
      note("growth of sex ", sx, ": SS3's mean length and SD at age (start and middle of the year) used for the length keys",
           " (SS3 growth option ", gm, "; von Bertalanffy differs by up to ", round(100 * rel), "%)")
    }
    # SS3's mean length at age of each settlement morph (for settlement groups whose growth is SS3's laa)
    if ("Settlement" %in% names(eg)) {
      ea <- eg[eg$Sex == sexes[[sx]], ]; sset <- sort(unique(ea$Settlement))
      if (length(sset) > 1) at_age[[sx]]$laa_set <- stats::setNames(lapply(sset, function(k) {
        e2 <- ea[ea$Settlement == k, ]; e2 <- e2[e2$Morph == min(e2$Morph), ]; e2 <- e2[order(e2$int_Age), ]
        list(beg = e2$Len_Beg, mid = e2$Len_Mid, sd_beg = e2$SD_Beg, sd_mid = e2$SD_Mid) }), sset)
    }
    # CV young / old at A1 / A2 (Growth_Parameters CVmin, CVmax), else the mean CV at age
    cv1 <- g$CVmin %||% NA; cv2 <- g$CVmax %||% NA
    # SS3 CV_Growth_Pattern 2 and 3 give the SD (cm) at A1 / A2, not the CV
    cvtype <- rep$growthCVtype %||% ""
    if (is.finite(cv1) && is.finite(cv2) && (grepl("SD", cvtype) || max(cv1, cv2) > 1)) {
      cv1 <- cv1 / g$L_a_A1; cv2 <- cv2 / g$L_a_A2
      note("SS3 gives the SD of length at A1 / A2 (", cvtype, "): converted to CV ", signif(cv1, 3), " / ", signif(cv2, 3))
    }
    if (!is.finite(cv1) || !is.finite(cv2)) cv1 <- cv2 <- mean((e$SD_Mid / e$Len_Mid)[e$int_Age >= 1])
    if (abs(cv1 - cv2) > 1e-6) cv_ages <- c(g$A1 %||% 1, min(g$A2 %||% max(e$int_Age), max(e$int_Age)))
    lh[[sx]] <- c(linf = g$Linf, k = g$K, t0 = g$A_a_L0, M = mean(e$M[e$int_Age >= 1]), a = g$WtLen1, b = g$WtLen2,
                  cvl = cv1, cvl_old = cv2, L50 = gpar$Mat1[1], L95 = gpar$Mat1[1] - log(19) / gpar$Mat2[1])
  }
  if (length(unique(round(at_age[[1]]$M[-1], 4))) > 1) note("M varies with age in SS3: M at age used")
  p <- rep$parameters; pv <- function(lab, d = NA) { r <- match(lab, p$Label); if (is.na(r)) d else p$Value[r] }
  h <- pv("SR_BH_steep", 0.8); sigR <- pv("SR_sigmaR", 0.6)
  if (!rep$SRRtype %in% c(3, 6, 7)) note("stock-recruitment type ", rep$SRRtype, ": read as Beverton-Holt")
  lh[[1]] <- c(lh[[1]], s = h, sigR = sigR, tmax = tmax)
  lhpar <- if (nsex == 2) list(F = lh$F, M = lh$M) else lh[[1]]
  aa <- if (nsex == 2) at_age else at_age[[1]]
  ffem <- pv("FracFemale_GP_1", 0.5)
  # ages
  AE <- NULL; alk <- NULL; caa <- NULL; st_alk_joint <- FALSE
  agebin <- rep$agebins
  cb <- rep$condbase; ab <- rep$agedbase
  aca <- list(add = numeric(0))
  if (!is.null(ab) && nrow(ab)) { ab <- ab[!is.na(ab$Yr), ]
    aca <- ss3_addtocomp(ab, intersect(c("Fleet", "Yr", "Seas", "Month", "Part", "Sexes", "Ageerr", "Lbin_lo"), names(ab)),
                         ss3_info_add(rep$age_data_info %||% rep$Age_comp_error_controls, rep$FleetNames)); ab <- aca$d }
  if (!length(aca$add)) { ka <- ss3_info_add(rep$age_data_info %||% rep$Age_comp_error_controls, rep$FleetNames)   # age-at-length only
    if (!is.null(ka)) aca$add <- ka }
  have_cb <- !is.null(cb) && any(!is.na(cb$Yr)); have_ab <- !is.null(ab) && any(!is.na(ab$Yr))
  if (have_cb || have_ab) {
    am <- rep$age_error_mean; asd <- rep$age_error_sd
    ages_m <- 0:tmax
    # the ageing error definition the age data use (most rows; SS3 column Ageerr)
    ae_used <- c(if (have_cb) cb$Ageerr[!is.na(cb$Yr)], if (have_ab) ab$Ageerr[!is.na(ab$Yr)])
    ae_def <- if (length(ae_used)) as.integer(names(which.max(table(abs(ae_used))))) else 1L
    ae_def <- min(max(ae_def, 1L), ncol(asd) - 1L)
    sdv <- asd[[ae_def + 1]][seq_along(ages_m)]; mnv <- am[[ae_def + 1]][seq_along(ages_m)]
    AE <- ageing_error(ages_m, sd = ifelse(sdv <= 0.01, 0, sdv), bias = mnv - ages_m - 0.5)
    ae_defs <- sort(unique(pmin(pmax(abs(ae_used), 1L), ncol(asd) - 1L)))
    multi_ae <- length(ae_defs) > 1
    if (multi_ae) {
      # ageing error by observation (SS3 Ageerr of each age observation), e.g. year-specific definitions
      AE <- stats::setNames(lapply(ae_defs, function(k) {
        sv <- asd[[k + 1]][seq_along(ages_m)]; mv <- am[[k + 1]][seq_along(ages_m)]
        ageing_error(ages_m, sd = ifelse(sv <= 0.01, 0, sv), bias = mv - ages_m - 0.5) }), paste0("ae", ae_defs))
      note("ageing error by observation: ", length(ae_defs), " SS3 definitions used by the age data")
    } else if ((rep$N_ageerror_defs %||% 1) > 1)
      note("ageing error definition ", ae_def, " used (the one the age data use; SS3 has ", rep$N_ageerror_defs %||% 1, ")")
    aecol <- function(d) if (multi_ae) paste0("ae", pmin(pmax(abs(d$Ageerr), 1L), ncol(asd) - 1L)) else rep(NA_character_, nrow(d))
    sexcol <- function(d) if (nsex == 1) rep("U", nrow(d)) else ifelse(d$Sexes == 0, "U", ifelse(d$Sex == 1, "F", "M"))
    if (have_cb) {
      d <- cb[!is.na(cb$Yr) & cb$Yr %in% years & cb$Part != 1, ]
      alk <- data.frame(gear = fnames[d$Fleet], year = d$Yr, sex = sexcol(d), age = d$Bin, len = d$Lbin_lo,
                        n = d$Obs * ncol_n(d), ae = aecol(d), stringsAsFactors = FALSE)
      alk$ae[is.na(alk$ae)] <- ""
      alk <- stats::aggregate(n ~ gear + year + sex + age + len + ae, alk, sum); alk <- alk[alk$n > 0, ]
      alk$ae[alk$ae == ""] <- NA
      if ("Sexes" %in% names(d) && any(d$Sexes == 3)) {
        st_alk_joint <- TRUE; note("conditional age-at-length of both sexes fitted jointly (age and sex at length, SS3 Sexes 3)") }
    }
    if (have_ab) {
      d <- ab[!is.na(ab$Yr) & ab$Yr %in% years & ab$Part != 1, ]
      caa <- data.frame(gear = fnames[d$Fleet], year = d$Yr, sex = sexcol(d), age = d$Bin, n = d$Obs * ncol_n(d),
                        nsamp = ncol_n(d), ae = aecol(d), stringsAsFactors = FALSE)
      caa$ae[is.na(caa$ae)] <- ""
      caa <- stats::aggregate(cbind(n, nsamp) ~ gear + year + sex + age + ae, caa, sum); caa <- caa[caa$n > 0, ]
      caa$ae[caa$ae == ""] <- NA
    }
    for (g in unique(c(alk$gear, caa$gear))) if (!g %in% gears) {
      note("age data of ", g, " without length data dropped"); alk <- alk[alk$gear != g, ]; caa <- caa[caa$gear != g, ]
    }
    if (!is.null(alk) && !nrow(alk)) alk <- NULL
    if (!is.null(caa) && !nrow(caa)) caa <- NULL
  }
  # empirical weight at age (SS3 wtatage: fleet 0 stock at the start of the year, -2 maturity x fecundity, 1.. fleets)
  wtatage <- NULL
  ewaa <- isTRUE(rep$wtatage_switch) || isTRUE((rep$Empirical_wt_at_age %||% 0) > 0)
  if (ewaa && is.data.frame(rep$wtatage) && nrow(rep$wtatage)) {
    w <- rep$wtatage; names(w) <- tolower(names(w)); if (!"year" %in% names(w) && "yr" %in% names(w)) w$year <- w$yr   # r4ss versions differ
    w <- w[w$seas == 1 & w$sex == 1, ]
    # SS3 3.30: a negative year fills forward; use it only for years without their own row
    wn <- w[w$year < 0, ]; wn$year <- abs(wn$year); w <- w[w$year > 0, ]
    if (nrow(wn)) { key <- paste(w$fleet, w$year); wn <- wn[!paste(wn$fleet, wn$year) %in% key, ]; w <- rbind(w, wn) }
    w <- w[w$year %in% years, ]
    acw <- as.character(0:tmax)
    wm <- function(fl) { d <- w[w$fleet == fl, ]; if (!nrow(d)) return(NULL); m <- as.matrix(d[, acw]); rownames(m) <- d$year; m }
    wtatage <- list(stock = wm(0), spawn = wm(-2), catch = stats::setNames(lapply(fish, wm), fnames[fish]))
    note("empirical weight at age (wtatage.ss): stock (fleet 0), spawning output (fleet -2), catch weight by fleet; ",
         "M, weight and maturity of the dynamics from it")
  } else if (ewaa) {
    wtatage <- ss3_wtatage_from_report(rep, years, tmax, fish, fnames)
    note("empirical weight at age, table not in the report: catch and stock weight from SS3's body weight at age by ",
         "fleet and year (ageselex), spawning output = maturity x stock weight with maturity at age solved from SS3's SSB ",
         "(max relative residual ", signif(attr(wtatage, "resid"), 2), ")")
    attributes(wtatage) <- list(names = names(wtatage))
  }
  # natural mortality by year (SS3 M_at_age; e.g. M replaced by year with blocks or time-varying M parameters):
  # passed as wtatage M when it varies over the model years (one sex)
  ma <- rep$M_at_age
  if (!is.null(ma) && nrow(ma) && nsex == 1) {
    acw <- as.character(0:tmax)
    ma <- ma[ma$Yr %in% years & ma$Sex == 1 & (if ("Bio_Pattern" %in% names(ma)) ma$Bio_Pattern == 1 else TRUE), ]
    mm <- as.matrix(ma[, intersect(acw, names(ma))])
    if (ncol(mm) == length(acw) - 1) mm <- cbind(mm, mm[, ncol(mm)])   # SS3 reports no M for the plus group: as the age before
    mm[is.na(mm)] <- mm[cbind(which(is.na(mm), arr.ind = TRUE)[, 1], pmax(which(is.na(mm), arr.ind = TRUE)[, 2] - 1, 1))]
    colnames(mm) <- acw; rownames(mm) <- ma$Yr
    # SS3's M_at_age report is not always the M of the dynamics (its last ages can differ by a few per cent, e.g.
    # with M breakpoints): with one season, area and morph, M = Z_at_age - F at age (fatage), the plus group from natage
    mm <- ss3_m_from_z(rep, mm, years, tmax)
    # age 0: SS3 reports M averaged over the year with the fish present (settlement), FLacc scales M of age 0 by the
    # exposure itself: the base M at age 0 (endgrowth); variation by year judged on ages 1 and older
    # only when fish settle after 1 January; with settlement at the start of the year SS3's age-0 M is the M
    mi <- rep$morph_indexing
    late <- !is.null(mi) && "BirthAge_Rel_Jan1" %in% names(mi) && any(mi$BirthAge_Rel_Jan1 > 1e-6)
    if (late) mm[, 1] <- at_age[[1]]$M[1]
    if (nrow(mm) > 1 && max(apply(mm[, -1, drop = FALSE], 2, function(v) diff(range(v)))) > 1e-6) {
      wtatage <- c(wtatage %||% list(), list(M = mm))
      note("natural mortality by year from SS3 (M_at_age, ", nrow(mm), " years); reference points use its mean over bio.years")
    }
  }
  # catch SD by fleet: SS3 catch SE; bycatch fleets (no catch likelihood in SS3, fitted to discard estimates) take the
  # SE of their discard data
  csd <- vapply(fish, function(f) {
    d <- rep$catch[rep$catch$Fleet == f & rep$catch$Yr %in% years, ]
    if (isTRUE(any(d$Like == "BYCATCH", na.rm = TRUE))) {
      # SS3 discard SD is in catch units (CV x observation): median CV
      dd <- rep$discard; dd <- if (!is.null(dd) && nrow(dd)) dd[dd$Fleet == f & dd$Obs > 0, ] else NULL
      sc <- if (!is.null(dd) && nrow(dd)) intersect(c("Std_use", "Std_in"), names(dd)) else character(0)
      se <- if (length(sc)) stats::median(dd[[sc[1]]] / dd$Obs) else NA
      if (!is.finite(se)) se <- 0.2
      note("fleet ", fnames[f], ": SS3 bycatch fleet fitted to its discard estimates; catch SD ", round(se, 3))
      return(se)
    }
    stats::median(d$se, na.rm = TRUE) }, 0.1)
  names(csd) <- fnames[fish]; csd[!is.finite(csd)] <- 0.05
  # SS3's catch SE by year where it changes over years (e.g. 0.2 in early, 0.1 in recent years): a years x fleets matrix
  cse <- vapply(fish, function(f) {
    d <- rep$catch[rep$catch$Fleet == f, ]; v <- tapply(d$se, d$Yr, stats::median)
    out <- unname(v[as.character(years)]); out[!is.finite(out)] <- csd[[fnames[f]]]; out }, numeric(length(years)))
  cse <- matrix(cse, length(years), dimnames = list(years, fnames[fish]))
  byc <- vapply(fish, function(f) isTRUE(any(rep$catch$Like[rep$catch$Fleet == f] == "BYCATCH", na.rm = TRUE)), TRUE)
  if (any(byc)) cse[, byc] <- matrix(csd[byc], length(years), sum(byc), byrow = TRUE)
  if (any(apply(cse, 2, function(v) diff(range(v)) > 1e-8))) {
    note("catch SE by year from SS3 (", paste0(colnames(cse), " ", apply(cse, 2, function(v) paste(sort(unique(round(v, 3))), collapse = "/")), collapse = ", "), ")")
    csd <- cse
  }
  # recruitment settings
  st <- list(sigR = sigR, catch.sd = if (!is.matrix(csd) && length(unique(csd)) == 1) unname(csd[1]) else csd, obs_model = "mn", ngtg = 1,
             sdi.est = FALSE, catch_wt = "selected")
  if (length(idist)) st$index_dist <- idist
  # SS3 catch multipliers (Catch_Mult parameters)
  cmr <- p[grepl("^Catch_Mult", p$Label), , drop = FALSE]
  if (nrow(cmr)) {
    fl <- vapply(cmr$Label, function(l) { k <- which(vapply(fnames, function(n) grepl(paste0("_", n, "$|_", n, "\\("), l), TRUE)); if (length(k)) fnames[k[1]] else NA_character_ }, "")
    ok <- !is.na(fl) & fl %in% fnames[fish]
    if (any(ok)) {
      st$catch_mult <- stats::setNames(cmr$Value[ok], fl[ok]); est <- fl[ok][cmr$Phase[ok] > 0]
      if (length(est)) st$catch_mult_est <- est
      note("SS3 catch multipliers: ", paste0(fl[ok], " ", round(cmr$Value[ok], 3), ifelse(cmr$Phase[ok] > 0, " (estimated)", ""), collapse = ", "))
    }
  }
  if (length(qpow)) st$q_power <- qpow
  if (length(xsd)) {          # SS3's extra SD of these indices estimated (one variance group each), additive as in SS3
    inames <- names(indices); sv <- match(inames, names(xsd)); sv[is.na(sv)] <- 0
    grp <- cumsum(sv > 0) * (sv > 0); grp[grp == 0] <- max(grp) + seq_len(sum(grp == 0))
    st$sets.var <- stats::setNames(as.integer(grp), inames); st$sdi.est <- seq_len(max(grp)) <= length(xsd)
    st$sdi.start <- c(vapply(xsd, function(v) max(v[["value"]], 1e-3), 0), rep(0.1, max(grp) - length(xsd)))
    st$obs.error <- "ss3"; st$sdi.prior <- NULL; st$sdi.bound <- max(vapply(xsd, function(v) v[["hi"]], 0))
    note("SS3 extra SD of ", paste(names(xsd), collapse = ", "), " estimated (input SE; total SD = SE + extra SD, as SS3; start ",
         paste(round(vapply(xsd, function(v) v[["value"]], 0), 3), collapse = ", "), ")")
  }
  # SS3 tail compression (mintailcomp): the used bins of each length sample (lendbase lists them after compression);
  # the bins outside are pooled into the first and last used bin, for observed and expected
  if (nrow(lb)) {
    ctl <- lapply(split(lb, lb$gear), function(d) {
      z <- do.call(rbind, lapply(split(d, d$Yr), function(x) data.frame(year = x$Yr[1], lo = min(x$Bin), hi = max(x$Bin))))
      z[z$lo > min(lbin) | z$hi < max(lbin), , drop = FALSE] })
    ctl <- ctl[vapply(ctl, nrow, 1L) > 0]
    if (length(ctl)) {
      st$comp_tail <- ctl
      note("SS3 tail compression of length samples (", sum(vapply(ctl, nrow, 1L)), " samples): outer bins pooled into the first and last used bin")
    }
  }
  note("catch weight of the selected fish by fleet (selectivity at length x weight at length), as SS3")
  # fishery length samples from the catch of their season at the season's mid-time key, as SS3 (not the numbers spread
  # through the year: for fast-growing young fish, such as discards, the expected lengths differ by about 1 cm)
  st$comp_catch <- TRUE
  if (length(sel_mir)) st$sel_mirror <- sel_mir
  if (isTRUE(st_alk_joint)) st$alk_sex_joint <- TRUE
  if (!is.null(comp_bins)) st$comp_bins <- comp_bins
  if (!is.null(sel_minL) && min(lpop) < min(rep$lbins)) st$sel_minL <- sel_minL
  # SS3 F method: 2 = F as parameters, 3 = hybrid, 4 = parameters for the fleets with F_fleet_<f>_YR_ parameters
  fmeth <- suppressWarnings(as.integer(rep$F_method))
  if (length(fmeth) == 1 && !is.na(fmeth)) {
    pff <- unique(as.integer(sub("^F_fleet_([0-9]+)_YR_.*", "\\1", grep("^F_fleet_[0-9]+_YR_", p$Label, value = TRUE))))
    pfl <- if (fmeth == 2) fnames[fish] else if (fmeth == 4) fnames[intersect(pff, fish)] else character(0)
    st$F_method <- if (fmeth == 3 || !length(pfl)) "hybrid" else "auto"
    if (length(pfl)) st$F_param_fleets <- pfl
    st$catch_lik <- "ss3"       # SS3's robust lognormal for fleets with F as parameters (hybrid fleets take the catch)
    note("SS3 F method ", fmeth, ": F as parameters for ", if (length(pfl)) paste(pfl, collapse = ", ") else "no fleet",
         ", hybrid for the others; SS3's catch likelihood 0.5 ((log(1.1 C) - log(Cpred + 0.1 C)) / se)^2")
  }
  st$znodes <- "ss3"          # SS3: fishing selectivity at age from the mid-season length key
  if (is.numeric(rep$N_sub_seasons) && length(rep$N_sub_seasons) == 1 && rep$N_sub_seasons >= 2) {
    st$alk_subseasons <- as.integer(rep$N_sub_seasons)
    note("length keys of samples at the start of the SS3 sub-season that holds the sampling time (N_sub_seasons ", st$alk_subseasons, ")")
  }
  if (length(sel_tv)) st$sel_tv <- sel_tv
  if (length(ret_ss3)) {
    rr <- ret_ss3[names(ret_ss3) %in% names(catch)]
    if (sel == "fixed") rr <- lapply(rr, function(r) { r$est <- c(FALSE, FALSE); r })   # the SS3 approximation
    st$retention <- rr; st$discard_lik <- "normal"
  }
  if (length(comp_fleet)) { st$comp_fleet <- comp_fleet; st$comp_part <- comp_part }
  # sequential hermaphroditism (SS3 Herma_Trans by age): rates of the changing sex, per season; pooled to the year when
  # the seasons are summed (1 - (1 - rate)^nseasons), else applied at the start of every season
  egh <- rep$endgrowth
  if (nsex == 2 && "Herma_Trans" %in% names(egh)) {
    hs <- vapply(1:2, function(sx) { v <- egh$Herma_Trans[egh$Sex == sx & egh$Seas == 1]; sum(v[is.finite(v)]) }, 0)
    if (any(hs > 0)) {
      fsx <- which.max(hs); e <- egh[egh$Sex == fsx & egh$Seas == 1, ]; e <- e[order(e$int_Age), ]
      hr <- ifelse(is.finite(e$Herma_Trans), e$Herma_Trans, 0)[seq_len(tmax + 1)]
      seas_dyn <- nse > 1
      st$sex_change <- list(from = c("F", "M")[fsx], rate = if (seas_dyn || rep$nseasons == 1) hr else 1 - (1 - hr)^rep$nseasons,
                            timing = if (seas_dyn) "season" else "age", eq = "ss3")
      note("sex change ", c("female to male", "male to female")[fsx], " (SS3 hermaphroditism): rate by age ",
           paste(round(st$sex_change$rate, 3), collapse = ", "), if (!seas_dyn && rep$nseasons > 1) paste0(" (SS3's ", rep$nseasons, " seasonal changes pooled to the year)"))
    }
  }
  # other SS3 stock-recruitment types: Ricker (2), none (4), hockey stick (5), flat-top Beverton-Holt (6), Shepherd (8),
  # Ricker with power (9); 10 (alpha, beta Beverton-Holt) is the Beverton-Holt with derived R0 and h
  srt <- rep$SRRtype %||% 3
  if (srt %in% c(2, 4, 6, 8, 9)) {
    st$sr <- c("2" = "ricker", "4" = "none", "6" = "bh_flat", "8" = "shepherd", "9" = "ricker_power")[[as.character(srt)]]
    hrow <- p[grepl("steep", p$Label), , drop = FALSE]
    if (srt == 2 && nrow(hrow)) st$h.bounds <- c(hrow$Min[1], hrow$Max[1])
    if (srt == 8) st$sr.c <- p$Value[grepl("^SR_Shepherd_c|^SR_shape", p$Label)][1]
    if (srt == 9) st$sr.gamma <- p$Value[grepl("^SR_Ricker_beta|^SR_Ricker_power|^SR_power", p$Label)][1]
    note("SS3 stock-recruitment type ", srt, ": sr = \"", st$sr, "\"")
  } else if (srt == 5) {
    st$sr <- "hockey"; hrow <- p[grepl("steep|hockey", p$Label, ignore.case = TRUE), , drop = FALSE]
    if (nrow(hrow)) st$hs.prior <- c(hrow$Value[1], NA)
    note("SS3 hockey stick (type 5): FLacc's smoothed hockey stick with the breakpoint at ", round(st$hs.prior[1] %||% NA, 3),
         " SSB0 (SS3's Rmin, recruitment at SSB = 0, not reproduced)")
  } else if (srt == 10) note("SS3 alpha-beta Beverton-Holt (type 10): fitted as Beverton-Holt with R0 and h")
  if (isTRUE(rep$SRRtype == 7)) {       # survival-based stock-recruitment (sharks)
    st$sr <- "survival"; st$sr.zfrac <- p$Value[p$Label == "SR_surv_zfrac"]; st$sr.beta <- p$Value[p$Label == "SR_surv_Beta"]
    # SS3 applies the deviations inside the survival function too (expected recruitment with the deviation and bias
    # correction); the years whose deviation SS3 also applies outside (dev reported in rep$recruit)
    rti <- rep$recruit
    if (is.data.frame(rti) && all(c("dev", "Yr") %in% names(rti))) {
      st$sr_ss3_dev <- as.integer(rti$Yr[is.finite(rti$dev) & abs(rti$dev) > 1e-10 & rti$Yr %in% years])
      if (!length(st$sr_ss3_dev)) st$sr_ss3_dev <- integer(0)
    }
    note("survival-based stock-recruitment (SS3 SRR type 7): zfrac ", round(st$sr.zfrac, 3), ", beta ", round(st$sr.beta, 2), " (fixed)")
  }
  # SS3 addtocomp by gear (length and age compositions)
  nz <- function(a) { a <- a[a > 0]; if (length(a)) stats::setNames(as.numeric(a), fnames[as.integer(names(a))]) else NULL }
  atc <- list(len = nz(acl$add), age = nz(aca$add)); atc <- atc[!vapply(atc, is.null, TRUE)]
  if (length(atc)) {
    st$add_to_comp <- atc
    note("SS3 addtocomp: ", paste(unlist(lapply(names(atc), function(k) paste0(k, " ", paste(names(atc[[k]]), signif(atc[[k]], 2), collapse = ", ")))), collapse = "; "),
         " (added to observed and expected proportions)")
  }
  if (length(sel_sex)) st$sel_sex <- sel_sex
  # SS3 soft bounds (starter option: a Parm_softbounds likelihood) and symmetric-beta priors on selectivity
  lu <- rep$likelihoods_used
  if (!is.null(lu) && "Parm_softbounds" %in% rownames(lu) && isTRUE(lu["Parm_softbounds", "values"] > 0)) {
    st$soft_bounds <- TRUE; note("SS3 soft bounds on selectivity parameters (symmetric beta, SD 0.001)")
  }
  if (length(sel_sb)) { st$sel_symbeta <- sel_sb; note("SS3 symmetric-beta priors on selectivity parameters (", paste(names(sel_sb), collapse = ", "), ")") }
  # settlement after January (SS3 Settle_Month)
  rd <- rep$recruitment_dist$recruit_dist
  if (is.data.frame(rd) && "Settle_Month" %in% names(rd) && nrow(rd)) {
    sm <- suppressWarnings(as.numeric(as.character(rd$Settle_Month)))
    w <- rowSums(rd[, grep("^recr_dist|^Frac", names(rd)), drop = FALSE], na.rm = TRUE)
    if (sum(w > 0) > 1) {
      # several settlement events (SS3 settlement morphs): FLacc settlement groups, each with its share of the recruits
      # and its real age (growth offset: SS3 BirthAge_Rel_Jan1)
      k <- which(w > 0); o <- order(sm[k]); k <- k[o]
      st$settle <- (sm[k] - 1) / 12; st$settle_frac <- w[k] / sum(w[k])
      mi <- rep$morph_indexing
      if (is.data.frame(mi) && "BirthAge_Rel_Jan1" %in% names(mi)) {
        ba <- tapply(mi$BirthAge_Rel_Jan1, mi$BirthSeas, `[`, 1); bs_k <- if ("Seas" %in% names(rd)) rd$Seas[k] else seq_along(k)
        dtk <- as.numeric(ba[as.character(bs_k)]); if (all(is.finite(dtk))) st$settle_dt <- dtk - min(dtk)
      }
      # settlement groups with SS3's laa (not its exact growth formula): each group's own length at age
      setno <- if ("Settle#" %in% names(rd)) as.character(rd[["Settle#"]][k]) else as.character(seq_along(k))
      fix_laa <- function(x) { if (!is.null(x$laa) && is.null(x$laa$ss3) && !is.null(x$laa_set) && all(setno %in% names(x$laa_set)))
        x$laa$by_set <- unname(x$laa_set[setno]); x$laa_set <- NULL; x }
      aa <- if (nsex == 2) lapply(aa, fix_laa) else fix_laa(aa)
      # SS3 recruitment-distribution parameters by settlement event: estimated shares, and their deviations by year
      rdp <- p[grepl("^RecrDist_(month|Settle|settle|Bseas|seas)|^RecrDist_GP_[0-9]+_area_[0-9]+_(month|settle)", p$Label) & !grepl("_dev_se$|_dev_autocorr$", p$Label), , drop = FALSE]
      if (nrow(rdp)) {
        isdev <- grepl("_DEV", rdp$Label)
        if (any(!isdev & rdp$Phase > 0, na.rm = TRUE)) { st$settle_est <- TRUE; note("SS3 estimates the settlement shares: settle_est = TRUE") }
        if (any(isdev & rdp$Phase > 0, na.rm = TRUE)) {
          dy <- as.integer(sub(".*_", "", rdp$Label[isdev])); dse <- p$Value[grepl("^RecrDist_.*_dev_se$", p$Label)][1]
          st$settle_dev <- list(years = range(dy, na.rm = TRUE), sd = if (is.finite(dse)) dse else 0.5, type = if (any(grepl("rwalk", rdp$Label, ignore.case = TRUE))) "rw" else "iid")
          note("SS3 settlement share deviations ", paste(range(dy), collapse = "-"), ": settle_dev (SD ", round(st$settle_dev$sd, 3), ", ", st$settle_dev$type, ")")
        }
      }
      note("SS3 settlement events: months ", paste(sm[k], collapse = ", "), " with shares ", paste(round(st$settle_frac, 3), collapse = ", "),
           ": settlement groups (age offset for growth ", paste(round(st$settle_dt %||% (st$settle - min(st$settle)), 3), collapse = ", "), ")")
    } else {
      sm <- sm[if (any(w > 0)) which.max(w) else 1]
      if (is.finite(sm) && sm > 1) { st$settle <- (sm - 1) / 12; note("settlement in month ", sm, ": settle = ", round(st$settle, 3), " (age-0 M and F scaled by 1 - settle)") }
    }
  }
  # recruitment offset of the initial equilibrium (SS3 SR_regime block in a year before the first model year)
  ir <- grep("^SR_regime_BLK[0-9]+(add|repl|mult)_[0-9]+$", p$Label)
  ir <- ir[as.numeric(sub(".*_", "", p$Label[ir])) < years[1]]
  if (length(ir)) { ir <- ir[1]
    # fixed at SS3's estimate: SS3 pins it with the initial equilibrium catch, which FLacc does not fit (its initial
    # F is fixed at SS3's); est = TRUE in settings frees it (normal prior)
    psd <- suppressWarnings(as.numeric(p$Pr_SD[ir])); pm <- suppressWarnings(as.numeric(p$Prior[ir]))
    st$init_regime <- list(start = p$Value[ir], est = FALSE, prior = if (is.finite(pm)) pm else 0, sd = if (is.finite(psd) && psd > 0) psd else 1)
    note("initial equilibrium at SS3's recruitment regime offset ", round(p$Value[ir], 3), " (fixed, as the initial F)")
  }
  # Dirichlet-multinomial as in SS3: ln(theta) by fleet from the composition fit summaries (err_method 1 linear, 2 saturating)
  if (comp_error == "dm") {
    dmt <- do.call(rbind, lapply(c("Length_Comp_Fit_Summary", "Age_Comp_Fit_Summary"), function(k) {
      x <- rep[[k]]; if (is.null(x) || !nrow(x) || !"par1" %in% names(x)) return(NULL)
      x <- x[!is.na(x$par1) & x$err_method %in% 1:2, ]
      if (!nrow(x)) return(NULL)
      data.frame(gear = fnames[x$Fleet], par = x$par1, method = x$err_method, kind = k, stringsAsFactors = FALSE)
    }))
    st$obs_model <- "dm"; st$dm_theta <- "linear"
    if (is.null(dmt) || !nrow(dmt)) {
      # older SS3 (3.30.14 and before): ln(EffN_mult)_k / ln(DM_theta)_k, k in the order of the fleets with compositions
      dl <- grep("^ln\\((EffN_mult|DM_theta)\\)_[0-9]+$", rep$parameters$Label)
      if (length(dl)) {
        fl_c <- sort(unique(c(if (!is.null(rep$lendbase)) rep$lendbase$Fleet, if (!is.null(rep$agedbase)) rep$agedbase$Fleet)))
        kk <- as.integer(sub(".*_([0-9]+)$", "\\1", rep$parameters$Label[dl]))
        ok <- kk <= length(fl_c)
        dmt <- data.frame(gear = fnames[fl_c[kk[ok]]], par = dl[ok], method = 1, kind = "older", stringsAsFactors = FALSE)
        note("DM parameters ", paste(rep$parameters$Label[dl], collapse = ", "), " matched to fleets with compositions in order")
      }
    }
    if (!is.null(dmt) && nrow(dmt)) {
      pp <- rep$parameters[dmt$par, ]
      dmt$lntheta <- pp$Value; dmt$fixed <- is.na(pp$Phase) | pp$Phase < 0
      if (length(unique(dmt$method)) > 1) note("SS3 mixes linear and saturating DM: linear used")
      if (all(dmt$method == 2)) st$dm_theta <- "saturating"
      dmt <- dmt[dmt$gear %in% gears, ]
      dup <- duplicated(dmt$gear, fromLast = TRUE)   # length and age theta of a gear: the age one (last) kept
      if (any(dup)) note("DM: one theta per gear in FLacc; SS3's age theta used for ", paste(dmt$gear[dup], collapse = ", "))
      dmt <- dmt[!dup, ]
      st$dm_lntheta <- stats::setNames(dmt$lntheta, dmt$gear)
      pr_dm <- rep$parameters[dmt$par, ]; st$dm_bounds <- c(min(pr_dm$Min), max(pr_dm$Max))
      st$dm_fixed <- dmt$gear[dmt$fixed]
      # SS3: one theta per fleet, shared by its retained, discard and whole-catch samples
      lk <- intersect(link_gears, gears_all <- names(lfd))
      sh <- stats::setNames(sub("_(disc|whole)$", "", lk), lk); sh <- sh[sh %in% dmt$gear]
      if (length(sh)) { st$dm_share <- sh; note("DM theta shared by fleet: ", paste0(names(sh), " = ", sh, collapse = ", ")) }
      # SS3's prior on ln(theta) (normal, Pr_type 6): one prior for all where they agree
      ptp <- as.character(pr_dm$Pr_type); pm <- suppressWarnings(as.numeric(pr_dm$Prior)); psd <- suppressWarnings(as.numeric(pr_dm$Pr_SD))
      okp <- grepl("Normal", ptp, ignore.case = TRUE) & is.finite(pm) & is.finite(psd) & psd > 0 & !dmt$fixed
      if (any(okp)) {
        st$dm_prior <- c(stats::median(pm[okp]), stats::median(psd[okp]))
        if (length(unique(round(pm[okp], 6))) > 1 || length(unique(round(psd[okp], 6))) > 1) note("SS3 DM priors differ by fleet: the median used")
        note("SS3 prior on ln(DM theta): normal(", signif(st$dm_prior[1], 3), ", ", signif(st$dm_prior[2], 3), ")")
      }
      note("Dirichlet-multinomial as in SS3 (", st$dm_theta, "): ln(theta) ",
           paste0(dmt$gear, " ", round(dmt$lntheta, 2), ifelse(dmt$fixed, " (fixed)", ""), collapse = ", "))
    } else note("comp_error = 'dm': no DM parameters in SS3; ln(theta) estimated for every gear with compositions")
  }
  if (length(sel_bnd)) st$sel_bounds <- sel_bnd
  # F reporting basis and Fbar ages of the SS3 run (starter file F_report_units, as the report's F_report_basis)
  fr <- ss3_F_report(rep)
  if (!is.null(fr)) {
    st$F_report <- fr$F_report
    if (!is.null(fr$fbar_range)) st$fbar_range <- fr$fbar_range
    if (fr$F_report %in% c("exploitation_bio", "exploitation_num") && !is.null(rep$summary_age)) st$F_report_age <- rep$summary_age
    note("F reported as in SS3 (", fr$text, "): F_report = '", fr$F_report, "'",
         if (!is.null(fr$fbar_range)) paste0(", ages ", fr$fbar_range[1], "-", fr$fbar_range[2]),
         if (!is.null(st$F_report_age)) paste0(", ages ", st$F_report_age, "+"))
  }
  if (nse > 1) st$nseason <- nse
  if (!is.null(cv_ages)) {
    st$cvl_ages <- cv_ages
    st$cvl_pattern <- if (grepl("F\\(A\\)|f\\(A\\)", rep$growthCVtype %||% "")) "age" else "length"
    note("CV young / old from SS3 (CVmin / CVmax) at ages ", cv_ages[1], " / ", cv_ages[2], ", interpolated in ", st$cvl_pattern,
         " (SS3 ", rep$growthCVtype %||% "CV pattern not reported", ")")
  }
  mainy <- as.numeric(sub("Main_RecrDev_", "", grep("^Main_RecrDev_", p$Label, value = TRUE)))
  if (length(mainy)) st$rec_years <- c(max(min(mainy), years[1]), min(max(mainy), max(years)))
  # early deviations inside the model years and estimated late deviations extend the deviation years
  ev <- grep("^(Early|Late)_RecrDev_[0-9]+$", p$Label)
  ev <- ev[!is.na(p$Phase[ev]) & p$Phase[ev] > 0]
  evy <- as.numeric(sub(".*_", "", p$Label[ev])); evy <- evy[evy %in% years]
  if (length(evy)) {
    ry <- range(c(evy, st$rec_years))
    if (!identical(ry, st$rec_years)) note("recruitment deviations ", ry[1], "-", ry[2], " (SS3 early / main / late in the model years)")
    st$rec_years <- ry
  }
  if (abs(rho <- pv("SR_autocorr", 0)) > 0) { st$rho_R <- rho; note("SS3 recruitment autocorrelation: rho_R = ", rho) }
  # natural mortality estimated in SS3 (one active NatM parameter, M constant at age): estimated in FLacc as a multiplier,
  # with SS3's prior (Log_Norm: on log M; Normal: on M) and bounds
  im <- which(grepl("^NatM", p$Label) & is.finite(p$Phase) & p$Phase > 0)
  nM <- sum(grepl("^NatM", p$Label))
  if (length(im) == 1 && nM > 1) {     # e.g. one breakpoint of age-specific M, or one sex: not a multiplier of all M
    note("SS3 estimates ", p$Label[im], " (one of ", nM, " M parameters): M fixed at SS3's estimates"); im <- integer(0)
  }
  if (length(im) == 1) {
    pm <- p[im, ]; ptp <- as.character(pm$Pr_type %||% "")
    st$est_M <- TRUE; st$M.bounds <- c(pm$Min, pm$Max)
    if (grepl("Log_Norm", ptp, ignore.case = TRUE)) st$M.prior <- list(type = "lognormal", mean = as.numeric(pm$Prior), sd = as.numeric(pm$Pr_SD))
    else if (grepl("^Normal", ptp, ignore.case = TRUE)) st$M.prior <- list(type = "normal", mean = as.numeric(pm$Prior), sd = as.numeric(pm$Pr_SD))
    note("natural mortality estimated as in SS3 (", round(pm$Value, 4), "; bounds ", pm$Min, "-", pm$Max,
         if (!is.null(st$M.prior)) paste0("; ", st$M.prior$type, " prior ", signif(st$M.prior$mean, 4), ", SD ", st$M.prior$sd), ")")
  } else if (length(im) > 1) note("SS3 estimates ", length(im), " M parameters: M fixed at SS3's estimates")
  # steepness estimated in SS3: estimated in FLacc within SS3's bounds (with SS3's prior if it has one)
  ih <- match("SR_BH_steep", p$Label); if (is.na(ih)) ih <- grep("^SR_.*steep", p$Label)[1]
  rk <- identical(st$sr, "ricker")   # SS3 Ricker: the parameter is the exponent (true steepness 0.2 exp(0.8 h)), not capped at 1
  if (!is.na(ih) && !is.na(p$Phase[ih]) && p$Phase[ih] > 0) {
    st$est_h <- TRUE; st$h.bounds <- if (rk) c(p$Min[ih], p$Max[ih]) else c(max(p$Min[ih], 0.2), min(p$Max[ih], 1))
    pt <- p$Pr_type[ih] %||% NA; psd <- p$Pr_SD[ih] %||% NA
    if (!is.na(pt) && !grepl("No_prior|^0$", pt) && is.finite(psd) && psd > 0 && (rk || psd < 1)) {
      if (grepl("Full_Beta|^2$", pt) && h_prior == "ss3") {   # SS3 full beta: mean, SD
        st$h.prior <- c(p$Prior[ih], psd); st$h.prior_type <- "beta"; st$h.prior_bounds <- c(p$Min[ih], p$Max[ih])
        md <- ss3_beta_mode(p$Prior[ih], psd, p$Min[ih], p$Max[ih])
        if (is.finite(md) && abs(md - p$Prior[ih]) > 0.01)
          note("SS3 full beta prior on steepness: mean ", round(p$Prior[ih], 3), " but density peak ", round(md, 3),
               " (the fit is pulled toward the peak); flacc_input(..., h_prior = \"logitnormal\") centres the prior at the mean")
      } else st$h.prior <- c(p$Prior[ih], psd / p$Prior[ih])   # logit-normal (FLSRTMB) with the same mean and CV
    }
    if (rk) note("SS3 Ricker: parameter ", round(h, 3), " = steepness ", round(0.2 * exp(0.8 * h), 3), "; SS3's bounds ",
                 paste(st$h.bounds, collapse = "-"), " allow steepness ", paste(round(0.2 * exp(0.8 * st$h.bounds), 3), collapse = "-"),
                 " (sr = \"rickerSV\" estimates steepness itself)")
    note("steepness estimated as in SS3 (", round(h, 3), "; bounds ", paste(st$h.bounds, collapse = "-"),
         if (!is.null(st$h.prior)) paste0("; ", if (identical(st$h.prior_type, "beta")) "full beta prior mean " else "prior mean ", round(st$h.prior[1], 3),
                                          if (identical(st$h.prior_type, "beta")) ", SD " else ", CV ", round(st$h.prior[2], 3)) else "; no prior", ")")
  }
  # SS3 do_recdev = 1 (deviation vector summing to zero over the main period): main deviations that sum to ~0
  md <- p$Value[grep("^Main_RecrDev_", p$Label)]
  if (length(md) > 2 && abs(sum(md)) < 1e-3 * length(md)) {
    st$rec_sum0 <- 0.001; st$rec_main <- range(mainy)
    note("SS3 main recruitment deviations (", min(mainy), "-", max(mainy), ") sum to zero (do_recdev 1): rec_sum0 = 0.001")
  }
  # initial-age deviations: SS3 Early_InitAge_<a>, or Main_InitAge_<a> when the main period starts before the model
  ia_l <- grep("^(Early|Main)_InitAge_[0-9]+$", p$Label)
  ne <- if (length(ia_l)) max(as.integer(sub(".*_", "", p$Label[ia_l]))) else 0
  if (ne) {
    st$early_devs <- min(ne, tmax)          # ages 1..tmax (SS3 Early_InitAge_<accuage> is the plus group)
    rti <- rep$recruit
    if (is.data.frame(rti) && "biasadjuster" %in% names(rti)) {      # SS3's bias adjustment of the initial-age devs
      ba_i <- rti$biasadjuster[match(years[1] - seq_len(st$early_devs), rti$Yr)]
      st$bias_adj_init <- ifelse(is.finite(ba_i), ba_i, 0)
    }
  }
  br <- rep$breakpoints_for_bias_adjustment_ramp
  bv <- if (!is.null(br)) suppressWarnings(as.numeric(unlist(br[1, 1:5]))) else NA
  if (all(is.finite(bv)) && all(diff(bv[1:4]) >= 0)) st$bias_adj <- bv
  rt <- rep$recruit
  if (is.data.frame(rt) && "biasadjuster" %in% names(rt)) {      # SS3's own bias adjustment by year
    rt <- rt[rt$Yr %in% years, ]
    if (nrow(rt)) { st$bias_adj <- stats::setNames(as.numeric(rt$biasadjuster), rt$Yr)
      if (length(st$bias_adj) <= 5) st$bias_adj <- c(st$bias_adj, stats::setNames(rep(0, 6 - length(st$bias_adj)), paste0("x", seq_len(6 - length(st$bias_adj))))) }
  }
  ci <- rep$timeseries; init_c <- any(ct$Yr == years[1] & ct$cb > 0) && ci$SpawnBio[ci$Era == "INIT"][1] < 0.999 * ci$SpawnBio[ci$Era == "VIRG"][1]
  fi <- grep("^InitF_", p$Label)
  st$rec_first <- "sr"       # SS3: the first year's recruits from the stock-recruitment curve at the initial SSB
  Ceq <- NULL
  if (length(fi) && isTRUE(init_c)) {
    # SS3's initial equilibrium: F by season and fleet (InitF_seas_<s>_flt_<f>), estimated where SS3 estimates it
    # (phase > 0) and fitted to SS3's equilibrium catch (the catch of the year before the first year)
    pf <- p[fi, ]
    fs <- as.integer(sub("^InitF_seas_([0-9]+)_flt_([0-9]+).*", "\\1", pf$Label))
    ff <- as.integer(sub("^InitF_seas_([0-9]+)_flt_([0-9]+).*", "\\2", pf$Label))
    Fm <- matrix(0, nse, length(fish)); Em <- matrix(FALSE, nse, length(fish))
    for (i in seq_len(nrow(pf))) { k <- match(ff[i], fish); q <- if (nse > 1) fs[i] else 1
      if (!is.na(k)) { Fm[q, k] <- Fm[q, k] + pf$Value[i]; Em[q, k] <- Em[q, k] || (!is.na(pf$Phase[i]) && pf$Phase[i] > 0) } }
    ce <- rep$catch; ce <- ce[ce$Yr == years[1] - 1 & ce$Fleet %in% fish, ]
    Ceq <- matrix(0, nse, length(fish))
    for (i in seq_len(nrow(ce))) { k <- match(ce$Fleet[i], fish); q <- if (nse > 1) ce$Seas[i] else 1
      if (Em[q, k]) Ceq[q, k] <- Ceq[q, k] + (if (cu[ce$Fleet[i]] == 2) ce$ret_bio[i] else ce$Obs[i]) }
    # estimated where SS3 estimates them (fit_flacc() first fits with them fixed at SS3's values, then frees them)
    st$init <- "F"; st$Finit <- Fm; st$Finit_est <- as.vector(Em)
    st$Finit_bounds <- c(max(min(pf$Min, na.rm = TRUE), 1e-6), max(pf$Max, na.rm = TRUE))   # SS3's bounds
    if (any(Ceq > 0)) st$catch_eq_sd <- stats::median(ce$se[ce$se > 0]) %||% 0.2
    note("SS3 initial F by fleet (", paste(paste0(fnames[fish][col(Fm)[Fm > 0]], " ", round(Fm[Fm > 0], 3)), collapse = ", "),
         "): estimated for ", paste(fnames[fish][col(Em)[Em]], collapse = ", "), " (fitted to SS3's equilibrium catch), the others fixed")
  }
  # SS3 results for comparison
  ts <- rep$timeseries; tt <- ts[ts$Era == "TIME" & ts$Yr %in% years, ]
  ssb <- stats::aggregate(SpawnBio ~ Yr, tt, sum); rec <- stats::aggregate(Recruit_0 ~ Yr, tt, sum)
  ss3 <- data.frame(year = ssb$Yr, SSB = ssb$SpawnBio, R = rec$Recruit_0[match(ssb$Yr, rec$Yr)],
                    SSB0 = sum(ts$SpawnBio[ts$Era == "VIRG"], na.rm = TRUE))
  data <- flacc_data(catch = catch, lfd = FLCore::FLQuants(lfd), indices = if (length(indices)) indices else NULL,
                     lhpar = lhpar, at_age = aa, sel_fun = sel_fun[names(lfd)], surveys = setdiff(names(lfd), fnames[fish]), timing = timing,
                     index.sel = index.sel, index.units = index.units, index.time = index.time,
                     years = years, alk = alk, ageing_error = AE, sex_ratio = ffem, caa = caa, ess = Inf,   # SS3's N, no cap
                     age_bins = if (!is.null(alk) || !is.null(caa)) agebin else NULL, wtatage = wtatage)
  if (!is.null(Ceq) && any(Ceq > 0)) data$C_eq <- Ceq
  # SS3's discard amounts (biomass) of the retention fleets, fitted with SS3's normal likelihood (SD = Std_use)
  if (length(st$retention) && is.data.frame(rep$discard) && nrow(rep$discard)) {
    dsc <- rep$discard; dsc <- dsc[dsc$Yr %in% years & fnames[dsc$Fleet] %in% names(st$retention) & (dsc$Use %||% 1) > 0, ]
    if (nrow(dsc)) {
      sdu <- if ("Std_use" %in% names(dsc)) dsc$Std_use else dsc$Std_in * dsc$Obs
      data$discards <- data.frame(year = dsc$Yr, fleet = fnames[dsc$Fleet], obs = dsc$Obs, cv = sdu / dsc$Obs)
      note("discards: ", nrow(dsc), " observations of ", paste(unique(fnames[dsc$Fleet]), collapse = ", "), " (SS3 normal likelihood, SD as SS3 used)")
    }
  }
  # start values at SS3's estimates (R0, recruitment and initial-age deviations, steepness): FLacc starts near SS3's
  # optimum (fit_flacc_input() uses them unless start values are given)
  start_ss3 <- list(log_R0 = pv("SR_LN(R0)", NA))
  rdl <- grep("^(Early|Main|Late)_RecrDev_[0-9]+$", p$Label)
  if (length(rdl)) { dy <- as.integer(sub(".*_", "", p$Label[rdl])); rv <- rep(0, ny); m <- match(years, dy)
    rv[!is.na(m)] <- p$Value[rdl][m[!is.na(m)]]; start_ss3$rdev <- rv }
  ne0 <- st$early_devs %||% 0; ril <- grep("^(Early|Main)_InitAge_[0-9]+$", p$Label)
  if (ne0 > 0 && length(ril)) { ia <- as.integer(sub(".*_", "", p$Label[ril])); v <- rep(0, ne0); ok <- ia >= 1 & ia <= ne0
    v[ia[ok]] <- p$Value[ril][ok]; start_ss3$rdev_init <- v }
  if (isTRUE(st$est_h) && "SR_BH_steep" %in% p$Label) start_ss3$logit_h <- h_to_logit(pv("SR_BH_steep"), st$h.bounds)
  if (!is.finite(start_ss3$log_R0)) start_ss3$log_R0 <- NULL
  # SS3's F by year and fleet, and catchability, as start values (FLacc then starts in SS3's basin; a fit from the
  # default start can end in another local optimum, e.g. a survey selectivity at its bound)
  tsF <- rep$timeseries; tsF <- tsF[tsF$Era == "TIME" & tsF$Yr %in% years, ]
  fcol <- paste0("F:_", fish)
  if (all(fcol %in% names(tsF)) && nrow(tsF)) {
    Fy <- if (nse > 1) {          # by year and season (rows (y - 1) * nse + q), SS3's F of the season
      function(cn) { v <- rep(0, length(years) * nse); k <- (match(tsF$Yr, years) - 1) * nse + tsF$Seas
        ok <- !is.na(k) & tsF$Seas <= nse; v[k[ok]] <- tsF[[cn]][ok]; v }
    } else function(cn) stats::aggregate(tsF[[cn]], list(tsF$Yr), sum)$x[match(years, sort(unique(tsF$Yr)))]
    # fleets merged into their mirror (same selectivity): their F adds to the mirror's
    Fm <- sapply(fish, function(f) { v <- Fy(paste0("F:_", f))
      for (mg in f_merged) if (mg[["to"]] == f && paste0("F:_", mg[["from"]]) %in% names(tsF)) v <- v + Fy(paste0("F:_", mg[["from"]]))
      v })
    Fm <- matrix(Fm, length(years) * nse); Fm[!is.finite(Fm)] <- 0
    start_ss3$log_F <- log(pmax(Fm, 1e-8))
  }
  if (length(data$indices)) {
    lq <- vapply(names(data$indices), function(nm) { k <- grep(paste0("^LnQ_base_", nm, "\\("), p$Label); if (length(k)) p$Value[k[1]] else NA_real_ }, 1)
    if (all(is.finite(lq))) start_ss3$log_q <- unname(lq)
    if (length(qpow_start)) start_ss3$q_pow <- vapply(names(data$indices), function(nm) qpow_start[[nm]] %||% 0, 0)
  }
  if (verbose && length(notes)) { cat("ss3rep_to_flacc notes:\n"); for (n in unique(notes)) cat(" -", n, "\n") }
  sfx <- switch(sel, ss3 = sel_fix[lengths(sel_fix) > 0], fixed = sel_ss3, estimated = NULL)
  if (!length(sfx)) sfx <- NULL
  structure(list(data = data, settings = st, fleets = tryCatch(flacc_fleets(data, st), error = function(e) NULL),
                 sel_fixed = sfx, sel_init = sel_ss3, sel_ss3 = sel_ss3, sel_rmse = sel_rmse,
                 sel_source = sel_src, sel_ss3_fixed = sel_fix, notes = unique(notes), catch = catch,
                 lfd = FLCore::FLQuants(lfd), indices = indices, lhpar = lhpar, at_age = aa, ss3 = ss3,
                 sel_fun = sel_fun, sel_devs = sel_devs, wtatage = wtatage, start = start_ss3),
            class = "flacc_ss3")
}

#' SSB relative to unfished from a FLacc fit and the SS3 report it was converted from
#' @param fit a `flacc_fit`.
#' @param cv a `flacc_ss3` from [ss3rep_to_flacc()].
#' @return a data frame with year, model and SSB/SSB0.
#' @export
flacc_vs_ss3 <- function(fit, cv) {
  r <- fit$report
  rbind(data.frame(model = "SS3", year = cv$ss3$year, dep = cv$ss3$SSB / cv$ss3$SSB0),
        data.frame(model = "FLacc", year = fit$data$years, dep = r$SSB / r$SSB0))
}

# match SS3's selectivity curve with an FLicc function: least squares on the length scale
ss3_sel_match <- function(L, y, linf) {
  ok <- is.finite(y); L <- L[ok]; y <- y[ok]
  m <- L[which.max(y)]
  starts <- list(
    logistic = { l50 <- L[which(y >= 0.5)[1]]; l95 <- L[which(y >= 0.95)[1]]; list(SL50 = l50, SL95 = max(l95, l50 + 2)) },
    hnormal = list(mode = m, lsd = 0.2 * m),
    dsnormal = list(mode = m, lsd = 0.2 * m, rsd = 0.3 * m),
    dsnormalf = list(mode = m, lsd = 0.2 * m, rsd = 0.3 * m, final = max(min(utils::tail(y, 1), 0.9), 0.01)),
    bidsnormal = list(mode1 = m, sd1 = 0.2 * m, mode2 = m + 0.3 * linf, lsd2 = 0.2 * m, rsd2 = 0.5 * linf, h = 0.3))
  res <- lapply(names(starts), function(fn) tryCatch({
    p0 <- sel_pack(fn, starts[[fn]], linf)
    obj <- function(p) { v <- tryCatch(sel_flacc(L, fn, sel_unpack(fn, p, linf)), error = function(e) rep(NA, length(L)))
                         if (any(!is.finite(v))) 1e6 else sum((v - y)^2) }
    o <- stats::optim(p0, obj, control = list(maxit = 4000))
    o <- stats::optim(o$par, obj, method = "BFGS")
    list(sel_fun = fn, pars = sel_unpack(fn, o$par, linf), rmse = sqrt(o$value / length(L)))
  }, error = function(e) list(sel_fun = fn, pars = NULL, rmse = Inf)))
  names(res) <- names(starts)
  for (fn in c("logistic", "hnormal", "dsnormal", "dsnormalf")) if (res[[fn]]$rmse < 0.03) return(res[[fn]])
  res[[which.min(vapply(res, `[[`, 1, "rmse"))]]
}

# SS3 size selectivity parameters of one fleet -> FLacc function, parameters and which are fixed.
# Pattern 24 (double normal) with the plateau off (top logit <= -5): dsnormal (start/end -999 or
# negligible end), hnormal (descending width fixed very wide), dsnormalf (end estimated or fixed > 0).
# Pattern 1: logistic (inflection, 95% width). NULL when neither applies.
ss3_sel_direct <- function(p, g, f, Lmax, binw) {
  tag <- paste0("_", g, "(", f, ")")
  get <- function(nm) { r <- match(paste0(nm, tag), p$Label); if (is.na(r)) NULL else p[r, c("Value", "Phase")] }
  pk <- get("Size_DblN_peak")
  if (!is.null(pk)) {
    top <- get("Size_DblN_top_logit"); asc <- get("Size_DblN_ascend_se"); dsc <- get("Size_DblN_descend_se")
    st <- get("Size_DblN_start_logit"); en <- get("Size_DblN_end_logit")
    notes <- character(0)
    if (top$Value > -5) return(NULL)
    if (st$Value > -900 && st$Value > -5) notes <- c(notes, paste0("double-normal start (logit ", round(st$Value, 2), ") not represented"))
    lsd <- sqrt(exp(asc$Value) / 2); rsd <- sqrt(exp(dsc$Value) / 2)
    fixed_ss3 <- c(mode = pk$Phase < 0, lsd = asc$Phase < 0, rsd = dsc$Phase < 0, final = en$Phase < 0)
    if (rsd > 3 * Lmax) {
      return(list(sel_fun = "hnormal", pars = list(mode = pk$Value, lsd = lsd),
                  fixed = names(which(fixed_ss3[c("mode", "lsd")])),
                  notes = c(notes, "SS3 double normal with a fixed wide descending limb: hnormal")))
    }
    fin <- if (en$Value < -900) 0 else stats::plogis(en$Value)
    if (fin < 1e-3) return(list(sel_fun = "dsnormal", pars = list(mode = pk$Value, lsd = lsd, rsd = rsd),
                               fixed = names(which(fixed_ss3[c("mode", "lsd", "rsd")])), notes = notes))
    return(list(sel_fun = "dsnormalf", pars = list(mode = pk$Value, lsd = lsd, rsd = rsd, final = fin),
                fixed = names(which(fixed_ss3)), notes = notes))
  }
  infl <- get("Size_inflection"); w95 <- get("Size_95%width")
  if (!is.null(infl) && !is.null(w95))
    return(list(sel_fun = "logistic", pars = list(SL50 = infl$Value, SL95 = infl$Value + w95$Value),
                fixed = c(if (infl$Phase < 0) "SL50", if (w95$Phase < 0) "SL95"), notes = character(0)))
  NULL
}

# SS3 age-based selectivity parameters of fleet f (name g): age pattern 12 (logistic) or 20 (double normal), with the
# fixed parameters (phase < 0) and any random-walk deviations (SS3 _DEVrwalk_ / _DEVadd_ with _dev_se); NULL if none
ss3_sel_age <- function(p, g, f, what = c("age", "size")) {
  what <- match.arg(what)
  lab <- function(x) paste0(x, "_", g, "(", f, ")")
  if (what == "size") {
    if (lab("Size_inflection") %in% p$Label) { labs <- lab(c("Size_inflection", "Size_95%width")); fun <- "ss3_logistic" }
    else if (lab("Size_DblN_peak") %in% p$Label) {
      labs <- lab(paste0("Size_DblN_", c("peak", "top_logit", "ascend_se", "descend_se", "start_logit", "end_logit"))); fun <- "ss3_dnormal"
    } else return(NULL)
  } else if (lab("Age_inflection") %in% p$Label) {
    labs <- lab(c("Age_inflection", "Age_95%width")); fun <- "ss3_logistic_age"
  } else if (lab("Age_DblN_peak") %in% p$Label) {
    labs <- lab(paste0("Age_DblN_", c("peak", "top_logit", "ascend_se", "descend_se", "start_logit", "end_logit"))); fun <- "ss3_dnormal_age"
  } else if (lab("minage@sel=1") %in% p$Label &&
             !any(grepl(paste0("^(Size|SizeSel|SzSel|Retain).*_", g, "\\(", f, "\\)$"), p$Label))) {
    # age pattern 11 as the fleet's only selectivity (with size selectivity it is SS3's usual "all ages", ignored)
    labs <- lab(c("minage@sel=1", "maxage@sel=1")); fun <- "ss3_range_age"
  } else if (lab("AgeSel_P1") %in% p$Label && !lab("AgeSel_P3") %in% p$Label) {
    return(NULL)   # two-parameter age patterns other than 12 / 20 not handled here
  } else if (lab("AgeSel_P1") %in% p$Label) {
    # age pattern 17 (random walk over ages): one parameter per age 0:tmax
    k <- 1; while (lab(paste0("AgeSel_P", k + 1)) %in% p$Label) k <- k + 1
    labs <- lab(paste0("AgeSel_P", seq_len(k))); fun <- "ss3_rw_age"
  } else return(NULL)
  r <- match(labs, p$Label)
  pars <- stats::setNames(p$Value[r], sel_par_names(fun, length(labs)))
  fixed <- is.na(p$Phase[r]) | p$Phase[r] < 0
  tv <- list(); devs <- list()
  for (k in seq_along(labs)) {
    dl <- which(startsWith(p$Label, paste0(labs[k], "_DEV")))
    if (!length(dl)) next
    yrs <- as.numeric(sub(".*_", "", p$Label[dl])); se <- p$Value[match(paste0(labs[k], "_dev_se"), p$Label)]
    # SS3 deviation type from the label: _DEVadd_ additive (dev_link 2), _DEVrwalk_ random walk (3), _DEVmult_
    # multiplicative (1, read as additive on the parameter), _DEVmr_ mean-reverting (read as random walk)
    lk <- if (any(grepl("_DEVadd_|_DEVmult_", p$Label[dl]))) 2 else 23
    tv[[length(tv) + 1]] <- list(par = k, years = range(yrs), se = if (is.finite(se)) se else 1, link = lk)
    devs[[names(pars)[k]]] <- stats::setNames(p$Value[dl], yrs)
  }
  # SS3 time blocks (_BLKnrepl_ / _BLKnadd_ year): steps at the block start years, kept to the next block (FLacc
  # blocks run on to the next one; a block that ends before the next starts returns to the base value only in SS3),
  # nearly free (SD 10 on the parameter's scale)
  for (k in seq_along(labs)) {
    if (names(pars)[k] %in% names(devs)) next
    bl <- which(startsWith(p$Label, paste0(labs[k], "_BLK")) & grepl("_BLK[0-9]+(repl|add|mult)_[0-9]+$", p$Label))
    if (!length(bl)) next
    yrs <- as.numeric(sub(".*_", "", p$Label[bl])); o <- order(yrs); yrs <- yrs[o]; v <- p$Value[bl][o]
    val <- if (all(grepl("repl", p$Label[bl]))) v else pars[k] + v          # block values on the parameter's scale
    se <- 10
    tv[[length(tv) + 1]] <- list(par = k, years = range(yrs), at = yrs, se = se, link = 23)
    devs[[names(pars)[k]]] <- stats::setNames(diff(c(pars[k], val)) / se, yrs)   # standardised steps
  }
  list(sel_fun = fun, pars = pars, fixed = stats::setNames(fixed, names(pars)), tv = tv, devs = devs,
       bounds = list(lo = p$Min[r], hi = p$Max[r]), symbeta = ss3_symbeta_sd(p, r))
}

# SS3 sex offsets of the double normal for gear g (fleet f): SzSel_Male_* (male offsets from the female curve) or
# SzSel_Fem_* (female offsets from the male curve): peak, ascend, descend, final, scale
ss3_sel_offsets <- function(p, g, f) {
  for (sx in c("Male", "Fem")) {
    labs <- paste0("SzSel_", sx, "_", c("Peak", "Ascend", "Descend", "Final", "Scale"), "_", g, "(", f, ")")
    r <- match(labs, p$Label)
    if (all(!is.na(r))) return(list(sex = if (sx == "Male") "M" else "F", off = p$Value[r], fixed = is.na(p$Phase[r]) | p$Phase[r] < 0,
                                    lo = p$Min[r], hi = p$Max[r], symbeta = ss3_symbeta_sd(p, r)))
  }
  NULL
}

# Pr_SD of SS3's symmetric-beta priors (Pr_type Sym_Beta or 1) of parameter rows r, NA where there is none
ss3_symbeta_sd <- function(p, r) {
  pt <- as.character(p$Pr_type %||% p$PR_type %||% rep(NA, nrow(p)))[r]
  v <- suppressWarnings(as.numeric(p$Pr_SD[r]))
  ifelse(!is.na(pt) & (pt %in% c("Sym_Beta", "1")) & is.finite(v) & v > 0, v, NA_real_)
}

# Empirical weight at age when the SS3 report holds no wtatage table (older r4ss): catch weight by fleet and year from
# ageselex 'bodywt', stock weight from the first fishing fleet's (checked against SS3's total biomass), spawning output
# per fish = maturity x stock weight, with maturity at age solved by least squares from SS3's SSB and numbers at age.
ss3_wtatage_from_report <- function(rep, years, tmax, fish, fnames) {
  ac <- as.character(0:tmax); a <- rep$ageselex
  bw <- function(fl) {
    d <- a[a$Factor == "bodywt" & a$Fleet == fl, ]; if (!nrow(d)) return(NULL)
    d <- d[!duplicated(d$Yr), ]; m <- as.matrix(d[, ac]); rownames(m) <- d$Yr
    yi <- vapply(years, function(y) which.min(abs(d$Yr - y)), 1L)
    m <- m[yi, , drop = FALSE]; rownames(m) <- years; m
  }
  catch <- stats::setNames(lapply(fish, bw), fnames[fish])
  stock <- catch[[1]]
  na <- rep$natage; na <- na[na$`Beg/Mid` == "B" & na$Era == "TIME" & na$Yr %in% years, ]
  N <- rowsum(as.matrix(na[, ac]), na$Yr)
  ts <- rep$timeseries; ts <- ts[ts$Era == "TIME" & ts$Yr %in% years, ]
  ts <- stats::aggregate(SpawnBio ~ Yr, ts, function(z) sum(z, na.rm = TRUE))
  yr <- as.character(ts$Yr)
  X <- N[yr, , drop = FALSE] * stock[yr, , drop = FALSE]
  keep <- colSums(X) > 0
  mat <- rep(0, length(ac)); names(mat) <- ac
  cf <- stats::lm.fit(X[, keep, drop = FALSE], ts$SpawnBio)$coefficients
  mat[keep] <- cf
  for (i in seq_along(mat)[-1]) if (!is.finite(mat[i])) mat[i] <- mat[i - 1]
  mat <- pmax(mat, 0)
  res <- max(abs(drop(X %*% mat) / ts$SpawnBio - 1), na.rm = TRUE)
  spawn <- sweep(stock, 2, mat, "*")
  structure(list(stock = stock, spawn = spawn, catch = catch), resid = res, maturity = mat)
}

# SS3 addtocomp: SS3 reports the observed proportions with the constant c added (empty bins show c / (1 + nb c)).
# Per fleet: c from the empty bins (the smallest value, repeated, of an observation), and the observed proportions
# without it. d: lendbase or agedbase rows; key: columns of one observation.
# SS3 addtocomp by fleet number from the report's len_data_info / age_data_info table (NULL if not reported)
ss3_info_add <- function(info, fleetnames) {
  if (!is.data.frame(info) || !"addtocomp" %in% names(info)) return(NULL)
  if ("Fleet" %in% names(info)) {                      # r4ss *_comp_error_controls tables (fleet numbers)
    info <- info[!duplicated(info$Fleet), , drop = FALSE]
    return(stats::setNames(as.numeric(info$addtocomp), as.integer(info$Fleet)))
  }
  f <- match(rownames(info), fleetnames); if (anyNA(f)) f <- suppressWarnings(as.integer(rownames(info)))
  if (anyNA(f)) return(NULL)
  stats::setNames(as.numeric(info$addtocomp), f)
}

# SS3 adds addtocomp to the observed proportions (and renormalizes): take it back out. Uses the value SS3 reports by
# fleet (`known`), else infers it from repeated minimum observed proportions.
ss3_addtocomp <- function(d, key, known = NULL) {
  if (is.null(d) || !nrow(d)) return(list(d = d, add = numeric(0)))
  if (!is.null(known)) {
    known <- known[names(known) %in% as.character(unique(d$Fleet))]
    k <- do.call(paste, c(d[key], sep = "_")); nbk <- tapply(d$Obs, k, length)
    cc <- known[as.character(d$Fleet)]; cc[!is.finite(cc)] <- 0; nb <- nbk[k]
    d$Obs <- pmax(d$Obs * (1 + nb * cc) - cc, 0)
    return(list(d = d, add = known))
  }
  k <- do.call(paste, c(d[key], sep = "_"))
  cs <- tapply(seq_len(nrow(d)), k, function(i) {
    o <- d$Obs[i]; o <- o[is.finite(o)]; nb <- length(i)
    if (length(o) < 2) return(0)
    m <- min(o)
    if (isTRUE(sum(abs(o - m) < 1e-9 * max(1, m)) >= 2 && m > 0 && m * nb < 0.5)) m / (1 - nb * m) else 0 })
  fl <- tapply(d$Fleet, k, `[`, 1)
  add <- tapply(as.numeric(cs), fl, function(v) { v <- v[v > 0]; if (length(v)) stats::median(v) else 0 })
  nbk <- tapply(d$Obs, k, length)
  cc <- add[as.character(d$Fleet)]; nb <- nbk[k]
  cc[!is.finite(cc)] <- 0
  d$Obs <- pmax(d$Obs * (1 + nb * cc) - cc, 0)
  list(d = d, add = add)
}


# M by year and age from SS3's Z_at_age minus F at age (all fleets), with the plus group solved from the numbers;
# only for one season, one area and one morph, and only where it stays close to the reported M (else unchanged)
ss3_m_from_z <- function(rep, mm, years, tmax) {
  z <- rep$Z_at_age; fa <- rep$fatage; na <- rep$natage
  if (is.null(z) || is.null(fa) || is.null(na) || !nrow(z) || !nrow(fa)) return(mm)
  if (isTRUE(rep$nseasons > 1) || isTRUE(rep$nareas > 1) || length(unique(na$Morph)) > 1 || length(unique(na$Area)) > 1) return(mm)
  ac <- as.character(0:tmax); a1 <- as.character(0:(tmax - 1))
  fa <- fa[fa$Era == "TIME" & fa$Sex == 1, ]
  if (!all(ac %in% names(fa)) || !all(a1 %in% names(z))) return(mm)
  Fy <- rowsum(as.matrix(fa[, ac]), fa$Yr)
  z <- z[z$Sex == 1 & (if ("Bio_Pattern" %in% names(z)) z$Bio_Pattern == 1 else TRUE), ]
  na <- na[na[["Beg/Mid"]] == "B" & na$Sex == 1 & na$Era %in% c("TIME", "FORE"), ]
  out <- mm
  for (y in rownames(mm)) {
    zz <- unlist(z[z$Yr == as.integer(y), a1])[seq_len(tmax)]; ff <- Fy[match(y, rownames(Fy)), ]
    if (length(zz) != tmax || anyNA(zz) || anyNA(ff)) next
    m <- zz - ff[seq_len(tmax)]
    n0 <- unlist(na[na$Yr == as.integer(y), ac]); n1 <- unlist(na[na$Yr == as.integer(y) + 1, ac])
    mp <- NA
    if (length(n0) == tmax + 1 && length(n1) == tmax + 1) {
      r <- (n1[tmax + 1] - n0[tmax] * exp(-zz[tmax])) / n0[tmax + 1]
      if (is.finite(r) && r > 0) mp <- -log(r) - ff[tmax + 1]
    }
    if (!is.finite(mp)) mp <- m[tmax]
    v <- c(m, mp)
    ok <- is.finite(v) & v > 0 & abs(v - mm[y, ]) < 0.05 + 0.25 * mm[y, ]
    out[y, ok] <- v[ok]
  }
  out
}

# mode of SS3's full beta prior (Pr_type 2) on [lo, hi] with mean m and SD sd (alpha = tau mu, beta = tau (1 - mu));
# the density's peak, where a penalised fit is pulled; a bound when the beta is J- or U-shaped
ss3_beta_mode <- function(m, sd, lo, hi) {
  mu <- (m - lo) / (hi - lo); tau <- (m - lo) * (hi - m) / sd^2 - 1; a <- tau * mu; b <- tau * (1 - mu)
  if (!is.finite(tau) || a <= 0 || b <= 0) return(NA_real_)
  if (a > 1 && b > 1) lo + (hi - lo) * (a - 1) / (a + b - 2) else if (a >= b) hi else lo
}
