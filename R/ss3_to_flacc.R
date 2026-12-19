# Stock Synthesis input files -> FLacc inputs (FLR objects and settings).

#' Read a Stock Synthesis model into FLacc
#'
#' Reads the four Stock Synthesis input files (`starter.ss`, `forecast.ss`, the control and data
#' files) with `r4ss::SS_read()` and converts them to FLacc inputs: catch by fleet (`FLQuants`),
#' length compositions by fleet and sex (`FLQuants`, sex in the `unit` dimension), indices
#' (`FLIndices`), age compositions and conditional age-at-length samples, the ageing error matrix,
#' the life history by sex (`FLPar`s), selectivity functions, and settings (recruitment
#' deviations with the bias-adjustment ramp, variance adjustments, lambdas). The result can be
#' fitted with [fit_flacc()] (see [fit_ss3_flacc()]).
#'
#' **What is mapped.** Fleets (fishing and surveys); catch (seasons summed); CPUE and surveys
#' (lognormal; numbers or biomass; month -> timing; a survey selecting age 0 only -> recruitment
#' index); length compositions (SS3 sex codes 0-3, retained and whole catch, input sample sizes);
#' age compositions (marginal) and conditional age-at-length (with SS3 read-age bins and the most
#' used ageing error definition); von Bertalanffy growth (L at A1 and A2, K) by sex, with SS3's
#' offset approaches; natural mortality (constant); weight-length; length-logistic maturity;
#' female fraction; CV young / old (SS3 CV patterns 0 and 1); Beverton-Holt steepness and sigmaR; recruitment deviation years, early
#' deviations and the bias-adjustment ramp; size selectivity patterns 1 (logistic), 24 (double
#' normal with the plateau off, as `dsnormal`, `hnormal` or `dsnormalf`, see [sel_functions()]),
#' 0 (all sizes), 5 and 15 (mirrors); parameters with negative phase are fixed and the others start
#' at their initial values; Q extra SD; variance adjustments (factors 1, 4, 5); lambdas of surveys, lengths and ages.
#' Fishery length samples are taken as sampled through the year (`"continuous"`), surveys at their
#' month (point timing), as FLacc does by default.
#'
#' **What is not.** Areas (pooled), seasons in the dynamics (catch summed; FLacc is annual),
#' discards, tagging, environmental links, time blocks and time-varying parameters, age-based
#' selectivity other than "all ages", growth other than von Bertalanffy, CV by age (the mean CV
#' is used). Each is reported in `notes`. Steepness estimated in SS3 is estimated (`est_h`), with SS3's
#' bounds and prior (mean and CV).
#'
#' @param dir folder with the SS3 input files (or a list from `r4ss::SS_read()`).
#' @param ess cap on input sample sizes of compositions (default none: SS3's `Nsamp`).
#' @param verbose print the notes.
#' @return a list of class `flacc_ss3`: `data` ([flacc_data()]), `fleets` (the fleet table, [flacc_fleets()];
#'   `flacc_pars(x)` gives the parameter table), `settings` (for
#'   [flacc_settings()]), `sel_fixed`, `forecast` (SS3 forecast and benchmark settings), `notes`,
#'   and the FLR inputs (`catch`, `lfd`, `indices`, `lhpar`).
#' @export
ss3_to_flacc <- function(dir, ess = Inf, verbose = TRUE) {
  if (!requireNamespace("r4ss", quietly = TRUE)) stop("r4ss is needed to read SS3 files")
  if (!requireNamespace("FLCore", quietly = TRUE)) stop("FLCore is needed")
  x <- if (is.list(dir)) dir else r4ss::SS_read(dir, verbose = FALSE)
  dat <- x$dat; ctl <- x$ctl; fore <- x$fore
  notes <- character(0); note <- function(...) notes <<- c(notes, paste0(...))
  years <- dat$styr:dat$endyr
  nsex <- if (abs(dat$Nsexes) == 2 && dat$Nsexes > 0) 2 else 1
  if (dat$Nsexes == -1) note("Nsexes = -1: one-sex model (female fraction of SSB not applied)")
  if (dat$N_areas > 1) note("areas (", dat$N_areas, "): pooled")
  if (dat$nseas > 1) note("seasons (", dat$nseas, "): catch summed over seasons; FLacc dynamics are annual")
  fi <- dat$fleetinfo; fnames <- dat$fleetnames %||% rownames(fi)
  ftype <- fi$type
  fish <- which(ftype %in% c(1, 2)); surv <- which(ftype == 3)
  if (any(ftype == 2)) note("bycatch fleets treated as fishing fleets")
  if (any(ftype == 4)) note("predator fleets ignored")
  # catch
  # equilibrium catch: SS-DL writes 1e-20 with init_F fixed at 1e-20 for an unfished start, so a token catch with no
  # estimated initial F counts as none
  ct <- dat$catch; init_catch <- ct[ct$year == -999 & ct$catch > 1e-8, ]
  ifp <- ctl$init_F
  if (nrow(init_catch) && !is.null(ifp) && all(ifp$PHASE < 0 & ifp$INIT < 1e-8)) init_catch <- init_catch[0, ]
  if (nrow(init_catch)) note("initial equilibrium catch > 0: fitted with init = 'F' (equilibrium at an estimated initial F)")
  ct <- ct[ct$year %in% years & ct$fleet %in% fish, ]
  catch <- FLCore::FLQuants(stats::setNames(lapply(fish, function(f) {
    v <- tapply(ct$catch[ct$fleet == f], ct$year[ct$fleet == f], sum)
    q <- FLCore::FLQuant(0, dimnames = list(age = "all", year = years))
    q[, names(v)] <- as.numeric(v); q
  }), fnames[fish]))
  catch_se <- stats::median(ct$catch_se[ct$catch > 0], na.rm = TRUE)
  # length compositions by fleet and sex
  lbin <- dat$lbin_vector; nlb <- length(lbin)
  lc <- dat$lencomp; lfd <- list(); timing <- list(); nsamp_l <- list()
  if (!is.null(lc) && nrow(lc)) {
    names(lc)[1:6] <- c("year", "month", "fleet", "sex", "part", "nsamp")
    if (any(lc$part == 1)) { note("discard length compositions ignored"); lc <- lc[lc$part != 1, ] }
    lc <- lc[lc$year %in% years & abs(lc$fleet) %in% c(fish, surv), ]
    lc$fleet <- abs(lc$fleet)
    fcols <- 6 + seq_len(nlb); mcols <- 6 + nlb + seq_len(nlb)
    for (f in sort(unique(lc$fleet))) {
      d <- lc[lc$fleet == f, ]
      un <- if (nsex == 2) c("F", "M", "U") else "U"
      a <- array(0, c(nlb, length(years), length(un)), dimnames = list(len = lbin, year = years, unit = un))
      for (i in seq_len(nrow(d))) {
        y <- match(d$year[i], years); fv <- as.numeric(d[i, fcols])
        mv <- if (ncol(d) >= max(mcols)) as.numeric(d[i, mcols]) else 0 * fv
        tot <- if (nsex == 2 && d$sex[i] == 2) sum(mv) else sum(fv) + if (nsex == 2 && d$sex[i] == 3) sum(mv) else 0
        if (tot <= 0) next
        sc <- d$nsamp[i] / tot
        if (nsex == 1 || d$sex[i] == 0) a[, y, "U"] <- a[, y, "U"] + fv * sc
        else if (d$sex[i] == 1) a[, y, "F"] <- a[, y, "F"] + fv * sc
        else if (d$sex[i] == 2) a[, y, "M"] <- a[, y, "M"] + mv * sc
        else { a[, y, "F"] <- a[, y, "F"] + fv * sc; a[, y, "M"] <- a[, y, "M"] + mv * sc }
      }
      keep <- un[apply(a, 3, sum) > 0]
      a <- a[, , keep, drop = FALSE]
      dn <- dimnames(a); a6 <- array(a, c(dim(a), 1, 1, 1))
      lfd[[fnames[f]]] <- FLCore::FLQuant(a6, dimnames = list(len = dn$len, year = dn$year, unit = dn$unit), units = "cm")
      m <- stats::median(d$month)
      timing[[fnames[f]]] <- if (f %in% surv) (m - 1) / 12 else "continuous"
      if (f %in% surv && length(unique(d$month)) > 1) note("survey ", fnames[f], ": several months; timing at the median month")
    }
  }
  gears <- names(lfd)
  # selectivity
  sst <- ctl$size_selex_types; ssp <- ctl$size_selex_parms; ast <- ctl$age_selex_types
  pidx <- 0; sel_fun <- c(); sel_fixed <- list(); sel_init <- list(); mirror <- list(); rec_index <- character(0)
  nps <- function(pat) switch(as.character(pat), "0" = 0, "1" = 2, "5" = 2, "15" = 0, "24" = 6, "6" = 2 + sst$Special[1], 2)
  for (f in seq_len(nrow(sst))) {
    pat <- sst$Pattern[f]; np <- if (pat == 24) 6 else if (pat == 1) 2 else if (pat == 5) 2 else 0
    # the fleet's size-selectivity parameters by name (retention and male offsets follow the shape parameters)
    rf <- grep(paste0("\\(", f, "\\)$"), rownames(ssp))
    if (!pat %in% c(0, 1, 5, 15, 24)) note("fleet ", fnames[f], ": size selectivity pattern ", pat, " not converted (logistic estimated)")
    p <- if (np > 0 && length(rf) >= np) ssp[rf[seq_len(np)], , drop = FALSE] else NULL
    if (sst$Discard[f] > 0) note("fleet ", fnames[f], ": retention / discard mortality ignored (whole catch)")
    if (sst$Male[f] > 0) note("fleet ", fnames[f], ": male selectivity offsets ignored (selectivity shared by sexes)")
    agp <- ast$Pattern[f]
    ap <- NULL
    nm <- fnames[f]
    if (pat %in% c(5, 15)) mirror[[nm]] <- fnames[sst$Special[f]]
    if (pat == 0 && agp == 11) {
      a_hi <- ctl$age_selex_parms[grep(paste0("\\(", f, "\\)$"), rownames(ctl$age_selex_parms)), "INIT"]
      if (length(a_hi) == 2 && a_hi[2] <= 0) rec_index <- c(rec_index, nm)
    } else if (!agp %in% c(0, 10, 11)) note("fleet ", nm, ": age selectivity pattern ", agp, " ignored")
    if (!nm %in% gears) next
    if (pat == 1) {
      sel_fun[nm] <- "logistic"
      v <- c(SL50 = p$INIT[1], SL95 = p$INIT[1] + p$INIT[2]); sel_init[[nm]] <- as.list(v)
      fx <- p$PHASE[1:2] < 0
      if (any(fx)) sel_fixed[[nm]] <- as.list(v[fx])
    } else if (pat == 24) {
      # reduced double normal: plateau off (top fixed low), start and end not rescaled (-999) -> dsnormal;
      # descending width fixed very wide -> hnormal; end used -> dsnormalf (final level at the largest length)
      lsd <- sqrt(exp(p$INIT[3]) / 2); rsd <- sqrt(exp(p$INIT[4]) / 2)
      if (p$INIT[2] > -5) note("fleet ", nm, ": double-normal plateau (top logit ", round(p$INIT[2], 2), ") not represented")
      if (p$INIT[5] > -5 && p$INIT[5] > -900) note("fleet ", nm, ": double-normal start (logit ", round(p$INIT[5], 2), ") not represented")
      fin <- if (p$INIT[6] < -900) 0 else stats::plogis(p$INIT[6])
      fx <- c(mode = p$PHASE[1] < 0, lsd = p$PHASE[3] < 0, rsd = p$PHASE[4] < 0, final = p$PHASE[6] < 0)
      if (rsd > 3 * max(lbin)) {
        sel_fun[nm] <- "hnormal"; v <- c(mode = p$INIT[1], lsd = lsd); fx <- fx[c("mode", "lsd")]
      } else if (fin < 1e-3) {
        sel_fun[nm] <- "dsnormal"; v <- c(mode = p$INIT[1], lsd = lsd, rsd = rsd); fx <- fx[c("mode", "lsd", "rsd")]
      } else {
        sel_fun[nm] <- "dsnormalf"; v <- c(mode = p$INIT[1], lsd = lsd, rsd = rsd, final = fin)
      }
      sel_init[[nm]] <- as.list(v)
      if (any(fx)) sel_fixed[[nm]] <- as.list(v[fx])
    } else if (pat == 0) {
      sel_fun[nm] <- "logistic"; sel_fixed[[nm]] <- list(SL50 = lbin[1] - 20, SL95 = lbin[1] - 10)
    } else {
      sel_fun[nm] <- "logistic"
    }
  }
  # mirrored selectivity of gears with lengths: estimated separately (noted)
  for (g in intersect(names(mirror), gears)) note("fleet ", g, ": mirrors ", mirror[[g]], " in SS3; estimated separately")
  # indices
  cp <- dat$CPUE; ci <- dat$CPUEinfo; indices <- list(); index.sel <- c(); index.units <- c(); index.time <- c()
  sdi_est <- c()
  if (!is.null(cp) && nrow(cp) && ncol(cp) >= 5) {     # (r4ss returns the CPUEinfo table when there are no index data)
    names(cp)[1:5] <- c("year", "month", "fleet", "obs", "se")
    cp <- cp[cp$year %in% years & cp$fleet > 0, ]
    qo <- ctl$Q_options; qp <- ctl$Q_parms
    for (f in sort(unique(cp$fleet))) {
      nm <- fnames[f]; d <- cp[cp$fleet == f, ]
      u <- ci$Units[ci$Fleet == f]
      if (length(u) && u == 2) { note("index ", nm, " in F units ignored"); next }
      if (length(ci$Errtype[ci$Fleet == f]) && ci$Errtype[ci$Fleet == f] != 0) note("index ", nm, ": non-lognormal error read as lognormal")
      indices[[nm]] <- data.frame(year = d$year, value = d$obs, se = d$se)
      index.units[nm] <- if (length(u) && u == 0) "numbers" else "biomass"
      index.time[nm] <- (stats::median(d$month) - 1) / 12
      index.sel[nm] <- if (nm %in% rec_index) "R" else if (nm %in% gears) nm else if (!is.null(mirror[[nm]]) && mirror[[nm]] %in% gears)
        mirror[[nm]] else { if (!nm %in% fnames[fish]) note("index ", nm, ": no length data for its selectivity; fitted to total biomass"); if (nm %in% gears) nm else "B" }
      if (!is.null(qo) && f %in% qo$fleet && qo$extra_se[qo$fleet == f] > 0) {
        r <- grep(paste0("Q_extraSD.*\\(", f, "\\)"), rownames(qp))
        sdi_est[nm] <- length(r) > 0 && qp$PHASE[r[1]] > 0
      } else sdi_est[nm] <- FALSE
    }
  }
  # life history by sex
  mg <- ctl$MG_parms; gp <- function(pat) { r <- grep(pat, rownames(mg)); if (length(r)) mg$INIT[r[1]] else NA_real_ }
  if (!is.null(ctl$GrowthModel) && ctl$GrowthModel != 1) note("growth model ", ctl$GrowthModel, " read as von Bertalanffy")
  if (!is.null(ctl$natM_type) && ctl$natM_type != 0) note("natural mortality type ", ctl$natM_type, ": first parameter used as constant M")
  A1 <- ctl$Growth_Age_for_L1; A2 <- ctl$Growth_Age_for_L2
  off <- ctl$parameter_offset_approach %||% 1
  sexp <- function(sx) {
    tag <- if (sx == "F") "Fem" else "Mal"
    v <- c(M = gp(paste0("^NatM.*_", tag)), L1 = gp(paste0("^L_at_Amin_", tag)), L2 = gp(paste0("^L_at_Amax_", tag)),
           K = gp(paste0("^VonBert_K_", tag)), cv1 = gp(paste0("^CV_young_", tag)), cv2 = gp(paste0("^CV_old_", tag)),
           a = gp(paste0("^Wtlen_1_", tag)), b = gp(paste0("^Wtlen_2_", tag)))
    v
  }
  vF <- sexp("F")
  lh_from <- function(v) {
    linf <- v[["L1"]] + (v[["L2"]] - v[["L1"]]) / (1 - exp(-v[["K"]] * (A2 - A1)))
    t0 <- A1 + log(1 - v[["L1"]] / linf) / v[["K"]]
    c(linf = linf, k = v[["K"]], t0 = t0, M = v[["M"]], a = v[["a"]], b = v[["b"]], cvl = v[["cv1"]], cvl_old = v[["cv2"]])
  }
  L50 <- gp("^Mat50%_Fem"); slope <- gp("^Mat_slope_Fem")
  if (!is.null(ctl$maturity_option) && !ctl$maturity_option %in% c(1, 2)) note("maturity option ", ctl$maturity_option, ": read as length-logistic")
  L95 <- L50 - log(19) / slope
  fem <- lh_from(vF)
  cvpat <- ctl$CV_Growth_Pattern %||% 0
  if (cvpat %in% c(2, 3)) {                       # SD (cm) at A1 / A2: to CV
    sd2cv <- function(v) { v[["cv1"]] <- v[["cv1"]] / v[["L1"]]; v[["cv2"]] <- v[["cv2"]] / v[["L2"]]; v }
    vFsd <- vF; vF <- sd2cv(vF); fem <- lh_from(vF)
    note("SS3 CV_Growth_Pattern ", cvpat, " (SD of length at A1 / A2): converted to CV ", signif(vF[["cv1"]], 3), " / ", signif(vF[["cv2"]], 3))
  }
  cv_two <- abs(vF[["cv1"]] - vF[["cv2"]]) > 1e-6
  if (cv_two) {
    if (cvpat %in% c(0, 1)) note("CV young ", signif(vF[["cv1"]], 3), " / old ", signif(vF[["cv2"]], 3), " at ages ", A1, " / ",
                                 min(A2, dat$Nages), " (", if (cvpat == 0) "in length at age" else "in age", ")")
    else if (!cvpat %in% c(2, 3)) note("SS3 CV_Growth_Pattern ", cvpat, ": read as CV young / old in length at age")
  }
  srp <- ctl$SR_parms; sr <- function(pat) { r <- grep(pat, rownames(srp)); if (length(r)) srp[r[1], ] else NULL }
  hrow <- sr("steep"); sigrow <- sr("sigmaR")
  if (!ctl$SR_function %in% c(3, 6)) note("stock-recruitment function ", ctl$SR_function, ": read as Beverton-Holt")
  h_est <- !is.null(hrow) && hrow$PHASE > 0
  if (h_est) note("steepness estimated in SS3 (phase ", hrow$PHASE, "): estimated (est_h), bounds and prior from SS3")
  tmax <- dat$Nages
  lhF <- c(fem, L50 = L50, L95 = L95, s = hrow$INIT %||% 0.8, sigR = sigrow$INIT %||% 0.6, tmax = tmax)
  lhpar <- if (nsex == 2) {
    vM <- sexp("M")
    vFo <- if (cvpat %in% c(2, 3)) vFsd else vF          # offsets apply to SS3's own (SD) values
    if (off == 2) { for (p in c("M", "L1", "L2", "K", "cv1", "cv2")) vM[[p]] <- vFo[[p]] * exp(vM[[p]]) }
    else if (off == 3) { vM[["M"]] <- vF[["M"]] * exp(vM[["M"]]); for (p in c("L1", "L2", "K")) vM[[p]] <- vF[[p]] * exp(vM[[p]]) }
    else { if (vM[["L1"]] == 0) { vM[["L1"]] <- vF[["L1"]]; note("male L_at_Amin = 0: set to the female value (SS3 convention)") } }
    for (p in c("a", "b")) if (!is.finite(vM[[p]])) vM[[p]] <- vF[[p]]
    if (cvpat %in% c(2, 3)) vM <- sd2cv(vM)
    list(F = lhF, M = c(lh_from(vM), L50 = L50, L95 = L95))
  } else lhF
  ffem <- gp("^FracFemale"); if (!is.finite(ffem)) ffem <- 0.5
  # age compositions and conditional age-at-length
  ac <- dat$agecomp; caa <- NULL; alk <- NULL; AE <- NULL; ages_m <- 0:tmax
  abin <- dat$agebin_vector
  if (!is.null(ac) && nrow(ac)) {
    names(ac)[1:9] <- c("year", "month", "fleet", "sex", "part", "ageerr", "lo", "hi", "nsamp")
    ac <- ac[ac$year %in% years & abs(ac$fleet) %in% c(fish, surv), ]; ac$fleet <- abs(ac$fleet)
    nab <- length(abin); fcols <- 9 + seq_len(nab); mcols <- 9 + nab + seq_len(nab)
    ae <- as.numeric(names(sort(table(ac$ageerr), decreasing = TRUE))[1])
    if (length(unique(ac$ageerr)) > 1) note("several ageing error definitions; definition ", ae, " used for all")
    aem <- as.matrix(dat$ageerror)[2 * ae - 1:0, , drop = FALSE]
    sdv <- as.numeric(aem[2, seq_along(ages_m)]); mv <- as.numeric(aem[1, seq_along(ages_m)])
    AE <- ageing_error(ages_m, sd = ifelse(sdv <= 0.01, 0, sdv), bias = mv - ages_m - 0.5)
    lbmeth <- dat$Lbin_method %||% 2
    lbv <- if (lbmeth == 1 && !is.null(dat$lbin_vector_pop)) dat$lbin_vector_pop else lbin
    rows <- lapply(seq_len(nrow(ac)), function(i) {
      d <- ac[i, ]; fv <- as.numeric(d[fcols]); mv2 <- if (ncol(ac) >= max(mcols)) as.numeric(d[mcols]) else 0 * fv
      marg <- d$lo <= 1 && (d$hi < 0 || d$hi >= length(lbv)) || d$lo < 0
      sx <- if (nsex == 1 || d$sex == 0) "U" else if (d$sex == 1) "F" else if (d$sex == 2) "M" else "B"
      mk <- function(v, s) data.frame(gear = fnames[d$fleet], year = d$year, sex = s, age = abin, n = v, stringsAsFactors = FALSE)
      out <- if (sx == "B") rbind(mk(fv, "F"), mk(mv2, "M")) else mk(if (sx == "M") mv2 else fv, sx)
      out <- out[out$n > 0, ]
      if (!nrow(out)) return(NULL)
      if (marg) { out$n <- out$n / sum(out$n) * d$nsamp; out$nsamp <- d$nsamp; out$type <- "caa" }
      else { out$len <- lbv[d$lo]; out$type <- "alk"; out$nsamp <- d$nsamp }
      out
    })
    rows <- rows[!vapply(rows, is.null, TRUE)]
    if (length(rows)) {
      all_r <- do.call(rbind, lapply(rows, function(z) { if (!"len" %in% names(z)) z$len <- NA; z }))
      caa <- all_r[all_r$type == "caa", c("gear", "year", "sex", "age", "n", "nsamp")]
      alk <- all_r[all_r$type == "alk", c("gear", "year", "sex", "age", "len", "n")]
      for (g in unique(c(caa$gear, alk$gear))) if (!g %in% gears) {
        note("age data of ", g, " without length data dropped (no selectivity)")
        caa <- caa[caa$gear != g, ]; alk <- alk[alk$gear != g, ]
      }
      if (!nrow(caa)) caa <- NULL
      if (!nrow(alk)) alk <- NULL
    }
  }
  # recruitment deviations, variance adjustments, lambdas
  st <- list(sigR = sigrow$INIT %||% 0.6, catch.sd = if (is.finite(catch_se)) catch_se else 0.05,
             obs_model = "mn", ngtg = max(1, ctl$N_platoon %||% 1))
  if ((ctl$N_platoon %||% 1) > 1) note("platoons: ngtg = ", ctl$N_platoon)
  # F method (SS3 F_Method 2 parameters, 3 hybrid, 4 by fleet): fleets with F as parameters kept, others hybrid
  fmeth <- ctl$F_Method %||% 2
  if (fmeth == 3) st$F_method <- "hybrid"
  if (fmeth %in% c(1, 2)) st$F_method <- "parameter"
  if (fmeth == 4) {
    fp <- ctl$F_4_Fleet_Parms
    pf <- if (is.null(fp) || !nrow(fp)) integer(0) else as.integer(fp[[1]][as.numeric(fp[[3]]) != 99])
    st$F_method <- "auto"; st$F_param_fleets <- fnames[intersect(pf, fish)]
    note("F method 4: F as parameters for ", if (length(st$F_param_fleets)) paste(st$F_param_fleets, collapse = ", ") else "no fleet",
         ", hybrid for the rest")
  }
  if (!is.null(ctl$F_iter)) st$hybrid_iter <- max(4L, as.integer(ctl$F_iter) + 2L)
  if (cv_two) { st$cvl_ages <- c(A1, min(A2, dat$Nages)); st$cvl_pattern <- if (cvpat %in% c(1, 3)) "age" else "length" }
  if (h_est) {
    st$est_h <- TRUE; st$h.bounds <- c(max(0.2, hrow$LO), min(1, hrow$HI))
    pt <- hrow$PR_type %||% 0
    # SS3 type 1 (symmetric beta) uses PR_SD as a shape scaler, not an SD: no CV can be taken from it
    if (pt %in% c(2, 3, 6) && is.finite(hrow$PRIOR) && is.finite(hrow$PR_SD) && hrow$PR_SD > 0) {
      pm <- if (pt == 3) exp(hrow$PRIOR) else hrow$PRIOR
      st$h.prior <- c(pm, if (pt == 3) hrow$PR_SD else hrow$PR_SD / pm)
      note("steepness prior (SS3 type ", pt, "): mean ", round(pm, 3), ", CV ", round(st$h.prior[2], 3), " on the bounded-logit scale")
    } else note("steepness prior: ", if (pt == 1) "SS3 symmetric beta (not converted)" else "none in SS3",
                "; FLacc's flat bounded-logit prior (SD 1.4)")
  }
  if (!is.null(sigrow) && sigrow$PHASE > 0) { st$rec_devs <- "random"; st$est_sigR <- TRUE; note("sigmaR estimated in SS3: random-effect deviations with estimated sigR") }
  if ((ctl$do_recdev %||% 1) == 0) st$rec_devs <- "none" else {
    st$rec_years <- c(max(ctl$MainRdevYrFirst, years[2]), min(ctl$MainRdevYrLast, max(years)))
    if (!is.null(ctl$recdev_early_start) && ctl$recdev_early_start != 0) {
      ne <- if (ctl$recdev_early_start < 0) abs(ctl$recdev_early_start) else max(0, ctl$MainRdevYrFirst - ctl$recdev_early_start)
      st$early_devs <- min(ne, tmax - 1)
    }
    st$bias_adj <- c(ctl$last_early_yr_nobias_adj, ctl$first_yr_fullbias_adj, ctl$last_yr_fullbias_adj,
                     ctl$first_recent_yr_nobias_adj, ctl$max_bias_adj)
    if (any(diff(st$bias_adj[1:4]) < 0)) st$bias_adj <- NULL
  }
  if (nrow(init_catch)) st$init <- "F"
  va <- list()
  if (isTRUE(ctl$DoVar_adjust == 1) && !is.null(ctl$Variance_adjustment_list)) {
    vl <- ctl$Variance_adjustment_list; names(vl)[1:3] <- c("factor", "fleet", "value")
    for (i in seq_len(nrow(vl))) {
      nm <- fnames[vl$fleet[i]]
      if (vl$factor[i] == 1) va$index[nm] <- vl$value[i]
      else if (vl$factor[i] == 4) va$lfd[nm] <- vl$value[i]
      else if (vl$factor[i] == 5) va$alk[nm] <- vl$value[i]
      else note("variance adjustment factor ", vl$factor[i], " ignored")
    }
  }
  if (length(va)) st$var_adj <- va
  if (length(sdi_est)) st$sdi.est <- unname(sdi_est)
  lam <- ctl$lambdas
  if (!is.null(lam) && nrow(lam)) {
    lam <- lam[order(lam$phase), ]; lam <- lam[!duplicated(lam[, c("like_comp", "fleet")], fromLast = TRUE), ]
    for (i in seq_len(nrow(lam))) {
      nm <- fnames[lam$fleet[i]]
      if (lam$like_comp[i] == 1) st$lambda[[nm]] <- lam$value[i]
      else if (lam$like_comp[i] == 4) st$lambda.lfd[[nm]] <- lam$value[i]
      else if (lam$like_comp[i] == 5 && lam$value[i] != 1) note("age lambda of ", nm, " (", lam$value[i], ") applied as variance adjustment")
    }
  }
  if (any(dat$use_meanbodywt %||% 0 > 0)) note("mean body weight data ignored")
  if (isTRUE((ctl$hermaphroditism_option %||% 0) != 0)) note("hermaphroditism ignored (sexes kept apart for life)")
  if (isTRUE(ctl$N_Block_Designs > 0)) note("time blocks ignored (", ctl$N_Block_Designs, " design(s))")
  forecast <- if (!is.null(fore)) list(nyears = fore$Nforecastyrs, SPRtarget = fore$SPRtarget, Btarget = fore$Btarget,
                                       benchmarks = fore$benchmarks, Fcast_years = fore$Fcast_years,
                                       control_rule = fore$ControlRuleMethod, fleet_relative_F = fore$fleet_relative_F)
  lfdq <- FLCore::FLQuants(lfd)
  idx <- if (length(indices)) indices else NULL
  data <- flacc_data(catch = catch, lfd = lfdq, indices = idx, lhpar = lhpar, sel_fun = sel_fun,
                     surveys = setdiff(gears, fnames[fish]), timing = timing,
                     index.sel = index.sel, index.units = index.units, index.time = index.time,
                     ess = ess, years = years, alk = alk, ageing_error = AE, sex_ratio = ffem, caa = caa,
                     age_bins = if (!is.null(ac) && nrow(ac)) abin else NULL)
  if (verbose && length(notes)) { cat("ss3_to_flacc notes:\n"); for (n in unique(notes)) cat(" -", n, "\n") }
  structure(list(data = data, settings = st, fleets = tryCatch(flacc_fleets(data, st), error = function(e) NULL),
                 sel_fixed = if (length(sel_fixed)) sel_fixed else NULL,
                 sel_init = if (length(sel_init)) sel_init else NULL,
                 forecast = forecast, notes = unique(notes), catch = catch, lfd = lfdq, indices = indices,
                 lhpar = lhpar, start = x$start),
            class = "flacc_ss3")
}

#' Fit a Stock Synthesis model with FLacc
#'
#' [ss3_to_flacc()] followed by [fit_flacc()], with the converted settings updated by `settings`.
#' @param dir folder with the SS3 input files.
#' @param settings list of settings to change (e.g. `list(ngtg = 13)`).
#' @param ... passed to [fit_flacc()].
#' @return a `flacc_fit` with element `ss3` (the conversion).
#' @export
fit_ss3_flacc <- function(dir, settings = list(), ...) {
  cv <- ss3_to_flacc(dir)
  st <- utils::modifyList(cv$settings, settings)
  fit <- fit_flacc(cv$data, settings = st, sel_fixed = cv$sel_fixed, sel_init = cv$sel_init, ...)
  fit$ss3 <- cv
  fit
}
