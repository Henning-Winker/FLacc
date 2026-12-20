# Bridge from the seasonal-spatial (ssa) inputs to the core FLacc model: the same stock (seasons x areas x sexes, sex
# change, retention and discards) as data and settings of fit_flacc(), so the core model can be checked against the
# ssa engine and SS3. Built from ss3rep_to_flacc_ssa(); the ssa engine is kept as a test.

#' SS3 seasonal-spatial input to the core FLacc model
#'
#' Translates the input of [ss3rep_to_flacc_ssa()] (an SS3 model with seasons, areas without movement, two sexes with
#' hermaphroditism, fleets by area with retention and discards) into data and settings of the core model
#' ([fit_flacc()]): SS3's length keys at the start and middle of each season (`data$biol$keys`), M by season and age,
#' fecundity at age, sex change at the start of every season, areas with the recruitment split and its random-walk
#' deviations, retention with random-walk deviations of the inflection, catch by season with F as parameters or
#' hybrid, initial F by season and fleet with the equilibrium catch, discards, length samples by fleet, season and
#' partition (linked gears), CompressBins and addtocomp, and indices.
#' @param d a `flacc_ssa_input` ([ss3rep_to_flacc_ssa()]).
#' @return list with `data`, `settings`, `sel_init`, `start` (SS3's estimates as a partial parameter list) and `names`.
#' @export
ssa_to_flacc <- function(d) {
  ny <- d$ny; nse <- d$nseas; nf <- d$nf; nx <- d$nsex; na <- d$na; nl <- d$nl; dur <- d$dur
  sst <- c(0, cumsum(dur)[-nse]); smid <- sst + dur / 2
  fn <- d$fleets; fish <- fn[d$fish]; surv <- fn[d$surv]
  pn <- c("whole", "disc", "ret")
  # length keys by time: season start (beg) and middle (mid) for each season; samples at other times take the key of
  # their sub-season (SS3: u = 1 begin, 2 middle)
  kt <- c(sst, smid); kP <- c(lapply(seq_len(nse), function(q) lapply(seq_len(nx), function(x) d$bio[[q]][[x]]$alk_beg)),
                              lapply(seq_len(nse), function(q) lapply(seq_len(nx), function(x) d$bio[[q]][[x]]$alk_mid)))
  addkey <- function(tau, q, u) {
    if (any(abs(kt - tau) < 1e-7)) return(invisible())
    kt <<- c(kt, tau); kP[[length(kP) + 1]] <<- lapply(seq_len(nx), function(x) if (u == 1) d$bio[[q]][[x]]$alk_beg else d$bio[[q]][[x]]$alk_mid)
  }
  tf_of <- function(month, q) min(max((month - (1 + 12 * sum(dur[seq_len(q - 1)]))) / (12 * dur[q]), 0), 1)
  # biology by sex: M by season and age, weight at the start of the year, fecundity at age (maturity x weight)
  ab <- stats::coef(stats::lm(log(d$wl[[1]]) ~ log(d$lmid))); wa <- exp(ab[1]); wb <- ab[2]
  bs <- lapply(seq_len(nx), function(x) {
    Msa <- t(vapply(seq_len(nse), function(q) d$bio[[q]][[x]]$M, numeric(na)))
    wt <- as.vector(d$bio[[1]][[x]]$alk_beg %*% d$wl[[x]]); cwt <- as.vector(d$bio[[1]][[x]]$alk_mid %*% d$wl[[x]])
    list(linf = max(d$lmid), k = 0.5, t0 = 0, M_a = colSums(Msa * dur), M_sa = Msa, wt_a = wt,
         mat_a = ifelse(wt > 0, d$fec[[x]] / wt, 0), cwt_a = cwt, L50 = stats::median(d$lmid), L95 = max(d$lmid),
         a = unname(wa), b = unname(wb), cvl = 0.1, cvl_old = 0.1, gtg_bio = FALSE, laa = NULL)
  })
  names(bs) <- c("F", "M")[seq_len(nx)]
  # length samples: one gear per fleet, season and partition (surveys: per season), linked to the fleet
  cm <- do.call(rbind, lapply(seq_along(d$comps), function(i) { z <- d$comps[[i]]
    data.frame(i = i, f = z$f, y = z$y, s = z$s, u = z$u, part = z$part, sexes = z$sexes, month = z$month, N = z$N, nkeep = z$nkeep, add = z$add) }))
  cm$gear <- ifelse(cm$f %in% d$fish, paste(fn[cm$f], paste0("s", cm$s), pn[cm$part + 1], sep = "_"), paste(fn[cm$f], paste0("s", cm$s), sep = "_"))
  pg <- unique(cm$gear)
  gears <- c(fn, pg)
  comps <- list(); comp_fleet <- list(); comp_part <- list(); nkeep <- list(); addc <- c()
  empty <- function(g, tau, survey) list(gear = g, obs = matrix(0, ny, nl), n = stats::setNames(rep(0, ny), d$years), ess = stats::setNames(rep(0, ny), d$years),
    timing = list(tau = tau, w = 1, type = "point"), survey = survey, obsF = matrix(0, ny, nl), obsM = matrix(0, ny, nl), obsU = matrix(0, ny, nl),
    ess_s = stats::setNames(rep(0, ny), d$years), ess_u = stats::setNames(rep(0, ny), d$years), sexed = nx == 2)
  for (g in fn) comps[[g]] <- empty(g, 0.5, g %in% surv)
  pad <- function(v) c(v, rep(0, nl - length(v)))
  for (g in pg) {
    sub <- cm[cm$gear == g, ]; f <- sub$f[1]; q <- sub$s[1]
    tau <- if (f %in% d$fish) smid[q] else { t1 <- sst[q] + tf_of(sub$month[1], q) * dur[q]; addkey(t1, q, sub$u[1]); t1 }
    cp <- empty(g, tau, !(f %in% d$fish))
    for (r in seq_len(nrow(sub))) {
      z <- d$comps[[sub$i[r]]]; y <- z$y; k <- z$nkeep
      if (z$sexes == 3 && nx == 2) { cp$obsF[y, ] <- pad(z$obs[seq_len(k)]); cp$obsM[y, ] <- pad(z$obs[k + seq_len(k)]); cp$ess_s[y] <- z$N }
      else { cp$obsU[y, ] <- pad(z$obs[seq_len(k)]); cp$ess_u[y] <- z$N }
      cp$ess[y] <- z$N; cp$n[y] <- z$N
    }
    cp$obs <- cp$obsU + cp$obsF + cp$obsM
    comps[[g]] <- cp
    comp_fleet[[g]] <- fn[f]
    if (f %in% d$fish) comp_part[[g]] <- c("total", "discard", "retained")[sub$part[1] + 1]
    if (sub$nkeep[1] < nl) nkeep[[g]] <- sub$nkeep[1]
    addc[g] <- sub$add[1]
  }
  # indices (one timing each)
  idx <- lapply(names(d$idx), function(nm) {
    ix <- d$idx[[nm]]; q <- ix$s[1]; tau <- sst[q] + ix$tf[1] * dur[q]; addkey(tau, q, ix$u[1])
    if (length(unique(ix$s)) > 1 || length(unique(round(ix$tf, 6))) > 1) warning("index ", nm, ": several timings, the first used")
    o <- se <- rep(NA_real_, ny); o[ix$y] <- ix$obs; se[ix$y] <- ix$se
    list(name = nm, obs = o, se = se, sel = fn[ix$f], units = ix$units, tau = tau)
  })
  names(idx) <- names(d$idx)
  # catch by season (fishing fleets), equilibrium catch, discards
  Cs <- d$C[, , d$fish, drop = FALSE]
  disc <- data.frame(year = d$years[d$disc$y], fleet = fn[d$disc$f], obs = d$disc$obs, cv = d$disc$sd / d$disc$obs, season = d$disc$s)
  disc <- disc[d$disc$used %||% rep(TRUE, nrow(disc)), ]
  biol <- structure(list(linf = bs[[1]]$linf, k = 0.5, t0 = 0, M_a = bs[[1]]$M_a, h = d$sr$h, sigR = d$sr$sigR, ages = d$ages,
                         wt_a = bs[[1]]$wt_a, mat_a = bs[[1]]$mat_a, cwt_a = bs[[1]]$cwt_a, L50 = bs[[1]]$L50, L95 = bs[[1]]$L95,
                         a = bs[[1]]$a, b = bs[[1]]$b, gtg_bio = FALSE, sexes = names(bs), nsex = nx, bs = bs, sex_ratio = d$sexratio,
                         keys = list(tau = kt, P = kP, znodes = list(tau = smid, w = dur))), class = "flacc_biol")
  data <- list(years = d$years, fleets = fish, gears = gears, surveys = setdiff(gears, fish), C = apply(Cs, c(1, 3), sum),
               wtatage = NULL, LB = d$lbin, Lmid = d$lmid, comps = comps[gears], indices = idx,
               sel_fun = stats::setNames(rep("ss3_logistic", length(gears)), gears), biol = biol, alks = NULL, caas = NULL,
               ageing_error = NULL, ageing_errors = NULL, C_season = Cs, age_bins = NULL, discards = disc,
               C_eq = d$Ceq[, d$fish, drop = FALSE])
  dimnames(data$C) <- NULL
  # settings
  ret <- list()
  for (f in d$fish) { rt <- d$ret[[f]]; if (is.null(rt)) next
    ret[[fn[f]]] <- list(infl = rt$par[1], width = rt$par[2], asym = rt$asym, dmort = 1, est = rt$est,
                         dev = if (length(rt$dev_years)) list(years = rt$dev_years, se = rt$dev_se, rw = rt$rwalk, start = rt$dev_value)) }
  Fi <- matrix(0, nse, length(fish)); for (i in seq_len(nrow(d$initF))) Fi[d$initF$seas[i], match(fn[d$initF$fleet[i]], fish)] <- d$initF$F[i]
  fpar <- unique(fn[d$Fpar$f])
  ar <- d$rd_dev
  areas <- list(names = paste0("area", seq_len(d$nareas)), fleets = stats::setNames(paste0("area", d$farea[d$fish]), fish),
                gears = stats::setNames(paste0("area", d$farea[d$surv]), surv),
                rec_frac = exp(d$rd_base) / sum(exp(d$rd_base)), est = any(d$rd_est),
                dev = if (!is.null(ar)) list(years = range(ar$years), sd = ar$se, type = if (ar$rwalk) "rw" else "iid"))
  sr <- d$sr
  settings <- list(nseason = nse, season_dur = dur, sex_change = if (d$hopt != 0) list(from = if (d$hopt == -1) "M" else "F", rate = d$hrate[[1]], timing = "season", eq = "ss3"),
                   areas = areas, retention = ret, comp_fleet = comp_fleet, comp_part = comp_part, comp_nkeep = nkeep, comp_catch = TRUE,
                   add_to_comp = list(len = addc), catch_lik = "ss3", catch.sd = d$catch_se, catch_eq_sd = d$catch_se,
                   init = "F", Finit = Fi, F_method = stats::setNames(ifelse(fish %in% fpar, "parameter", "hybrid"), fish), hybrid_iter = 8,
                   discard_lik = "normal", obs_model = "mn", catch_wt = "selected", ngtg = 1, sdi.est = FALSE,
                   sigR = sr$sigR, rho_R = sr$rho, rec_years = range(sr$dev_years), rec_main = range(sr$main_years),
                   rec_sum0 = if (isTRUE(sr$sum0)) "exact", comp_sex_joint = TRUE, bias_adj = sr$badj, est_h = FALSE, rec_first = "sr")
  sel_init <- stats::setNames(lapply(seq_along(gears), function(j) {
    f <- if (j <= nf) j else match(comp_fleet[[gears[j]]], fn)
    stats::setNames(d$sel[[f]]$par, c("inflection", "width95")) }), gears)
  # SS3's estimates as start values (partial parameter list, core names)
  st <- list(log_R0 = sr$lnR0, rdev = { v <- rep(0, ny); v[match(sr$dev_years, d$years)] <- sr$dev_start; v },
             area_x = d$rd_base[-1] - d$rd_base[1], area_dev = if (!is.null(ar)) matrix(ar$value * ar$se, ncol = 1),
             ret_par = do.call(rbind, lapply(d$fish, function(f) c(d$ret[[f]]$par[1], log(d$ret[[f]]$par[2])))),
             ret_dev = unlist(lapply(d$fish, function(f) d$ret[[f]]$dev_value)),
             log_Finit = log(pmax(as.vector(Fi), 1e-12)))
  lf <- matrix(log(0.2), ny * nse, length(fish))
  for (i in seq_len(nrow(d$Fpar))) lf[(d$Fpar$y[i] - 1) * nse + d$Fpar$s[i], match(fn[d$Fpar$f[i]], fish)] <- log(max(d$Fpar$F[i], 1e-12))
  st$log_F <- lf
  class(data) <- "flacc_data"   # as flacc_data(): print(), plot()
  list(data = data, settings = settings, sel_init = sel_init, start = st, names = list(fish = fish, surveys = surv, comp_gears = pg))
}
