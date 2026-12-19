# Two-sex reef snapper FLOSS OM for the FLacc paper (Part A) and user guide (HW 19 Dec).
# Females = FLOSS reef snapper (Lutjanus bohar: Linf 71.4, k 0.212, t0 -0.1, M 0.325, h 0.68); males Linf 0.7 x female,
# k 0.3, equal M (FLicc paper "more contrast" case). Reef fleets and selectivities (traps, gillnet, linefish) with fixed
# relative catchability; growth morphs (gtg_settings()); the apical-F history of the single-sex reef snapper iterations
# (reef_gtg_lutjanus_bohar_n50.rds), after ten unfished burn-in years (1961-70), so the two designs share exploitation.
# Data per iteration: catch by fleet (CV 0.1), survey biomass index 2001-2025 (CV 0.25, start of year), unsexed traps
# (2021-25, 200 a year) and gillnet (2016-25, 300) lengths, sexed linefish (2011-25, 300) and survey (2001-25, 300)
# lengths, linefish age-length samples (2021-25, 200 a year, sexed).
.libPaths(c("/root/claude-science-work/claude-042486f3/.cache/Rlib", .libPaths()))
suppressPackageStartupMessages({library(FLCore); library(FLOSS)})
CACHE <- "/root/claude-science-work/claude-042486f3/.cache"

snapper_sex_om <- function(nsim = 50, male = list(linf_mult = 0.7, k = 0.3), relq = c(traps = 0.1, gillnet = 0.35, linefish = 0.495),
                           R0 = 1000, seed = 1, gtg = TRUE) {
  ref <- readRDS(file.path(CACHE, "reef_gtg_lutjanus_bohar_n50.rds"))
  sp <- ref$oms[[1]]$species; lh <- sp$lh
  fem <- list(linf = lh$linf, k = lh$k, t0 = lh$t0, a = lh$a / 1000, b = lh$b, L50 = lh$lm, L95 = lh$lm * 1.15, M = lh$M, cvl = 0.1)
  lhs <- lh_sex(fem, linf = male$linf_mult * lh$linf, k = male$k)
  h <- harvest(ref$oms[[1]]$stock)[, , , , , seq_len(nsim)]           # total F at age of the single-sex iterations
  fa <- FLQuant(c(apply(h@.Data, c(2, 6), max)), dimnames = list(age = "all", year = dimnames(h)$year, iter = seq_len(nsim)))
  # ten unfished burn-in years (with recruitment variation), so the stock enters the first data year unfished
  y0 <- as.numeric(dimnames(fa)$year); burn <- (y0[1] - 10):(y0[1] - 1)
  # a tiny F, not 0: om_sex() takes the harvest pattern from the first year (FLasher effort), and 0 would keep F at 0
  fb <- FLQuant(1e-4, dimnames = list(age = "all", year = c(burn, y0), iter = seq_len(nsim)))
  fb[, ac(y0)] <- fa; fa <- fb; years <- c(burn, y0)
  stk <- stock_sex(lhs, sp$sel, relq = relq[names(sp$sel)], tmax = lh$tmax, years = years[1:3],
                   lens = seq(0, ceiling(1.3 * lh$linf), by = 2))
  sr <- sr_sex(stk, s = lh$s, R0 = R0, gtg = if (isTRUE(gtg)) TRUE else NULL)
  om <- om_sex(stk, sr, fapic = fa, years = years, sigR = lh$sigR, rho = lh$rho, seed = seed, gtg = if (isTRUE(gtg)) TRUE else NULL)
  om$species <- sp; om$relq <- relq
  om
}

# survey selectivity of the reef OEM; biomass at length from the lengths of the bins' mid points
snapper_survey_sel <- function(linf = 71.4) {   # reef OEM survey selectivity is relative to Linf
  s <- reef_oem()$survey$sel; s$L50 <- s$L50 * linf; s$L95 <- s$L95 * linf; s }

snapper_sex_data <- function(om, i = 1, seed = 100 + i, first = 1971, cv_catch = 0.1, cv_idx = 0.25, svy_years = 2001:2025,
                             lfd = list(traps = list(y = 2021:2025, n = 200, sexed = FALSE),
                                        gillnet = list(y = 2016:2025, n = 300, sexed = FALSE),
                                        linefish = list(y = 2011:2025, n = 300, sexed = TRUE)),
                             n_svy = 300, alk = list(fleet = "linefish", y = 2021:2025, n = 200)) {
  set.seed(seed)
  st <- om$stock; yrs <- om$years[om$years >= first]; lens <- om$lens; mid <- lens + diff(lens[1:2]) / 2
  # catch by fleet: catch at age by sex split by each fleet's share of F at age
  sf <- om$sel_fleet %||% attr(st, "sel_fleet"); fl <- names(sf); tot <- Reduce(`+`, sf)
  cw <- lapply(setNames(fl, fl), function(f)
    c(quantSums(unitSums(catch.n(st)[, ac(yrs), , , , i] * (sf[[f]] / tot)[, rep(1, length(yrs)), ] * catch.wt(st)[, ac(yrs), , , , i]))))
  share <- do.call(cbind, cw); share <- share / rowSums(share)          # fleet shares of the catch weight by year
  ctrue <- om$truth$catch[om$truth$iter == i][match(yrs, om$truth$year[om$truth$iter == i])]
  catch <- FLQuants(lapply(setNames(fl, fl), function(f)
    FLQuant(ctrue * share[, f] * exp(stats::rnorm(length(yrs), 0, cv_catch) - cv_catch^2 / 2),
            dimnames = list(age = "all", year = yrs), units = "t")))
  # survey: expected numbers at length by sex at the start of the year -> biomass index; sexed length samples
  ssel <- snapper_survey_sel()
  ex <- lfd_sex(om, fleet = NULL, survey_sel = ssel, n = Inf, sexed = TRUE, years = svy_years, timing = 0, iter = i)
  wl <- function(s) om$lh[[s]]$a * mid^om$lh[[s]]$b
  ib <- vapply(ac(svy_years), function(y) sum(ex[, y, "F"] * wl("F")) + sum(ex[, y, "M"] * wl("M")), 0)
  iv <- ib * exp(stats::rnorm(length(ib), 0, cv_idx) - cv_idx^2 / 2)
  idx <- list(survey = data.frame(year = svy_years, value = iv / mean(iv), se = sqrt(log(1 + cv_idx^2))))
  lf <- lapply(lfd, function(x) NULL)
  for (f in names(lfd)) lf[[f]] <- lfd_sex(om, fleet = f, n = lfd[[f]]$n, sexed = lfd[[f]]$sexed, years = lfd[[f]]$y, iter = i)
  lf$survey <- lfd_sex(om, fleet = NULL, survey_sel = ssel, n = n_svy, sexed = TRUE, years = svy_years, timing = 0, iter = i)
  # age-length samples from the linefish catch, joint over sex, age and length
  a <- alk_sample_sex(om, alk$fleet, n = alk$n, years = alk$y, iter = i)
  ak <- do.call(rbind, lapply(names(a), function(s) do.call(rbind, lapply(names(a[[s]]), function(y) {
    m <- as(a[[s]][[y]], "array"); m <- matrix(m, nrow = dim(m)[1], dimnames = dimnames(m)[1:2])
    g <- which(m > 0, arr.ind = TRUE)
    data.frame(age = as.numeric(rownames(m)[g[, 1]]), len = as.numeric(colnames(m)[g[, 2]]), sex = s, n = m[g],
               year = as.numeric(y), gear = alk$fleet)
  }))))
  list(catch = catch, lfd = FLQuants(lf), indices = idx, alk = ak, svy_sel = ssel,
       lhpar = list(F = unlist(om$lh$F), M = unlist(om$lh$M)), sel = om$species$sel)
}

# FLacc data from snapper_sex_data(): mode "full" (catch, index, all lengths, ALK), "cl" (catch and fleet lengths),
# sexes 2 (sex-structured) or 1 (pooled, female growth unless lh given); alk TRUE adds the linefish age-length samples
snapper_flacc_data <- function(dd, mode = c("full", "cl"), sexes = 2, alk = TRUE, lh = NULL) {
  mode <- match.arg(mode)
  ex <- list(s = dd$s %||% 0.68, sigR = 0.437, tmax = 16)
  lhF <- c(as.list(dd$lhpar$F), ex); lhM <- c(as.list(dd$lhpar$M), ex)
  lfd <- dd$lfd
  if (mode == "cl") lfd <- lfd[c("traps", "gillnet", "linefish")]
  if (sexes == 1) lfd <- FLQuants(lapply(lfd, function(x) if (dim(x)[3] > 1) unitSums(x) else x))
  gears <- names(lfd)
  sel_fun <- c(traps = "dsnormal", gillnet = "normal", linefish = "logistic", survey = "logistic")[gears]
  timing <- setNames(lapply(gears, function(g) if (g == "survey") 0 else "continuous"), gears)
  ess <- c(traps = 50, gillnet = 50, linefish = 50, survey = 50)[gears]
  args <- list(catch = dd$catch, lfd = lfd, lhpar = if (sexes == 2) list(F = lhF, M = lhM) else (lh %||% lhF),
               sel_fun = sel_fun, timing = timing, ess = ess)
  if (mode == "full") args <- c(args, list(indices = dd$indices, surveys = "survey", index.sel = c(survey = "survey"),
                                           index.time = c(survey = 0)))
  if (alk && sexes == 2) args$alk <- dd$alk
  if (alk && sexes == 1) { a <- dd$alk; a$sex <- NULL; args$alk <- aggregate(n ~ age + len + year + gear, a, sum) }
  do.call(flacc_data, args)
}

snapper_sex_truth <- function(om, i = 1, y = max(om$years)) { tr <- om$truth; tr[tr$iter == i & tr$year == y, ] }

if (sys.nframe() == 0 || isTRUE(get0("RUN_BUILD", ifnotfound = FALSE))) {
  ns <- get0("RUN_NSIM", ifnotfound = 50)
  t0 <- Sys.time(); om <- snapper_sex_om(nsim = ns)
  saveRDS(om, file.path(CACHE, sprintf("snapper_sex_om_n%d.rds", ns)))
  cat("OM built:", ns, "iterations in", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n")
}
