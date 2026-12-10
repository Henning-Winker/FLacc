# Sex-structured FLOSS operating model (om_sex) for FLacc tests: a hake-like stock with
# sex-specific growth, one trawl fleet and a survey. Data per iteration: total catch, survey biomass
# index, unsexed fleet lengths, sexed survey lengths and sexed survey age-length samples.
suppressPackageStartupMessages({library(FLCore); library(FLOSS)})

sex_lh <- function() lh_sex(list(linf = 100, k = 0.12, t0 = -0.5, a = 6e-6, b = 3.1, L50 = 45, L95 = 60, M = 0.25,
                                 cvl = 0.1),
                            linf = 70, k = 0.18, L50 = 35, L95 = 45)
sex_sel <- function() list(trawl = list(type = "logistic", L50 = 35, L95 = 50))
sex_survey_sel <- function() list(type = "logistic", L50 = 15, L95 = 25)

# numbers at length by sex in the population at time tau of year y (iteration i), through a survey selectivity
pop_len_sex <- function(om, y, i, tau, sel) {
  st <- om$stock; lens <- om$lens; ages <- as.numeric(dimnames(st)$age); mid <- lens + diff(lens[1:2]) / 2
  lapply(c(F = "F", M = "M"), function(s) {
    z <- harvest(st)[, ac(y), s, , , i, drop = TRUE] + m(st)[, ac(y), s, , , i, drop = TRUE]
    n <- stock.n(st)[, ac(y), s, , , i, drop = TRUE] * exp(-tau * z)
    K <- alk_floss(om$lh[[s]], ages, lens, tau)
    list(N = n * K * rep(FLOSS:::sel_len_floss(sel, mid), each = length(ages)), mid = mid)   # age x len
  })
}

build_sex_om <- function(nsim = 5, years = 1980:2025, seed = 1, sigR = 0.5) {
  lh <- sex_lh(); sel <- sex_sel()
  stk <- stock_sex(lh, sel, tmax = 20, years = years[1:3], lens = seq(0, 140, by = 2))
  sr <- sr_sex(stk, s = 0.75, R0 = 1e6)
  rp <- refpts_sex(stk, sr)
  fa <- fapic_fudc(years, nsim = nsim, fref = rp["Fmsy"], f0 = 0.1, fhi = 2, flo = 0.8, sigmaF = 0.1, seed = seed)
  om <- om_sex(stk, sr, fapic = fa, years = years, sigR = sigR, seed = seed)
  om
}

# data of iteration i for flacc_data()
sex_data <- function(om, i = 1, seed = i, lfd_years = 2000:2025, alk_years = 2016:2025, tau_s = 0.1,
                     n_lfd = 300, n_surv = 500, n_alk = 200, cv_idx = 0.2, sexed_fleet = FALSE) {
  set.seed(seed)
  st <- om$stock; yrs <- om$years; lens <- om$lens; ages <- as.numeric(dimnames(st)$age)
  ssel <- sex_survey_sel()
  # catch (both sexes), index (survey biomass at tau_s)
  cq <- unitSums(catch(st))[, , , , , i]
  catch <- FLQuants(trawl = FLQuant(c(cq), dimnames = list(age = "all", year = yrs)))
  ib <- vapply(lfd_years, function(y) {
    p <- pop_len_sex(om, y, i, tau_s, ssel)
    sum(vapply(c("F", "M"), function(s) sum(colSums(p[[s]]$N) * om$lh[[s]]$a * p[[s]]$mid^om$lh[[s]]$b), 0))
  }, 0)
  iv <- ib * exp(stats::rnorm(length(ib), 0, cv_idx) - cv_idx^2 / 2)
  idx <- list(survey = data.frame(year = lfd_years, value = iv / mean(iv), se = cv_idx))
  # fleet lengths (unsexed or sexed), survey lengths (sexed)
  lf <- lfd_sex(om, fleet = "trawl", n = n_lfd, sexed = sexed_fleet, years = lfd_years, timing = 0.5, iter = i)
  ls <- FLQuant(0, dimnames = list(len = lens, year = lfd_years, unit = c("F", "M")), units = "cm")
  for (y in lfd_years) {
    p <- pop_len_sex(om, y, i, tau_s, ssel)
    pr <- c(colSums(p$F$N), colSums(p$M$N))
    x <- stats::rmultinom(1, n_surv, pr / sum(pr))[, 1]
    ls[, ac(y), "F"] <- x[seq_along(lens)]; ls[, ac(y), "M"] <- x[length(lens) + seq_along(lens)]
  }
  # survey age-length samples (joint over sex, age and length)
  alk <- do.call(rbind, lapply(alk_years, function(y) {
    p <- pop_len_sex(om, y, i, tau_s, ssel)
    grid <- expand.grid(age = ages, len = lens, sex = c("F", "M"), stringsAsFactors = FALSE)
    pr <- c(c(p$F$N), c(p$M$N))
    x <- stats::rmultinom(1, n_alk, pr / sum(pr))[, 1]
    g <- grid[x > 0, ]; g$n <- x[x > 0]; g$year <- y; g$gear <- "survey"; g
  }))
  list(catch = catch, lfd = FLQuants(trawl = lf, survey = ls), indices = idx, alk = alk,
       lhpar = list(F = unlist(om$lh$F), M = unlist(om$lh$M)), tau_s = tau_s)
}

sex_truth <- function(om, i = 1, y = max(om$years)) {
  tr <- om$truth
  tr[tr$iter == i & tr$year == y, ]
}
