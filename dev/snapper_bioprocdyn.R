# FLacc test on the BioProcDyn snapper OM (mse/R/om_snapper.R): FLOSS Lutjanus bohar, one fleet
# (linefish, logistic), 1975-2025; Linefish lengths at timing 0.5, survey (dome) lengths at 0.25,
# survey biomass index 1995-2025 (timing 0.25), CPUE 1990-2025 (timing 0.5). True biology.
# Run from a folder that has BioProcDyn cloned in ../bioprocdyn (or set bp).
library(FLCore); library(FLBRP); library(FLasher); library(ggplotFL); library(mse); library(FLRef); library(FLOSS)
library(FLacc)
bp <- Sys.getenv("BIOPROCDYN", "../bioprocdyn/mse")

if (!exists("snap")) {
  source(file.path(bp, "R/oem_lfdidx.R"))
  src <- readLines(file.path(bp, "R/om_snapper.R")); src <- src[seq_len(grep("^amat <-", src) - 1)]
  eval(parse(text = src))
  args0 <- list(y0 = y0, iy = iy, ay = iy, dy = iy, dys = iy, it = nsim, frq = 1, management_lag = 1)
  obs <- sampling.lfdidx.oem(window(stock(om), end = iy), deviances(oem), observations(oem),
                             args = args0, tracking = NULL, om_gears = gears)
  snap <- list(stock = window(stock(om), end = iy), catch = catch(obs$stk), lfd = attr(obs$stk, "lfd"),
               idx = obs$idx, sp = sp, refpts = rpts)
}

snapper_data <- function(snap, i = 1, ess = 50) {
  sp <- snap$sp; lh <- sp$lh
  lhpar <- list(linf = lh$linf, k = lh$k, t0 = lh$t0, M = lh$M, s = lh$s, sigR = lh$sigR, tmax = lh$tmax)
  stk_i <- iter(snap$stock, i)
  lfd <- FLQuants(lapply(snap$lfd, function(x) iter(x, i)))
  catch <- FLQuants(Linefish = iter(snap$catch, i))
  idx <- FLIndices(lapply(snap$idx, function(x) iter(x, i)))
  flacc_data(catch = catch, lfd = lfd, indices = idx, lhpar = lhpar, at_age = flacc_biol_stock(stk_i),
             sel_fun = c(Linefish = "logistic", Survey = "dsnormal"), surveys = "Survey",
             timing = list(Linefish = 0.5, Survey = 0.25),
             index.sel = c(Survey = "Survey", CPUE = "Linefish"), index.time = c(Survey = 0.25, CPUE = 0.5),
             ess = ess)
}

truth_snapper <- function(snap, i, y = 2025) {
  s <- iter(snap$stock, i); rp <- snap$refpts
  c(SSB_SSB0 = c(ssb(s)[, ac(y)]) / c(rp["B0"]), SSB_SSBmsy = c(ssb(s)[, ac(y)]) / c(rp["Bmsy"]),
    Fapical = max(c(harvest(s)[, ac(y)])))
}
