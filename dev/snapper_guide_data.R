# Two-sex reef snapper data for the FLacc user guide (inst/extdata/snapper.rds), from the FLicc paper's sex-structured
# snapper operating model (FLiccPaper branch snapper-sex, analysis/dev/snapper_sex.R), stronger-contrast case:
#   females = FLOSS reef snapper (Lutjanus bohar: Linf 71.4, k 0.212, t0 -0.1, M 0.325, L50 34.5, h 0.68),
#   males Linf 0.7 x female (49.98), k 0.3, t0 -0.1, same M; 15 growth morphs (CV of Linf 0.1);
#   reef fleets and selectivities (traps, gillnet, linefish), catchability after the reef cut (0.1, 0.35, 0.495);
#   apical F 1970-2025 up-down-constant (peak near F at SPR 0.2, final F at SPR 0.47), sigmaF 0.15; sigmaR 0.5.
# Needs FLOSS branch sex-alk-gtg (bio_sex() draws aged fish from the growth morphs), as the FLicc paper.
# FLacc data (iteration ITER of NIT): catch by fleet 1970-2025 (true catch weight, CV 0.1); a survey biomass index
# 2001-2025 (start of year, CV 0.25) with sexed survey lengths (300 a year); unsexed traps (2021-25, 200 a year) and
# gillnet (2016-25, 300) lengths; sexed linefish lengths (2011-25, 300); 200 aged fish a year from the linefish catch
# 2021-25 (sexed, month of capture, keyed by quarter). Truth: SSB/SSB0 (female SSB) and F by year.
# Run from the FLacc root: Rscript dev/snapper_guide_data.R
.libPaths(c("/root/claude-science-work/claude-042486f3/.cache/Rlib", .libPaths()))
suppressPackageStartupMessages({ library(FLCore); library(FLOSS) })
NIT <- 20; ITER <- 1; om_seed <- 123                     # as analysis/config.R of the FLicc paper
yrs_om <- 1970:2025
sp <- load_species("lutjanus_bohar")
lhF <- with(sp$lh, list(linf = linf, k = k, t0 = t0, a = a, b = b, L50 = lm, M = M, cvl = 0.1))
male <- list(linf = 0.7 * lhF$linf, k = 0.3, t0 = -0.1, M = lhF$M)
relq <- c(traps = 0.1, gillnet = 0.7 * 0.5, linefish = 0.9 * 0.55)
lens <- seq(0, 100, by = 2)
om_gtg <- gtg_settings(n = 15, maxsd = 2.5, cv = 0.1)
build <- function(lh) {
  stk <- stock_sex(lh, sp$sel, relq = relq, tmax = sp$lh$tmax, years = yrs_om, lens = lens)
  Gs <- gtg_sex(stk, om_gtg); sr <- sr_sex(stk, s = sp$lh$s, R0 = 1000, gtg = Gs)
  list(stk = stk, Gs = Gs, sr = sr)
}
t0 <- Sys.time()
b <- list(dim = build(lh_sex(lhF, male)), ctl = build(lh_sex(lhF)))
fg <- seq(0, 1.5, by = 0.005); e <- eq_sex_gtg(b$ctl$Gs, b$ctl$sr, F = fg)
fspr <- function(p) stats::approx(e$spr, fg, p)$y
fa <- fapic_fudc(yrs_om, nsim = NIT, fref = fspr(0.47), f0 = 0.1, fhi = fspr(0.2) / fspr(0.47), flo = 1,
                 sigmaF = 0.15, breaks = c(0.5, 0.6), spread = 0.25, seed = om_seed)
set.seed(om_seed + 1)
dev <- FLQuant(exp(rnorm((length(yrs_om) - 1) * NIT, 0, 0.5) - 0.5^2 / 2),
               dimnames = list(age = 0, year = yrs_om[-1], iter = seq_len(NIT)))
om <- om_sex(b$dim$stk, b$dim$sr, fa, nsim = NIT, deviances = dev, gtg = b$dim$Gs)
cat("OM:", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n")

# ---- data of one iteration ----------------------------------------------------------------------------------------
snapper_data <- function(i) {
  set.seed(100 + i)
  mid <- lens + 1; fleets <- names(relq)
  cw <- sapply(fleets, function(g) sapply(as.character(yrs_om), function(y) sum(sapply(c("F", "M"), function(s)
    sum(FLOSS:::gtg_sex_len(om, s, y, i, lens, fleet = g) * om$lh[[s]]$a * mid^om$lh[[s]]$b)))))
  cw <- cw / 1000                                            # g -> kg (the OM is in relative numbers, R0 = 1000)
  catch <- FLQuants(lapply(stats::setNames(fleets, fleets), function(g)
    FLQuant(cw[, g] * exp(stats::rnorm(length(yrs_om), 0, 0.1) - 0.1^2 / 2), dimnames = list(age = "all", year = yrs_om), units = "t")))
  # survey: start of year, logistic selectivity of the reef OEM (relative to Linf), biomass index and sexed lengths
  ssel <- reef_oem()$survey$sel; ssel$L50 <- ssel$L50 * lhF$linf; ssel$L95 <- ssel$L95 * lhF$linf
  svy <- 2001:2025
  # biomass index: absolute selected numbers at length from the morphs (lfd_sex(n = Inf) gives proportions) x weight
  ib <- vapply(as.character(svy), function(y) sum(vapply(c("F", "M"), function(s)
    sum(FLOSS:::gtg_sex_len(om, s, y, i, lens, fleet = NULL, survey_sel = ssel, timing = 0) * om$lh[[s]]$a * mid^om$lh[[s]]$b), 0)), 0)
  iv <- ib * exp(stats::rnorm(length(ib), 0, 0.25) - 0.25^2 / 2)
  index <- data.frame(year = svy, value = iv / mean(iv), se = sqrt(log(1 + 0.25^2)))
  des <- list(traps = list(y = 2021:2025, n = 200, sexed = FALSE), gillnet = list(y = 2016:2025, n = 300, sexed = FALSE),
              linefish = list(y = 2011:2025, n = 300, sexed = TRUE))
  lfd <- lapply(des, function(d) NULL)
  for (g in names(des)) {
    q <- lfd_sex(om, fleet = g, n = des[[g]]$n, sexed = TRUE, years = des[[g]]$y, iter = i)
    lfd[[g]] <- if (des[[g]]$sexed) q else { u <- unitSums(q); dimnames(u)$unit <- "unique"; u }
  }
  lfd$survey <- lfd_sex(om, fleet = NULL, survey_sel = ssel, n = 300, sexed = TRUE, years = svy, timing = 0, iter = i)
  # aged fish from the linefish catch (growth morphs, month of capture), keyed by quarter
  a <- bio_sex(om, fleet = "linefish", n = 200, years = 2021:2025, iter = i)
  a <- a[!is.na(a$age), ]
  alk <- data.frame(gear = "linefish", year = a$year, age = a$age, len = 2 * floor(a$len_mm / 20), sex = a$sex,
                    timing = (ceiling(a$season * 4 / 12) - 0.5) / 4)
  tr <- om$truth[om$truth$iter == i, ]
  truth <- data.frame(year = tr$year, B_B0 = tr$ssb_B0, F = tr$F, spr = tr$spr)
  lh <- list(F = c(unlist(om$lh$F)), M = c(unlist(om$lh$M)), s = sp$lh$s, sigR = 0.5, tmax = sp$lh$tmax)
  out <- list(catch = catch, index = index, lfd = FLQuants(lfd), alk = alk, lh = lh, survey_sel = ssel, truth = truth,
              sel = sp$sel, about = paste("Two-sex reef snapper OM of the FLicc paper (male Linf 0.7 x female, equal M),",
                                          "FLOSS sex-alk-gtg, iteration", i, "of", NIT, "(seed 123)"))
  out
}
out <- snapper_data(ITER)
saveRDS(out, "inst/extdata/snapper.rds")
if (isTRUE(as.logical(Sys.getenv("SNAPPER_ALL", "FALSE")))) {   # all iterations, for the bias check (dev/snapper_guide_check.R)
  saveRDS(lapply(seq_len(NIT), snapper_data), "/root/claude-science-work/claude-042486f3/.cache/snapper_guide_all.rds")
}
cat("saved; last-year truth SSB/SSB0", round(tail(out$truth$B_B0, 1), 3), " F", round(tail(out$truth$F, 1), 3), "\n")
str(lapply(out[c("catch", "lfd")], function(x) sapply(x, function(q) paste(dim(q)[1:3], collapse = "x"))))
