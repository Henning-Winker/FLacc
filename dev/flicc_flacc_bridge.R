# FLicc to FLacc bridge on the FLOSS reef short series (all data from FIRST):
#   FLicc (multi-gear, growth-type groups, random-walk F, DM) on the first NLY length years gives F by gear in the
#   first year; FLacc then uses it as (a) a prior on the spin-up F of the year before the data, or (b) the fixed
#   initial F by fleet (equilibrium start). Against the spin-up alone and the unfished start;
#   catch + length (no index) and catch + length + index.
.libPaths(c("/root/claude-science-work/claude-042486f3/.cache/Rlib", .libPaths()))
suppressPackageStartupMessages({library(FLCore); library(FLOSS); library(FLicc); library(data.table)})
suppressMessages(pkgload::load_all("/home/claude/flacc", quiet = TRUE))
source("/home/claude/flacc/dev/floss_reef.R")
RUN_NSIM <- 0; RUN_SPP <- character(0)
src <- readLines("/home/claude/flacc/dev/floss_reef_design50.R"); k <- grep("^for \\(spn in SPP\\)", src)[1]
eval(parse(text = src[1:(k - 1)]))                         # build() and helpers
# Linf misspecified (both FLicc and FLacc): the analyst's Linf = true x LMULT
LMULT <- if (exists("RUN_LMULT")) RUN_LMULT else 1
floss_lh0 <- floss_lh; floss_lh <- function(sp) { x <- floss_lh0(sp); x$linf <- x$linf * LMULT; x }
FIRST <- if (exists("RUN_FIRST")) RUN_FIRST else 2016     # first year with two sampled gears (linefish 2011-, gillnet 2016-, traps 2021-)
NLY <- if (exists("RUN_NLY")) RUN_NLY else 3
ITERS <- if (exists("RUN_ITERS")) RUN_ITERS else 1:20
SPP <- if (exists("RUN_SPP2")) RUN_SPP2 else c("lutjanus_bohar", "lethrinus_mahsena")
FPSD <- if (exists("RUN_FPSD")) RUN_FPSD else 0.3
NG <- if (exists("RUN_NG")) RUN_NG else 1                       # growth-type groups in FLacc
STRUCT <- if (exists("RUN_STRUCT")) RUN_STRUCT else c(lutjanus_bohar = "annual", lethrinus_mahsena = "annual", siganus_sutor = "seasonal")
DO_FLICC <- !exists("RUN_CFGS") || any(c("spinup_Fprior", "initF_flicc") %in% RUN_CFGS)
sel_g <- c(traps = "dsnormal", gillnet = "normal", linefish = "logistic")
cut_sim <- function(sim, first) { for (n in c("catch", "cpue", "survey", "lfd")) sim$data[[n]] <- sim$data[[n]][sim$data[[n]]$year >= first, ]; sim }
flicc_F1 <- function(simc, i) {        # FLicc total apical F in the first length year
  spname <- unique(simc$data$lfd$species)[1]
  fi <- flicc_inputs(simc$data, spname, iter = i, flr = TRUE)
  yy <- as.character(FIRST:(FIRST + NLY - 1))
  has <- vapply(names(sel_g), function(g) g %in% names(fi$lfd) && all(yy %in% dimnames(fi$lfd[[g]])$year) &&
                  sum(fi$lfd[[g]][, yy[1]], na.rm = TRUE) > 0, TRUE)
  g <- names(sel_g)[has]
  lfd <- FLQuants(lapply(fi$lfd[g], function(q) q[, yy])); cat <- FLQuants(lapply(fi$catch[g], function(q) q[, yy]))
  lh <- fi$lhpar; lh["linf"] <- lh["linf"] * LMULT
  fit <- fiticc(lfd, stocklen(lfd, lh), sel_fun = unname(sel_g[g]), catch_by_gear = cat,
                settings = list(CVL = 0.1, obs_model = "dm", pop_model = "gtg"), verbose = FALSE)
  kk <- c(fi$lhpar["k"])
  Fg <- vapply(g, function(x) c(fit$report$Fk[[x]][, yy[1]]) * kk, 1)
  # gears without lengths: total F raised by the catch share of the sampled gears in the first year
  c1 <- vapply(names(sel_g), function(x) if (x %in% names(fi$catch)) c(fi$catch[[x]][, yy[1]]) else 0, 1)
  list(F = sum(Fg) / (sum(c1[g]) / sum(c1)), gears = g, Fg = Fg)
}
out <- list(); t_all <- Sys.time()
for (spn in SPP) {
  sim <- readRDS(file.path(CACHE, sprintf("reef_gtg_%s_n50.rds", spn))); simc <- cut_sim(sim, FIRST)
  tr <- as.data.table(sim$data$truth)
  for (i in ITERS) {
    t0 <- Sys.time()
    F1 <- if (!DO_FLICC) NULL else tryCatch(flicc_F1(simc, i), error = function(e) { message(spn, " ", i, " FLicc: ", conditionMessage(e)); NULL })
    t_flicc <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    ti <- tr[iter == i]
    for (idx in c(FALSE, TRUE)) {
      b <- build(simc, i, STRUCT[[spn]], idx)
      fl <- b$data$fleets
      cfg <- list(unfished = list(init = "unfished"),
                  spinup = list(spinup = TRUE))
      if (!is.null(F1)) {
        cfg$spinup_Fprior <- list(spinup = list(F_prior = list(F = F1$F, sd = FPSD)))   # total F; fleet split from the catch
        sh <- b$data$C[1, ] / sum(b$data$C[1, ])                                         # split by first-year catch
        cfg$initF_flicc <- list(init = "F", Finit = matrix(pmax(F1$F * sh, 1e-6), 1), Finit_est = FALSE)   # equilibrium at FLicc's F
      }
      if (exists("RUN_CFGS")) cfg <- cfg[intersect(RUN_CFGS, names(cfg))]
      for (kc in names(cfg)) {
        f <- tryCatch(suppressWarnings(fit_flacc(b$data, settings = c(b$settings, list(ngtg = NG), cfg[[kc]]), se = FALSE)),
                      error = function(e) { message(spn, " ", i, " ", kc, ": ", conditionMessage(e)); NULL })
        if (is.null(f)) next
        dy <- flacc_data_years(f); SSBd <- f$report$SSB[dy]; yrs <- b$data$years; ny <- length(yrs)
        out[[length(out) + 1]] <- data.table(ngtg = NG, linf_mult = LMULT, prior_sd = FPSD, species = spn, data = if (idx) "C+L+I" else "C+L", config = kc, iter = i,
          conv = f$opt$convergence, maxgrad = signif(f$maxgrad, 2), runaway = isTRUE(f$runaway), secs = round(f$time[["total"]], 1),
          flicc_secs = round(t_flicc, 1), F_flicc = if (is.null(F1)) NA else F1$F, flicc_gears = if (is.null(F1)) NA else paste(F1$gears, collapse = "+"),
          F_first_est = f$report$Ftot[dy][1],
          BBmsy_first_est = SSBd[1] / f$refpts[["SSBmsy"]], BBmsy_first_true = ti[year == min(yrs), B_Bmsy],
          BBmsy_est = SSBd[ny] / f$refpts[["SSBmsy"]], BBmsy_true = ti[year == max(yrs), B_Bmsy])
      }
    }
  }
}
res <- rbindlist(out); res[, err_BBmsy := BBmsy_est / BBmsy_true - 1][, err_first := BBmsy_first_est / BBmsy_first_true - 1]
TAG <- if (exists("OUT_TAG")) paste0("_", OUT_TAG) else ""
fwrite(res, sprintf("/home/claude/results/flacc_flicc_bridge%s.csv", TAG))
print(res[, .(median_err_last = round(median(err_BBmsy), 3), mare_last = round(median(abs(err_BBmsy)), 3),
              median_err_first = round(median(err_first), 3), runaways = sum(runaway), n = .N), by = .(species, ngtg, data, config)])
cat("total minutes", round(as.numeric(difftime(Sys.time(), t_all, units = "mins")), 1), "\n")
