# Settings step 2: the parameter table as input (par_set(), fit_flacc(pars = )) must give the same model as the
# old arguments (sel_fixed, sel_bounds, sel_prior, q matrix, est_h + h.prior). Checked at identical parameters.
suppressPackageStartupMessages({library(FLCore); library(FLOSS)})
suppressMessages(pkgload::load_all("/home/claude/flacc", quiet = TRUE))
source("/home/claude/flacc/dev/floss_reef.R")
sim <- readRDS("/root/claude-science-work/claude-042486f3/.cache/reef_gtg_lethrinus_mahsena_n50.rds")
dat <- floss_flacc_data(sim, 2); st <- list(ngtg = 1)

pp <- flacc_pars(dat, settings = st)
pp <- par_set(pp, "sel.traps.mode", value = 22, est = FALSE)
pp <- par_set(pp, "sel.gillnet.sd", prior = pr_lnorm(10, 0.3))
pp <- par_set(pp, "sel.gillnet.mode", lo = 25, hi = 45)
pp <- par_set(pp, "sel.*.SL50", lo = 5, hi = 80)          # wildcard
pp <- par_set(pp, "q.survey", prior = pr_lnorm(1.5e-4, 0.5))
pp <- par_set(pp, "sr.h", est = TRUE, prior = pr_norm(0.7, 0.1))

iq <- match("survey", names(dat$indices))
qm <- matrix(c(1, 1, 0), length(dat$indices), 3, byrow = TRUE); qm[iq, ] <- c(1.5e-4, 0.5, 1)
st_old <- c(st, list(sel_prior = list(gillnet = list(sd = c(10, 0.3))), q = qm, est_h = TRUE, h.prior = c(0.7, 0.1),
                     sel_bounds = list(gillnet = list(mode = c(25, 45)), linefish = list(SL50 = c(5, 80)),
                                       survey = list(SL50 = c(5, 80)))))
b_new <- fit_flacc(dat, st, pars = pp, build_only = TRUE)
b_old <- fit_flacc(dat, st_old, sel_fixed = list(traps = list(mode = 22)), build_only = TRUE)
cat("same parameter vector:", identical(names(b_new$p0), names(b_old$p0)), " same map:",
    identical(lapply(b_new$map, as.integer), lapply(b_old$map, as.integer)), "\n")
cat("bounds equal:", isTRUE(all.equal(unname(b_new$lo), unname(b_old$lo))), isTRUE(all.equal(unname(b_new$hi), unname(b_old$hi))), "\n")
set.seed(1); p <- b_old$p0 + rnorm(length(b_old$p0), 0, 0.05)
cat("objective at a common p, new - old:", b_new$obj$fn(p) - b_old$obj$fn(p), "\n")

f1 <- suppressWarnings(fit_flacc(dat, st, pars = pp, se = TRUE))
pt <- flacc_pars(f1); print(pt[pt$block %in% c("sel", "q", "sr"), ])
# update with a changed table: free traps mode again, drop nothing else
pp2 <- par_set(pp, "sel.traps.mode", est = TRUE)
f2 <- suppressWarnings(update_flacc(f1, pars = pp2, start = "fit", se = FALSE))
cat("\nupdate: traps mode", round(par_values(f2, "sel.traps.mode"), 2), " estimated:",
    flacc_pars(f2)["sel.traps.mode", "est"], "  objective", round(f1$opt$objective, 2), "->", round(f2$opt$objective, 2), "\n")
