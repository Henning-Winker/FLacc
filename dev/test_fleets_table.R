# Settings step 3: the fleet table (flacc_fleets(), fleet_set(), fit_flacc(fleets = )) must give the same model as the
# old per-fleet settings. Checked at identical parameters.
suppressPackageStartupMessages({library(FLCore); library(FLOSS)})
suppressMessages(pkgload::load_all("/home/claude/flacc", quiet = TRUE))
source("/home/claude/flacc/dev/floss_reef.R")
sim <- readRDS("/root/claude-science-work/claude-042486f3/.cache/reef_gtg_lethrinus_mahsena_n50.rds")
dat <- floss_flacc_data(sim, 2); st <- list(ngtg = 1)
cmp <- function(a, b, lab) {
  set.seed(1); p <- b$p0 + rnorm(length(b$p0), 0, 0.05)
  cat(sprintf("%-28s same pars %s, same map %s, objective new - old: %g\n", lab, identical(names(a$p0), names(b$p0)),
              identical(lapply(a$map, as.integer), lapply(b$map, as.integer)), a$obj$fn(p) - b$obj$fn(p)))
}
fl <- flacc_fleets(dat, st); print(fl)

# 1 unchanged table changes nothing
cmp(fit_flacc(dat, st, fleets = fl, build_only = TRUE), fit_flacc(dat, st, build_only = TRUE), "unchanged table")

# 2 changed table vs the same changes as old settings
fl2 <- fleet_set(fl, "gillnet", catch_sd = 0.2)
fl2 <- fleet_set(fl2, "cpue_.*", q_group = "cpue", lambda_index = 0.5)
fl2 <- fleet_set(fl2, "traps", ess_mult = 0.6)
fl2 <- fleet_set(fl2, "survey", lambda_lfd = 0.5, se_add = 0.1, var_group = "sv")
print(fl2)
fm <- flacc_fleets(dat, st)$F_method[1:3]; names(fm) <- dat$fleets
ix <- names(dat$indices)
st_old <- c(st, list(catch.sd = c(traps = 0.05, gillnet = 0.2, linefish = 0.05), F_method = fm,
                     q_group = setNames(ifelse(grepl("^cpue_", ix), "cpue", ix), ix),
                     lambda = list(cpue_traps = 0.5, cpue_gillnet = 0.5, cpue_linefish = 0.5),
                     lambda.lfd = list(survey = 0.5), var_adj = list(lfd = c(traps = 0.6), index = c(survey = 0.1))))
cmp(fit_flacc(dat, st, fleets = fl2, build_only = TRUE), fit_flacc(dat, st_old, build_only = TRUE), "changed table vs settings")

# 3 fit, then change a selectivity form through the table
f1 <- suppressWarnings(fit_flacc(dat, st, fleets = fl2, se = FALSE))
print(flacc_fleets(f1)[, c("name", "catch_sd", "F_method", "sel", "q_group", "lambda_index")])
f2 <- suppressWarnings(update_flacc(f1, fleets = fleet_set(flacc_fleets(f1), "gillnet", sel = "logistic"), start = "fit", se = FALSE))
cat("update: gillnet form", f2$data$sel_fun[["gillnet"]], " objective", round(f1$opt$objective, 2), "->", round(f2$opt$objective, 2),
    " conv", f2$opt$convergence, "\n")
pt <- flacc_pars(f2); print(pt[grepl("^sel.gillnet|^q\\.", pt$name), c("name", "value", "est")])

# 4 a real multi-fleet fit
hk <- readRDS("/home/claude/flaccworld/hke_1718/output/fits/guide/f2.rds")
print(flacc_fleets(hk))
