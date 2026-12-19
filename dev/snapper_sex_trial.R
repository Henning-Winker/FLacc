# Trial of FLacc on the two-sex reef snapper OM (dev/floss_snapper_sex.R): SSB/SSB0 and F in the last year against
# the truth, by configuration. NSIM iterations, two processes.
RUN_BUILD <- FALSE
source("/home/claude/flacc/dev/floss_snapper_sex.R")
suppressMessages(pkgload::load_all("/home/claude/flacc", quiet = TRUE, export_all = FALSE))
NSIM <- get0("RUN_NSIM", ifnotfound = 10)
CFG <- get0("RUN_CFGS", ifnotfound = list(
  full_2sex_alk = list(mode = "full", sexes = 2, alk = TRUE),
  full_2sex     = list(mode = "full", sexes = 2, alk = FALSE),
  cl_2sex_alk   = list(mode = "cl",   sexes = 2, alk = TRUE),
  full_pooled   = list(mode = "full", sexes = 1, alk = FALSE)))
SET <- get0("RUN_SET", ifnotfound = list(ngtg = 1))
MALE <- get0("RUN_MALE", ifnotfound = list(linf_mult = 0.7, k = 0.3))
om <- snapper_sex_om(nsim = NSIM, male = MALE, gtg = get0("RUN_GTG", ifnotfound = TRUE))
if (!exists("RUN_MALE")) saveRDS(om, file.path(CACHE, sprintf("snapper_sex_om_n%d.rds", NSIM)))
one <- function(i) {
  dd <- snapper_sex_data(om, i); tr <- snapper_sex_truth(om, i)
  do.call(rbind, lapply(names(CFG), function(k) {
    c <- CFG[[k]]; t0 <- Sys.time()
    f <- tryCatch(suppressWarnings(suppressMessages(fit_flacc(snapper_flacc_data(dd, c$mode, c$sexes, c$alk), SET, se = FALSE))),
                  error = function(e) NULL)
    if (is.null(f)) return(data.frame(iter = i, model = k, conv = NA, maxgrad = NA, depl = NA, true_depl = tr$ssb_B0, F = NA, true_F = tr$F, secs = NA))
    r <- f$report; ny <- length(r$SSB)
    data.frame(iter = i, model = k, conv = f$opt$convergence, maxgrad = f$maxgrad, depl = r$SSB[ny] / r$SSB0, true_depl = tr$ssb_B0,
               F = r$Fapic[ny] %||% NA, true_F = tr$F, secs = as.numeric(difftime(Sys.time(), t0, units = "secs")))
  }))
}
res <- do.call(rbind, parallel::mclapply(seq_len(NSIM), one, mc.cores = 2))
res$err_depl <- res$depl / res$true_depl - 1
out <- get0("RUN_OUT", ifnotfound = "/home/claude/results/flacc_snapper_sex_trial.csv")
write.csv(res, out, row.names = FALSE)
print(aggregate(cbind(err_depl, maxgrad, secs) ~ model, res, function(x) round(median(x), 3)))
print(aggregate(err_depl ~ model, res, function(x) round(mean(abs(x) > 0.3), 2)))
