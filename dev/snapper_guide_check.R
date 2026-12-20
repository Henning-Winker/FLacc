# Bias check for the guide's snapper page: FLacc on NCHK iterations of the FLicc two-sex snapper OM
# (data from dev/snapper_guide_data.R with SNAPPER_ALL=TRUE). Last-year SSB/SSB0 against the truth, by model.
.libPaths(c("/root/claude-science-work/claude-042486f3/.cache/Rlib", .libPaths()))
suppressPackageStartupMessages({ library(FLCore); library(FLacc) })
NCHK <- as.integer(Sys.getenv("NCHK", "10")); ONLY <- Sys.getenv("ONLY", "")
all <- readRDS("/root/claude-science-work/claude-042486f3/.cache/snapper_guide_all.rds")
sel_fun <- c(traps = "dsnormal", gillnet = "normal", linefish = "logistic", survey = "logistic")
one <- function(i) {
  sn <- all[[i]]
  lhF <- c(as.list(sn$lh$F), s = sn$lh$s, sigR = sn$lh$sigR, tmax = sn$lh$tmax)
  lhM <- c(as.list(sn$lh$M), s = sn$lh$s, sigR = sn$lh$sigR, tmax = sn$lh$tmax)
  mk <- function(lfd, lhpar, alk = NULL, index = TRUE) {
    g <- names(lfd)
    a <- list(catch = sn$catch, lfd = lfd, lhpar = lhpar, sel_fun = sel_fun[g], alk = alk,
              timing = lapply(setNames(g, g), function(x) if (x == "survey") 0 else "continuous"))
    if (index) a <- c(a, list(indices = list(survey = sn$index), surveys = "survey", index.sel = c(survey = "survey"), index.time = c(survey = 0)))
    do.call(flacc_data, a)
  }
  pooled <- FLQuants(lapply(sn$lfd, function(q) if (dim(q)[3] > 1) { u <- unitSums(q); dimnames(u)$unit <- "unique"; u } else q))
  dats <- list(`two sexes + ALK, growth estimated` = mk(sn$lfd, list(F = lhF, M = lhM), sn$alk),
               `two sexes, growth known` = mk(sn$lfd, list(F = lhF, M = lhM)),
               `pooled, female growth` = mk(pooled, lhF),
               `catch + length, two sexes + ALK` = mk(sn$lfd[c("traps", "gillnet", "linefish")], list(F = lhF, M = lhM), sn$alk, index = FALSE))
  sets <- list(list(ngtg = 1, F_method = "parameter", est_growth = c("linf", "k")), list(ngtg = 1, F_method = "parameter"),
               list(ngtg = 1, F_method = "parameter"), list(ngtg = 1, F_method = "parameter", est_growth = c("linf", "k")))
  names(sets) <- names(dats)
  if (nzchar(ONLY)) { dats <- dats[strsplit(ONLY, ";")[[1]]]; sets <- sets[names(dats)] }
  fits <- lapply(names(dats), function(k) tryCatch(suppressWarnings(suppressMessages(fit_flacc(dats[[k]], sets[[k]]))), error = function(e) NULL)); names(fits) <- names(dats)
  fits <- Filter(Negate(is.null), fits)
  s <- flacc_status(fits, truth = sn$truth); s$iter <- i; s
}
res <- do.call(rbind, parallel::mclapply(seq_len(NCHK), one, mc.cores = 2))
res$err <- res$`SSB/SSB0` / res$truth - 1
saveRDS(res, "/root/claude-science-work/claude-042486f3/.cache/snapper_guide_check.rds")
print(do.call(rbind, lapply(split(res, res$model), function(d) data.frame(model = d$model[1], n = nrow(d),
  median_err = sprintf("%+.0f%%", 100 * median(d$err)), mean_err = sprintf("%+.0f%%", 100 * mean(d$err)),
  q10 = sprintf("%+.0f%%", 100 * quantile(d$err, 0.1)), q90 = sprintf("%+.0f%%", 100 * quantile(d$err, 0.9)),
  grad_ok = sum(d$`max gradient` < 0.1)))), row.names = FALSE)
