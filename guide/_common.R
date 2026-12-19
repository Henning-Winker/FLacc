# Shared set-up of the FLacc user guide pages (run from guide/, see _quarto.yml execute-dir).
suppressPackageStartupMessages({
  library(FLCore); library(ggplotFL); library(FLacc); library(ggplot2); library(data.table); library(patchwork)
})
theme_set(theme_bw(base_size = 11) + theme(panel.grid.minor = element_blank()))

# fit once and keep: a fit is saved to fits/<name>.rds and read back on the next render (set REFIT=true to refit)
keep <- function(name, expr) {
  fl <- file.path("fits", paste0(name, ".rds"))
  if (file.exists(fl) && !identical(Sys.getenv("REFIT"), "true")) return(readRDS(fl))
  dir.create("fits", showWarnings = FALSE)
  t0 <- Sys.time(); x <- expr; x$wall <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  saveRDS(x, fl); x
}

# SSB/SSB0 and F/Fmsy (FLacc's own Fmsy) by year of one or more fits, as a long table
trj <- function(...) {
  fits <- list(...)
  rbindlist(lapply(names(fits), function(k) {
    f <- fits[[k]]; r <- f$report; y <- f$data$years
    data.table(model = k, year = y, B_B0 = r$SSB / r$SSB0)
  }))
}

# estimated SSB/SSB0 against the simulated truth
plot_vs_truth <- function(est, truth, ylab = expression(SSB / SSB[0])) {
  ggplot(est, aes(year, B_B0, colour = model)) +
    geom_line(data = truth, aes(year, B_B0), inherit.aes = FALSE, colour = "black", linewidth = 1.1) +
    geom_line(linewidth = 0.8) +
    labs(x = NULL, y = ylab, colour = NULL, caption = "Black: simulated truth") +
    expand_limits(y = 0) + theme(legend.position = "bottom")
}

# one-line summary of fits: last-year SSB/SSB0 against the truth, convergence and time
fit_table <- function(fits, truth) {
  rbindlist(lapply(names(fits), function(k) {
    f <- fits[[k]]; r <- f$report; ny <- length(r$SSB); yl <- max(f$data$years)
    tb <- truth$B_B0[truth$year == yl]
    data.table(model = k, years = paste(range(f$data$years), collapse = "-"), `SSB/SSB0` = round(r$SSB[ny] / r$SSB0, 3),
               truth = round(tb, 3), error = sprintf("%+.0f%%", 100 * (r$SSB[ny] / r$SSB0 / tb - 1)),
               `max gradient` = signif(f$maxgrad, 2), seconds = round(f$wall %||% NA, 1))
  }))
}
`%||%` <- function(a, b) if (is.null(a)) b else a
