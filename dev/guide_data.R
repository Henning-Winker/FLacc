# Data for the FLacc user guide (guide/data/): one FLOSS reef iteration per species, as the raw inputs of flacc_data()
# plus the truth. Emperor iteration 26 and rabbitfish iteration 10 (all implementations within 6% and 12% of the truth
# in the 50-iteration design); snapper (two-sex, ALK) from dev/floss_snapper_sex.R.
.libPaths(c("/root/claude-science-work/claude-042486f3/.cache/Rlib", .libPaths()))
suppressPackageStartupMessages({library(FLCore); library(FLOSS); library(data.table)})
CACHE <- "/root/claude-science-work/claude-042486f3/.cache"
OUT <- "/home/claude/flacc/guide/data"; dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

# the function definitions of the design script only (its loops are not run)
ex <- parse("/home/claude/flacc/dev/floss_reef_design50.R")
for (e in ex) if (is.call(e) && identical(e[[1]], as.name("<-")) && is.call(e[[3]]) && identical(e[[3]][[1]], as.name("function"))) eval(e, globalenv())
`%||%` <- function(a, b) if (is.null(a)) b else a
flacc_data <- function(...) list(...)          # capture the arguments instead of building the data

reef_guide <- function(spn, i, structure) {
  sim <- readRDS(file.path(CACHE, sprintf("reef_gtg_%s_n50.rds", spn)))
  b <- build(sim, i, structure, index = TRUE)
  tr <- as.data.table(sim$data$truth)[iter == i]
  rp <- sim$data$refpts
  list(species = sim$oms[[1]]$species$name %||% spn, iter = i, structure = structure, inputs = b$data, settings = b$settings,
       truth = tr[, .(year, ssb, rec, F = fbar, catch, B_Bmsy, F_Fmsy, B_B0 = ssb / rp$B0)], refpts = rp,
       source = sprintf("FLOSS reef_3fleets, %s, gtg OM, iteration %d of 50 (seed 123)", spn, i))
}
em <- reef_guide("lethrinus_mahsena", 26, "annual"); saveRDS(em, file.path(OUT, "emperor.rds"))
rb <- reef_guide("siganus_sutor", 10, "seasonal"); saveRDS(rb, file.path(OUT, "rabbitfish.rds"))
cat("emperor:", names(em$inputs), "\nrabbitfish:", names(rb$inputs), "\n")
cat("sizes (kB):", round(file.size(file.path(OUT, c("emperor.rds", "rabbitfish.rds"))) / 1024), "\n")
