# SS-DL-style set-ups (Cope's SS-DL / SAC tool for data-limited Stock Synthesis), as FLacc settings
#
# * init = "eqcatch": the model starts at the first data year in an equilibrium with an initial F by fleet, estimated
#   only for fleets with an equilibrium catch > 0 (data$C_eq, seasons x fleets) and fitted to that catch (SD
#   catch_eq_sd, default 0.01 as in SS-DL); other fleets start with no F. Without data$C_eq or with all zero:
#   unfished start (SS-DL's default equilibrium catch 0).
# * catch_free = TRUE: no catch (SS-DL length-only "Estimate F"): F as a parameter by fleet and year, R0 fixed, so
#   that results are relative (SSB/SSB0, F, SPR); with sigmaF a random walk on log F links the years.
# * dep_prior = list(median, sd, year): lognormal prior on SSB/SSB0 in `year` (default the last year), the
#   relative-status input of Simple Stock Synthesis (SSS) for catch-only models.
# * preset = "ssdl": SS-DL's defaults where the settings do not say otherwise: hybrid F with catch SD 0.01,
#   recruitment deviations off (rec_devs "none"), sigR 0.5, init "eqcatch".
#' SS-DL-style settings translated to FLacc settings
#' @param data flacc_data
#' @param settings flacc settings
#' @export
flacc_ssdl_settings <- function(data, settings) {
  if (identical(settings$preset, "ssdl")) {
    given <- settings$given %||% character(0)
    dflt <- list(F_method = "hybrid", catch.sd = 0.01, rec_devs = "none", sigR = 0.5, init = "eqcatch")
    for (k in setdiff(names(dflt), given)) settings[[k]] <- dflt[[k]]
  }
  if (identical(settings$init, "eqcatch")) {
    nse <- settings$nseason %||% 1
    ce <- data$C_eq
    if (is.null(ce) || all(ce <= 0)) settings$init <- "unfished"
    else {
      ce <- matrix(ce, nse, length(data$fleets))
      settings$Finit <- matrix(ifelse(ce > 0, 0.01, 0), nse, length(data$fleets))
      settings$init <- "F"
      settings$catch_eq_sd <- settings$catch_eq_sd %||% 0.01
    }
  }
  if (isTRUE(settings$catch_free)) settings$F_method <- "parameter"
  if (!is.null(settings$dep_prior)) {
    dp <- settings$dep_prior
    if (is.numeric(dp)) dp <- list(median = dp[1], sd = dp[2], year = if (length(dp) > 2) dp[3] else NULL)
    settings$dep_prior <- dp
  }
  settings
}
