#' Last-year status of one or more fits, with convergence and run time
#'
#' One row per fit: the data years (and the number of spin-up years before them), SSB/SSB0, SSB/SSBmsy and F/Fmsy in
#' the last year, the largest gradient and the time the fit took. With `truth` (e.g. the operating model of a
#' simulation), the true SSB/SSB0 in the last year and the relative error are added.
#' @param fits a `flacc_fit` or a named list of fits (e.g. sensitivity runs made with `lapply()`).
#' @param truth optional data frame with columns `year` and the true SSB/SSB0, named `value` or `B_B0`
#'   (as a FLOSS operating model's `truth`).
#' @param digits significant digits of the ratios.
#' @return a data frame, one row per fit.
#' @examples
#' \dontrun{
#' runs <- lapply(c(h0.6 = 0.6, h0.8 = 0.8), function(h) update_flacc(fit, settings = list(h = h)))
#' flacc_status(c(base = list(fit), runs))
#' }
#' @export
flacc_status <- function(fits, truth = NULL, digits = 3) {
  if (inherits(fits, "flacc_fit")) fits <- list(fit = fits)
  if (is.null(names(fits)) || any(names(fits) == "")) names(fits) <- paste0("fit", seq_along(fits))
  tv <- if (!is.null(truth)) { v <- truth$value %||% truth$B_B0; if (is.null(v)) stop("truth needs a column 'value' or 'B_B0'"); stats::setNames(v, truth$year) }
  do.call(rbind, lapply(names(fits), function(k) {
    f <- fits[[k]]; r <- f$report; ny <- length(r$SSB); yl <- max(f$data$years); rp <- f$refpts
    dy <- f$data$years[flacc_data_years(f)]; nsp <- length(flacc_spinup_years(f))
    dep <- r$SSB[ny] / r$SSB0
    o <- data.frame(model = k, years = paste(range(dy), collapse = "-"), spinup = nsp,
                    `SSB/SSB0` = signif(dep, digits),
                    `SSB/SSBmsy` = if (!is.null(rp)) signif(r$SSB[ny] / rp[["SSBmsy"]], digits) else NA,
                    `F/Fmsy` = if (!is.null(rp)) { fb <- flacc_F(f); signif(fb$F[ny] / attr(fb, "Fmsy"), digits) } else NA,
                    check.names = FALSE)
    if (!is.null(tv)) {
      t1 <- unname(tv[as.character(yl)])
      o$truth <- signif(t1, digits); o$error <- sprintf("%+.0f%%", 100 * (dep / t1 - 1))
    }
    o$`max gradient` <- signif(f$maxgrad, 2)
    o$seconds <- round(unname((f$time %||% c(total = NA))["total"]), 1)
    o
  }))
}

#' Run time of an SS3 model, from its report
#'
#' Seconds from the `RunTime` line of the SS3 report header ("0 hours, 5 minutes, 3 seconds."), as read by
#' `r4ss::SS_output()`; for comparing with a FLacc fit's `fit$time`.
#' @param rep an SS3 report (`r4ss::SS_output()` list).
#' @return seconds, or `NA` if the report has no run time.
#' @export
ss3_runtime <- function(rep) {
  if (is.null(rep$RunTime)) return(NA_real_)
  v <- as.numeric(regmatches(rep$RunTime, gregexpr("[0-9]+", rep$RunTime))[[1]])
  sum(v * utils::tail(c(86400, 3600, 60, 1), length(v)))
}

#' Plot a FLacc fit: stock status, or plot FLacc data
#'
#' `plot(fit)` shows the stock status by year, with 95% intervals: SSB, F, recruitment and catch, and SSB/SSBmsy and
#' F/Fmsy with the reference points (as [plot_trj_flacc()]; spin-up years left out unless `spinup = TRUE`).
#' `plot(dat)` shows the data of a [flacc_data()] object (as [plot_data_flacc()]).
#' @param x a `flacc_fit` (or `flacc_data`).
#' @param y unused.
#' @param ... passed to [plot_trj_flacc()] (e.g. `type`, `spinup`, `truth`) or [plot_data_flacc()].
#' @return a ggplot.
#' @examples
#' \dontrun{
#' plot(dat)                                         # the data
#' plot(fit)                                         # stock status
#' plot(fit, type = c("SSB/SSBmsy", "F/Fmsy"))       # status relative to MSY only
#' }
#' @export
plot.flacc_fit <- function(x, y, ...) plot_trj_flacc(x, ...)

#' @rdname plot.flacc_fit
#' @export
plot.flacc_data <- function(x, y, ...) plot_data_flacc(x, ...)
