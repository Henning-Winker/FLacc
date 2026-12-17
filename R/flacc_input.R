#' Read FLacc inputs from any supported source
#'
#' One entry point for all FLacc inputs. Every reader returns the same object: a list of class
#' `flacc_input` with `data` ([flacc_data()]), `settings`, `sel_fixed`, `sel_init` and `notes`, ready
#' for [fit_flacc()] (or `fit_flacc_input()`).
#'
#' Sources (`type = "auto"` picks one from `x`):
#' - `"ss3"`: a folder with the Stock Synthesis input files (`starter.ss`, `forecast.ss`, control and
#'   data), read with `r4ss::SS_read()` (or that function's list); see [ss3_to_flacc()].
#' - `"ss3rep"`: an SS3 report, `r4ss::SS_output()` list or the path of an `.rds` file holding one; see
#'   [ss3rep_to_flacc()]. Keeps SS3's estimates for comparison.
#' - `"flr"`: FLR objects as in FLicc and JABBA3, given in `...`: `lfd` (`FLQuants`), `stklen` (FLicc
#'   `stocklen()` / `stocklen_sex()`) or `lhpar`, `catch` (`FLQuants`), `indices` (`FLIndices`),
#'   `sel_fun`, and any other [flacc_data()] argument. `x` may be `NULL` or a list of these objects.
#' - `"csv"`: a folder of csv files (format to be agreed).
#'
#' @param x the source: folder, file, `SS_read()` / `SS_output()` list, or list of FLR objects.
#' @param type `"auto"`, `"ss3"`, `"ss3rep"`, `"flr"` or `"csv"`.
#' @param settings FLacc settings to add to (and override) those read from the source.
#' @param ... passed to the reader (for `"flr"`: the FLR objects and [flacc_data()] arguments).
#' @return a list of class `flacc_input`.
#' @export
flacc_input <- function(x = NULL, type = c("auto", "ss3", "ss3rep", "flr", "csv"), settings = list(), ...) {
  type <- match.arg(type)
  if (type == "auto") type <- flacc_input_type(x)
  out <- switch(type,
    ss3 = ss3_to_flacc(x, ...),
    ss3rep = ss3rep_to_flacc(if (is.character(x)) readRDS(x) else x, ...),
    flr = {
      a <- c(if (is.list(x)) x else list(), list(...))
      st <- a$settings; a$settings <- NULL
      list(data = do.call(flacc_data, a), settings = st %||% list(), sel_fixed = NULL, sel_init = NULL, notes = character(0))
    },
    csv = stop("csv input: format to be agreed (HW, 14 Dec 2026)"))
  out$settings <- utils::modifyList(out$settings %||% list(), settings)
  out$source <- type
  class(out) <- unique(c("flacc_input", class(out)))
  out
}

# which reader fits x
flacc_input_type <- function(x) {
  if (is.null(x)) return("flr")
  if (is.character(x) && length(x) == 1) {
    if (dir.exists(x)) {
      f <- tolower(list.files(x))
      if ("starter.ss" %in% f) return("ss3")
      if (any(grepl("\\.csv$", f))) return("csv")
      stop("folder has neither SS3 input files (starter.ss) nor csv files: ", x)
    }
    if (grepl("\\.rds$", x, ignore.case = TRUE)) return("ss3rep")
    stop("cannot tell the input type of ", x)
  }
  if (is.list(x)) {
    if (!is.null(x$FleetNames) && !is.null(x$timeseries)) return("ss3rep")
    if (!is.null(x$dat) && !is.null(x$ctl)) return("ss3")
    return("flr")
  }
  stop("unsupported input: ", class(x)[1])
}

#' Fit FLacc to a `flacc_input`
#' @param inp a [flacc_input()] result.
#' @param settings settings overriding those of `inp`.
#' @param sel_devs `"estimate"` (default) or `"fixed"`: with an SS3 report as input ([ss3rep_to_flacc()]), fix the
#'   time-varying selectivity deviations at SS3's estimates (with `sel = "fixed"`: SS3's selectivity in every year,
#'   the SS3 approximation).
#' @param ... passed to [fit_flacc()] (`settings` and `sel_devs` are matched by full name only). Inputs from an SS3 report
#'   carry SS3's R0, recruitment deviations and steepness as start values; `ss3_start = FALSE` starts from FLacc's defaults.
#' @return a `flacc_fit`.
#' @export
fit_flacc_input <- function(inp, ..., settings = list(), sel_devs = c("estimate", "fixed")) {
  stopifnot(inherits(inp, "flacc_input"))
  sel_devs <- match.arg(sel_devs)
  st <- utils::modifyList(inp$settings %||% list(), settings)
  a <- list(...)
  # start values carried by the input (SS3's estimates of R0 and the deviations), under any given start values
  if (length(inp$start) && !isFALSE(a$ss3_start)) a$start <- utils::modifyList(inp$start, a$start %||% list())
  a$ss3_start <- NULL
  if (sel_devs == "fixed" && length(inp$sel_devs)) {
    s <- flacc_setup(inp$data, flacc_settings(st))
    dv <- unlist(lapply(names(st$sel_tv), function(g) lapply(inp$sel_devs[[g]], as.numeric)))
    if (length(dv) != s$ntv) stop("SS3 selectivity deviations (", length(dv), ") do not match sel_tv (", s$ntv, ")")
    a$start <- a$start %||% list(); a$start$sel_dev <- dv   # the deviations; other start values from fit_flacc() (e.g. settings$dm_lntheta)
    a$map <- utils::modifyList(a$map %||% list(), list(sel_dev = factor(rep(NA, s$ntv))))
  }
  do.call(fit_flacc, c(list(data = inp$data, settings = st, sel_fixed = inp$sel_fixed, sel_init = inp$sel_init), a))
}

#' @export
print.flacc_input <- function(x, ...) {
  d <- x$data
  cat("FLacc input from", x$source, "\n")
  cat("  years", min(d$years), "-", max(d$years), "; fleets:", paste(d$fleets, collapse = ", "), "\n")
  cat("  gears with lengths:", paste(d$gears, collapse = ", "), "; indices:", length(d$indices), "\n")
  cat("  sexes:", paste(d$biol$sexes, collapse = ", "), "\n")
  if (length(x$notes)) cat("  notes:\n", paste0("   - ", x$notes, collapse = "\n"), "\n")
  invisible(x)
}
