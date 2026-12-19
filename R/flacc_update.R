#' Refit a FLacc model with changed inputs
#'
#' Reruns [fit_flacc()] from a fit, using the data, settings and fit arguments stored in the fit, with the changes
#' given, as `update()` for JABBA3 fits. Settings are changed by name, with the same names as [flacc_settings()]; a
#' named setting is replaced as a whole (e.g. `sel_tv = list(...)` replaces all time-varying selectivity), all others
#' keep their values in the fit. Selectivity forms are changed by gear with `sel_fun`.
#'
#' When `sel_fun` changes the form of a gear, the gear's fixed values, start values and bounds of the old form
#' (`sel_fixed`, `sel_init`, `settings$sel_bounds`, e.g. SS3's from [ss3rep_to_flacc()]) are dropped, and the gear's
#' start values are taken from [flacc_start()]. A time-varying selectivity of the gear (`settings$sel_tv`) is kept with
#' its parameter index, which refers to the new form; give `settings = list(sel_tv = ...)` to change it.
#'
#' Start values: by default (`start = "input"`) the start values given to the original fit (if any), so the update
#' is the fit that [fit_flacc()] would give with the changed inputs. `start = "fit"` starts from the estimates of the fit
#' (`fit$par`), which is faster for small changes (a weight, a fixed value, a prior); estimates that no longer apply
#' (other lengths, selectivity of a changed form, deviations of a changed `sel_tv`) are not used. `start = "default"`
#' uses [flacc_start()] only, or give a list of start values.
#'
#' Fits saved without the TMB object (e.g. by FLaccWorld) can be updated: only `data`, `settings`, `args` and `par`
#' are needed.
#'
#' @param fit a `flacc_fit` ([fit_flacc()]).
#' @param data optional new [flacc_data()] object (default: the data of the fit).
#' @param settings a named list of [flacc_settings()] to change, or a complete `flacc_settings()` list (used as is,
#'   recognised by having all setting names).
#' @param sel_fun named list or character vector of selectivity forms by gear to change, e.g.
#'   `list(Fleet = "logistic_age", BTS = "dsnormal_age")` (see [sel_functions()]).
#' @param start `"input"`, `"fit"`, `"default"` or a list of start values (see Details).
#' @param ... other [fit_flacc()] arguments to change, by their full names (`pars`, `fleets`, `sel_fixed`, `sel_init`, `map`, `control`,
#'   `newton`, `newton_tol`, `se`, `silent`); unchanged arguments are taken from the fit.
#' @return a new `flacc_fit`.
#' @examples
#' \dontrun{
#' f1 <- update_flacc(fit, settings = list(sigR = 0.6))
#' f2 <- update_flacc(fit, sel_fun = list(Fleet = "logistic_age", BTS = "dsnormal_age"))
#' f3 <- update_flacc(fit, settings = list(obs_model = "dm"), start = "fit", se = FALSE)
#' f5 <- update_flacc(fit, pars = par_set(flacc_pars(fit), "sel.OTB.mode", est = TRUE), start = "fit")
#' f4 <- update(fit, settings = list(bio.years = c(2015, 2025)))   # the update() method
#' }
#' @seealso [fit_flacc()], [flacc_settings()]
#' @export
update_flacc <- function(fit, ..., data = NULL, settings = NULL, sel_fun = NULL, start = c("input", "fit", "default")) {
  if (!inherits(fit, "flacc_fit") && is.null(fit$data)) stop("fit must be a flacc_fit")
  if (is.null(fit$settings)) stop("the fit has no stored settings")
  dat <- data %||% fit$data
  args <- fit$args %||% list()
  if (is.null(fit$args)) warning("the fit has no stored fit_flacc() arguments: defaults are used unless given", call. = FALSE)
  # settings: replace the named ones (a complete flacc_settings() list is used as is)
  set <- fit$settings_user %||% fit$settings   # without what a parameter table put in (it is applied again)
  if (length(settings)) {
    if (!is.list(settings) || is.null(names(settings)) || any(names(settings) == ""))
      stop("settings must be a named list of flacc_settings()")
    if (all(names(flacc_settings()) %in% names(settings))) set <- settings
    else {
      bad <- setdiff(names(settings), names(flacc_settings()))
      if (length(bad)) stop("unknown setting(s): ", paste(bad, collapse = ", "))
      for (n in names(settings)) set[n] <- list(settings[[n]])
    }
  }
  # other fit_flacc() arguments
  extra <- list(...)
  bad <- setdiff(names(extra), setdiff(names(formals(fit_flacc)), c("data", "settings", "start")))
  if (length(bad)) stop("unknown fit_flacc() argument(s): ", paste(bad, collapse = ", "))
  for (n in names(extra)) args[n] <- list(extra[[n]])
  # selectivity forms changed in a fleet table go through sel_fun (drops the old form's fixed values and bounds)
  if (!is.null(extra$fleets)) {
    fs <- stats::setNames(extra$fleets$sel, extra$fleets$name); fs <- fs[!is.na(fs) & names(fs) %in% dat$gears]
    fs <- fs[fs != unlist(dat$sel_fun[names(fs)])]
    sel_fun <- c(as.list(sel_fun), as.list(fs)[setdiff(names(fs), names(sel_fun))])
  }
  # selectivity forms by gear
  changed <- character(0)
  if (length(sel_fun)) {
    sel_fun <- as.list(sel_fun)
    if (is.null(names(sel_fun)) || any(names(sel_fun) == "")) stop("sel_fun must be named by gear")
    bad <- setdiff(names(sel_fun), dat$gears)
    if (length(bad)) stop("sel_fun: unknown gear(s) ", paste(bad, collapse = ", "), "; gears: ", paste(dat$gears, collapse = ", "))
    bad <- setdiff(unlist(sel_fun), sel_functions()$sel_fun)
    if (length(bad)) stop("sel_fun: unknown form(s) ", paste(bad, collapse = ", "), " (see sel_functions())")
    for (g in names(sel_fun)) {
      old <- dat$sel_fun[[g]]
      if (identical(old, sel_fun[[g]])) next
      if (sel_is_age(sel_fun[[g]]) && !length(dat$caas))
        warning("sel_fun (", g, "): a form at age without age compositions", call. = FALSE)
      dat$sel_fun[[g]] <- sel_fun[[g]]; changed <- c(changed, g)
      if (!is.null(extra$sel_fixed[[g]]) || !is.null(extra$sel_init[[g]])) next   # given for the new form
      args$sel_fixed[[g]] <- NULL; args$sel_init[[g]] <- NULL
      if (is.null(settings$sel_bounds)) set$sel_bounds[[g]] <- NULL
    }
    if (length(changed)) {
      tv <- intersect(changed, names(set$sel_tv))
      if (length(tv) && is.null(settings$sel_tv))
        message("update_flacc: time-varying selectivity kept for ", paste(tv, collapse = ", "),
                " (par index of the new form; change it with settings = list(sel_tv = ...))")
    }
  }
  # start values
  if (is.character(start)) {
    start <- match.arg(start)
    st <- switch(start, input = args$start, default = NULL, fit = {
      p <- fit$par
      if (is.null(p)) { warning("the fit has no estimates (fit$par): start = 'default' is used", call. = FALSE); NULL }
      else {
        if (length(changed)) p$Sm <- NULL   # selectivity of another form
        if (length(changed) || !identical(set$sel_tv, fit$settings$sel_tv)) p$sel_dev <- NULL
        # parameters whose values come from the settings or data (fixed values such as sigR, h, M, growth, or
        # their start values) take the new values where these changed
        s_old <- tryCatch(flacc_start(fit$data, fit$settings), error = function(e) NULL)
        s_new <- tryCatch(flacc_start(dat, do.call(flacc_settings, set)), error = function(e) NULL)
        if (!is.null(s_old) && !is.null(s_new)) {
          moved <- names(s_new)[vapply(names(s_new), function(k) !isTRUE(all.equal(s_old[[k]], s_new[[k]])), TRUE)]
          p[intersect(moved, setdiff(names(p), "Sm"))] <- NULL
        }
        p
      }
    })
    if (start == "input" && length(changed) && !is.null(st)) st$Sm <- NULL
  } else st <- start
  args$start <- NULL
  do.call(fit_flacc, c(list(data = dat, settings = set, start = st), args))
}

#' @rdname update_flacc
#' @param object a `flacc_fit`.
#' @importFrom stats update
#' @export
update.flacc_fit <- function(object, ...) update_flacc(object, ...)
