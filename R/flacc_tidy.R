# Tidy settings (settings redesign, step 0): parameters by name, values on the natural scale, helper objects for time
# variation and priors, and a summary of what a model estimates. The new forms are translated into the internal ones
# before the model is set up, so a model written either way gives the same objective.

# ---- helpers -------------------------------------------------------------------------------------------------------

#' Time variation: random walk
#'
#' A random walk on a selectivity parameter over `years` (SS3 parameter deviations with link 3 / 4, or 23 / 24 with
#' the last value kept after the range).
#' @param years years of the walk: a range or a vector (its range is used).
#' @param se SD of the steps, on the parameter's natural scale for location parameters of FLicc forms (cm), else on
#'   the packed scale.
#' @param after `"keep"` (default) keeps the last value after the range (SS3 link 23); `"base"` returns to the base
#'   value (link 3).
#' @param additive `FALSE` (default) a random walk (SS3 link 3 / 23); `TRUE` independent deviations added to the base
#'   value in each year of the range (SS3 link 2 / 22).
#' @return a `flacc_tv` object.
#' @seealso [tv_block()] for steps at given years (time blocks).
#' @export
tv_rw <- function(years, se = 1, after = c("keep", "base"), additive = FALSE) {
  after <- match.arg(after)
  structure(list(type = "rw", years = range(years), se = se,
                 link = (if (after == "keep") 20 else 0) + (if (additive) 2 else 3)), class = "flacc_tv")
}

#' Time variation: blocks
#'
#' Time blocks on a selectivity parameter: the parameter steps to a new value in each year of `years` and keeps it
#' until the next step (as SS3 time blocks that run on to the next block), estimated as deviations with SD `se`
#' (a large `se`, the default, leaves the block values nearly free, as SS3's replacement blocks).
#' @param years first years of the blocks (the base value applies before the first).
#' @param se SD of each step, on the natural scale for the location of FLicc forms (cm), else on the packed scale
#'   (SS3 forms: the SS3 parameter's scale).
#' @return a `flacc_tv` object.
#' @examples
#' # gillnet mesh change in 2010 and 2018: the selectivity mode steps twice
#' st <- list(sel_tv = list(gillnet = list(mode = tv_block(c(2010, 2018), se = 10))))
#' @export
tv_block <- function(years, se = 10) {
  structure(list(type = "block", at = sort(unique(years)), years = range(years), se = se, link = 23), class = "flacc_tv")
}

#' @export
print.flacc_tv <- function(x, ...) {
  cat("tv:", x$type, x$years[1], "-", x$years[2], "se", x$se, "(SS3 link", x$link, ")\n"); invisible(x)
}

#' Priors
#'
#' `pr_lnorm(median, sd)`: lognormal (SD on the log scale); `pr_norm(mean, sd)`: normal; `pr_symbeta(sd)`: SS3's
#' symmetric beta between the parameter's bounds (Pr_SD).
#' @param median,mean,sd prior parameters.
#' @return a `flacc_prior` object.
#' @export
pr_lnorm <- function(median, sd) structure(list(type = "lnorm", mu = median, sd = sd), class = "flacc_prior")
#' @rdname pr_lnorm
#' @export
pr_norm <- function(mean, sd) structure(list(type = "norm", mu = mean, sd = sd), class = "flacc_prior")
#' @rdname pr_lnorm
#' @export
pr_symbeta <- function(sd) structure(list(type = "symbeta", mu = NA_real_, sd = sd), class = "flacc_prior")

#' @export
print.flacc_prior <- function(x, ...) {
  cat("prior:", x$type, if (is.finite(x$mu)) paste0("(", x$mu, ", ", x$sd, ")") else paste0("(sd ", x$sd, ")"), "\n")
  invisible(x)
}

# ---- parameter names of a selectivity form ---------------------------------------------------------------------------

# names of the packed selectivity parameters of a form, in packed order (logistic: SL95 is packed as SL95 - SL50)
sel_par_labels <- function(sel_fun, n = NULL) {
  if (sel_per_age(sel_fun)) return(paste0("P", seq_len(n)))
  tb <- sel_functions(); p <- tb$pars[match(sel_fun, tb$sel_fun)]
  if (is.na(p)) stop("unknown sel_fun ", sel_fun)
  trimws(strsplit(p, ",")[[1]])
}

# position of a named parameter in a gear's packed vector
sel_par_pos <- function(sel_fun, par, n = NULL) {
  lab <- sel_par_labels(sel_fun, n); k <- match(par, lab)
  if (is.na(k)) stop("selectivity '", sel_fun, "' has no parameter '", par, "' (parameters: ", paste(lab, collapse = ", "), ")")
  k
}

# ---- translation of the tidy forms ------------------------------------------------------------------------------------

#' Translate tidy settings into FLacc's internal forms
#'
#' Called by [fit_flacc()]; settings already in the old forms pass unchanged.
#' * `sel_tv = list(<gear> = list(<par> = tv_rw(...), ...))`: by parameter name (old: `list(par = k, years, se, link)`).
#' * `sel_symbeta = list(<gear> = c(<par> = Pr_SD, ...))`: by name (old: a vector by position).
#' * `sel_bounds = list(<gear> = list(<par> = c(lo, hi), ...))`: natural scale (cm, years; SS3 forms their own scale),
#'   for all forms (old: packed `lo`, `hi` vectors, SS3 forms only).
#' * `sel_prior = list(<gear> = list(<par> = pr_lnorm(...)))`: prior objects (old: `c(mean, sd)`).
#' * `q_group`, `var_group`: index name -> group name (old: `sets.q`, `sets.var` by index position).
#' * `catch.sd = c(.default = , <fleet> = )`: a default for fleets not named.
#' @param data a `flacc_data` object.
#' @param settings settings list.
#' @return settings in the internal forms.
#' @export
flacc_tidy_settings <- function(data, settings) {
  gears <- data$gears
  nage <- length(data$biol$ages)
  np_of <- function(g) sel_npar(data$sel_fun[[g]], nage)
  chk_gear <- function(g, what) if (!g %in% gears) stop(what, ": unknown gear '", g, "' (gears: ", paste(gears, collapse = ", "), ")")
  # selectivity time variation by name
  if (length(settings$sel_tv)) {
    out <- list()
    for (g in names(settings$sel_tv)) {
      x <- settings$sel_tv[[g]]
      named <- is.list(x) && length(x) && !is.null(names(x)) && all(vapply(x, inherits, TRUE, "flacc_tv"))
      if (!named) { out[[g]] <- x; next }
      chk_gear(g, "sel_tv")
      out[[g]] <- unname(lapply(names(x), function(p) {
        tv <- x[[p]]
        list(par = sel_par_pos(data$sel_fun[[g]], p, np_of(g)), years = tv$years, at = tv$at, se = tv$se, link = tv$link)
      }))
    }
    settings$sel_tv <- out
  }
  # SS3 symmetric-beta Pr_SD by name
  if (length(settings$sel_symbeta)) {
    for (g in names(settings$sel_symbeta)) {
      v <- settings$sel_symbeta[[g]]
      if (is.null(names(v)) || !all(nzchar(names(v)))) next
      chk_gear(g, "sel_symbeta")
      n <- np_of(g); pv <- rep(NA_real_, n)
      for (p in names(v)) pv[sel_par_pos(data$sel_fun[[g]], p, n)] <- if (inherits(v[[p]], "flacc_prior")) v[[p]]$sd else v[[p]]
      settings$sel_symbeta[[g]] <- pv
    }
  }
  # bounds by name on the natural scale: kept named; flacc_sel_bounds() transforms them
  if (length(settings$sel_bounds)) for (g in names(settings$sel_bounds)) {
    b <- settings$sel_bounds[[g]]
    if (is.list(b) && !is.null(names(b)) && !all(names(b) %in% c("lo", "hi"))) {
      chk_gear(g, "sel_bounds")
      for (p in names(b)) sel_par_pos(data$sel_fun[[g]], p, np_of(g))   # checks the names
      attr(settings$sel_bounds[[g]], "natural") <- TRUE
    }
  }
  # priors given as prior objects
  if (length(settings$sel_prior)) for (g in names(settings$sel_prior)) {
    pr <- settings$sel_prior[[g]]
    settings$sel_prior[[g]] <- lapply(pr, function(x) if (inherits(x, "flacc_prior")) {
      if (x$type == "symbeta") stop("sel_prior: use sel_symbeta for symmetric-beta priors") else c(x$mu, x$sd) } else x)
  }
  # index groups by name
  idx <- names(data$indices)
  grp <- function(x, what) {
    if (is.null(x)) return(NULL)
    if (is.null(names(x))) stop(what, ": a vector named by index")
    bad <- setdiff(names(x), idx); if (length(bad)) stop(what, ": unknown index ", paste(bad, collapse = ", "))
    full <- stats::setNames(idx, idx); full[names(x)] <- x
    stats::setNames(as.integer(factor(full, levels = unique(full))), unname(full))   # names: group labels
  }
  if (!is.null(settings$q_group)) { settings$sets.q <- grp(settings$q_group, "q_group"); settings$q_group <- NULL }
  if (!is.null(settings$var_group)) { settings$sets.var <- grp(settings$var_group, "var_group"); settings$var_group <- NULL }
  # catch SD with a default
  cs <- settings$catch.sd
  if (!is.matrix(cs) && length(cs) > 1 && ".default" %in% names(cs)) {
    v <- stats::setNames(rep(cs[[".default"]], length(data$fleets)), data$fleets)
    o <- cs[setdiff(names(cs), ".default")]; v[names(o)] <- o
    settings$catch.sd <- v
  }
  settings
}

# natural-scale bounds of named selectivity parameters -> packed lo / hi at the gear's positions (NULL if none)
sel_bounds_natural <- function(b, sel_fun, n, scale) {
  if (!isTRUE(attr(b, "natural"))) return(NULL)
  lo <- rep(NA_real_, n); hi <- rep(NA_real_, n)
  for (p in names(b)) {
    k <- sel_par_pos(sel_fun, p, n)
    tr <- sel_par_transform(sel_fun, p, scale)
    if (is.null(tr)) stop("sel_bounds: '", p, "' of '", sel_fun, "' has no single packed element (e.g. SL95 of the logistic); bound its packed partner")
    lo[k] <- tr$f(b[[p]][1]); hi[k] <- tr$f(b[[p]][2])
  }
  list(lo = lo, hi = hi)
}

# ---- what a model estimates -----------------------------------------------------------------------------------------

# block of an internal parameter vector
flacc_par_block <- function(nm) {
  b <- c(log_R0 = "sr", log_sigR = "sr", atanh_rho = "sr", logit_h = "sr", log_rmult = "sr", log_F = "F", log_Finit = "Finit", log_Fsp = "spinup",
         rdev = "rec.dev", rdev_init = "rec.init", log_rinit = "rec.init", Sm = "sel", sel_dev = "sel.dev", sel_off = "sel.off",
         log_dm = "dm", ret_par = "ret", ret_dev = "ret.dev", area_x = "area", area_dev = "area.dev", log_q = "q", log_sdi = "sdi",
         log_linf = "growth", log_k = "growth", t0 = "growth", log_L1 = "growth", log_cvl = "growth", log_cvl2 = "growth",
         log_kmult = "growth", log_l2mult = "growth", log_rp = "growth", log_dM = "M", log_cM = "M")
  unname(ifelse(nm %in% names(b), b[nm], nm))
}

#' Summary of a model specification
#'
#' Builds the model without fitting and reports what is estimated, fixed by the user, given a prior, bounded or time
#' varying, by block (selectivity, F, q, recruitment, ...).
#' @param data a `flacc_data` object.
#' @param settings settings (list or [flacc_settings()]).
#' @param ... further arguments of [fit_flacc()] (`sel_fixed`, `sel_init`, `map`).
#' @return a `flacc_spec` object (a list with `blocks`, a data frame, and notes); printed as a summary.
#' @export
flacc_spec <- function(data, settings = list(), ...) {
  b <- fit_flacc(data, settings, ..., build_only = TRUE)
  pn <- names(b$obj$par); rn <- b$random
  fixed_n <- table(flacc_par_block(pn))
  rand_n <- if (length(rn)) table(flacc_par_block(rep(rn, vapply(rn, function(k) length(b$par[[k]]), 1)))) else integer(0)
  blk <- sort(unique(c(names(fixed_n), names(rand_n))))
  tb <- data.frame(block = blk, estimated = as.integer(fixed_n[blk]), random = as.integer(rand_n[blk]), stringsAsFactors = FALSE)
  tb[is.na(tb)] <- 0L
  st <- b$settings
  notes <- c(
    if (length(b$args$sel_fixed)) paste0("fixed by user: ", paste(vapply(names(b$args$sel_fixed), function(g)
      paste0(g, " (", paste(names(b$args$sel_fixed[[g]]), collapse = ", "), ")"), ""), collapse = "; ")),
    if (length(st$sel_prior)) paste0("selectivity priors: ", paste(vapply(names(st$sel_prior), function(g)
      paste0(g, " (", paste(names(st$sel_prior[[g]]), collapse = ", "), ")"), ""), collapse = "; ")),
    if (length(st$sel_symbeta)) paste0("symmetric-beta priors: ", paste(names(st$sel_symbeta), collapse = ", ")),
    if (b$setup$ntv) paste0("time-varying selectivity: ", paste(vapply(b$setup$tv, function(x)
      paste0(data$gears[x$j], ".", sel_par_labels(data$sel_fun[[x$j]], b$setup$sel_n[x$j])[x$k], " (", min(data$years[x$yi]), "-",
             max(data$years[x$yi]), ", se ", x$se, ")"), ""), collapse = "; ")),
    if (!is.null(st$spinup) && !isFALSE(st$spinup)) paste0("spin-up: ", st$spinup$n, " years before ", min(b$data$years) + st$spinup$n),
    paste0("F: ", paste(ifelse(b$setup$hybrid, "hybrid", "parameter"), collapse = ", "), " (", paste(data$fleets, collapse = ", "), ")"))
  structure(list(blocks = tb, notes = notes, n_fixed = length(pn), n_random = sum(tb$random)), class = "flacc_spec")
}

#' @export
print.flacc_spec <- function(x, ...) {
  cat("FLacc model:", x$n_fixed, "estimated fixed-effect parameters", if (x$n_random) paste0("+ ", x$n_random, " random effects"), "\n")
  print(x$blocks, row.names = FALSE)
  if (length(x$notes)) cat(paste0("- ", x$notes), sep = "\n")
  invisible(x)
}
