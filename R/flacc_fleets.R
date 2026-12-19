# ---- fleet table (settings redesign, step 3) -------------------------------------------------------------------------
# One row per fleet, gear or index with the settings chosen once per row, as SS3's fleet section. flacc_fleets() builds
# it from the data and settings; fleet_set() changes cells; fit_flacc(fleets = ) and update_flacc(fleets = ) write the
# changed cells back into the settings (and selectivity forms into the data). Only cells that differ from the table
# the settings themselves give are written, so an unchanged table changes nothing.

flacc_fleet_cols <- c("catch_sd", "F_method", "sel", "lambda_lfd", "ess_mult", "dm_fixed", "comp_part",
                      "lambda_index", "se_add", "q_group", "var_group")

#' Fleet table: per-fleet, gear and index settings
#'
#' One row per catch fleet, gear with length (or age) samples, and abundance index, with a column for each setting
#' that is chosen once per row. Cells that do not apply to a row (e.g. `catch_sd` of a survey) are `NA`.
#'
#' Columns: `catch`, `comps`, `index` (what the row has in the data, read-only); `catch_sd` (SD of log catch, as
#' `catch.sd`); `F_method` ("parameter" or "hybrid", as resolved from `F_method`); `sel` (selectivity form, see
#' [sel_functions()]); `lambda_lfd` (likelihood weight of the compositions); `ess_mult` (multiplier of their input
#' sample size, `var_adj$lfd`); `dm_fixed` (Dirichlet-multinomial theta fixed); `comp_part` ("retained", "discard",
#' "total"); `lambda_index` (index likelihood weight); `se_add` (SE added to the log index, `var_adj$index`);
#' `q_group`, `var_group` (indices with the same group share catchability or observation variance).
#'
#' @param x a [flacc_data()] object or a `flacc_fit`.
#' @param settings settings ([flacc_settings()] or a named list of them) when `x` is data.
#' @return a `flacc_fleets` data frame.
#' @examples
#' \dontrun{
#' fl <- flacc_fleets(dat)
#' fl <- fleet_set(fl, "OTB", F_method = "parameter", catch_sd = 0.05, ess_mult = 0.6)
#' fl <- fleet_set(fl, c("net", "OTd", "OTS"), catch_sd = 0.1)
#' fl <- fleet_set(fl, "cpue_.*", q_group = "cpue")       # one q for all CPUE series
#' fit <- fit_flacc(dat, st, fleets = fl)
#' }
#' @seealso [fleet_set()], [flacc_pars()], [flacc_spec()]
#' @export
flacc_fleets <- function(x, settings = list()) {
  if (inherits(x, "flacc_fit") || (!is.null(x$data) && !is.null(x$settings))) { d <- x$data; st <- x$settings }   # as fitted (tables applied)
  else { d <- x; st <- settings }
  if (!isTRUE(all(names(flacc_settings()) %in% names(st)))) st <- do.call(flacc_settings, st)
  st <- flacc_tidy_settings(d, st)
  fl <- d$fleets; gr <- d$gears; ix <- names(d$indices) %||% character(0)
  nm <- unique(c(fl, gr, ix))
  has_comp <- function(g) {
    if (!g %in% gr) return(FALSE)
    sum(d$comps[[g]]$obs %||% 0, na.rm = TRUE) > 0 ||       # as fit_flacc's has_comp
      any(vapply(d$caas %||% list(), function(ca) identical(ca$gear, g) && !isTRUE(ca$ghost), TRUE))
  }
  tb <- data.frame(name = nm, catch = nm %in% fl, comps = vapply(nm, has_comp, TRUE), index = nm %in% ix,
                   stringsAsFactors = FALSE, row.names = nm)
  na <- rep(NA, length(nm))
  # fleets
  csd <- flacc_catch_sd(st$catch.sd, fl); hyb <- flacc_F_method(d, st)
  tb$catch_sd <- as.numeric(na); tb$catch_sd[match(fl, nm)] <- csd
  tb$F_method <- as.character(na); tb$F_method[match(fl, nm)] <- ifelse(hyb, "hybrid", "parameter")
  # gears
  va <- st$var_adj %||% list(); part <- st$comp_part
  tb$sel <- as.character(na); tb$sel[match(gr, nm)] <- unlist(d$sel_fun[gr])
  tb$lambda_lfd <- as.numeric(na); tb$lambda_lfd[match(gr, nm)] <- vapply(gr, function(g) st$lambda.lfd[[g]] %||% 1, 1)
  tb$ess_mult <- as.numeric(na); tb$ess_mult[match(gr, nm)] <- vapply(gr, function(g) va$lfd[[g]] %||% 1, 1)
  tb$dm_fixed <- as.logical(na); tb$dm_fixed[match(gr, nm)] <- gr %in% st$dm_fixed
  tb$comp_part <- as.character(na)
  tb$comp_part[match(gr, nm)] <- vapply(gr, function(g) {
    p <- if (is.null(names(part))) NULL else part[[g]]
    p %||% if (g %in% fl && !is.null(st$retention[[g]])) "retained" else "total" }, "")
  # indices
  ni <- length(ix)
  tb$lambda_index <- as.numeric(na); tb$se_add <- as.numeric(na); tb$q_group <- as.character(na); tb$var_group <- as.character(na)
  if (ni) {
    tb$lambda_index[match(ix, nm)] <- vapply(ix, function(g) st[["lambda"]][[g]] %||% 1, 1)
    tb$se_add[match(ix, nm)] <- vapply(ix, function(g) va$index[[g]] %||% 0, 1)
    grp <- function(sets) {
      if (!is.null(names(sets))) return(names(sets))          # labels given with q_group / var_group
      sets <- sets %||% seq_len(ni)
      vapply(seq_len(ni), function(i) paste(ix[sets == sets[i]], collapse = "+"), "") }
    tb$q_group[match(ix, nm)] <- grp(st$sets.q); tb$var_group[match(ix, nm)] <- grp(st$sets.var)
  }
  rownames(tb) <- tb$name
  structure(tb, class = c("flacc_fleets", "data.frame"))
}

#' @export
print.flacc_fleets <- function(x, ...) {
  y <- as.data.frame(unclass(x)); y[] <- lapply(y, function(v) { v <- as.character(v); v[is.na(v)] <- "."; v })
  for (k in intersect(c("catch", "comps", "index", "dm_fixed"), names(y))) y[[k]] <- ifelse(y[[k]] == "TRUE", "x", ifelse(y[[k]] == "FALSE", "", y[[k]]))
  print(y, row.names = FALSE, right = FALSE)
  invisible(x)
}

#' Change cells of a fleet table
#'
#' @param fl a [flacc_fleets()] table.
#' @param name row names: a vector of names, or one regular expression matched against the whole name (`"cpue_.*"`).
#' @param ... columns to set, e.g. `catch_sd = 0.1`, `F_method = "parameter"`, `sel = "logistic"`, `q_group = "cpue"`.
#' @return the changed table; changed rows are recorded for [flacc_spec()] and the fit.
#' @export
fleet_set <- function(fl, name, ...) {
  if (!inherits(fl, "flacc_fleets")) stop("fl must be a flacc_fleets() table")
  v <- list(...)
  bad <- setdiff(names(v), flacc_fleet_cols)
  if (length(bad)) stop("fleet_set: unknown column(s) ", paste(bad, collapse = ", "), "; columns: ", paste(flacc_fleet_cols, collapse = ", "))
  rows <- if (length(name) == 1 && !name %in% fl$name) grep(paste0("^(", name, ")$"), fl$name) else match(name, fl$name)
  if (!length(rows) || anyNA(rows)) stop("fleet_set: no row ", paste(name[is.na(rows) | !length(rows)], collapse = ", "),
                                         "; rows: ", paste(fl$name, collapse = ", "))
  need <- c(catch_sd = "catch", F_method = "catch", sel = "comps", lambda_lfd = "comps", ess_mult = "comps",
            dm_fixed = "comps", comp_part = "comps", lambda_index = "index", se_add = "index", q_group = "index", var_group = "index")
  for (k in names(v)) {
    ok <- if (k == "sel") !is.na(fl$sel[rows]) else fl[[need[[k]]]][rows]
    if (!all(ok)) stop("fleet_set: '", k, "' does not apply to ", paste(fl$name[rows][!ok], collapse = ", "))
    if (k == "F_method" && !all(v[[k]] %in% c("parameter", "hybrid"))) stop("F_method: 'parameter' or 'hybrid'")
    if (k == "sel" && !all(v[[k]] %in% sel_functions()$sel_fun)) stop("sel: unknown form ", v[[k]], " (see sel_functions())")
    if (k == "comp_part" && !all(v[[k]] %in% c("retained", "discard", "total"))) stop("comp_part: 'retained', 'discard' or 'total'")
    fl[[k]][rows] <- v[[k]]
  }
  attr(fl, "changed") <- union(attr(fl, "changed"), fl$name[rows])
  fl
}

# write a fleet table into data (selectivity forms) and settings: only cells that differ from the table the data and
# settings give now. Returns list(data, settings, sel_changed).
flacc_fleets_apply <- function(fl, data, settings) {
  if (is.data.frame(fl) && !inherits(fl, "flacc_fleets")) fl <- structure(fl, class = c("flacc_fleets", "data.frame"))
  base <- flacc_fleets(data, settings)
  if (!setequal(fl$name, base$name)) stop("fleets: rows ", paste(setdiff(union(fl$name, base$name), intersect(fl$name, base$name)), collapse = ", "),
                                          " do not match the data (rows: ", paste(base$name, collapse = ", "), ")")
  fl <- fl[base$name, , drop = FALSE]
  dif <- function(k) { a <- fl[[k]]; b <- base[[k]]; !((is.na(a) & is.na(b)) | (!is.na(a) & !is.na(b) & a == b)) }
  s <- settings; ix <- names(data$indices) %||% character(0); fls <- data$fleets; gr <- data$gears
  if (any(dif("catch_sd"))) s$catch.sd <- stats::setNames(fl$catch_sd[match(fls, fl$name)], fls)
  if (any(dif("F_method")) || any(dif("catch_sd")))   # keep resolved methods when catch SDs change ("auto" depends on them)
    s$F_method <- stats::setNames(fl$F_method[match(fls, fl$name)], fls)
  sel_changed <- fl$name[dif("sel")]
  for (g in sel_changed) data$sel_fun[[g]] <- fl$sel[match(g, fl$name)]
  if (any(dif("lambda_lfd"))) s$lambda.lfd <- as.list(stats::setNames(fl$lambda_lfd[match(gr, fl$name)], gr))
  if (any(dif("ess_mult"))) { s$var_adj <- s$var_adj %||% list(); s$var_adj$lfd <- stats::setNames(fl$ess_mult[match(gr, fl$name)], gr) }
  if (any(dif("dm_fixed"))) s$dm_fixed <- gr[fl$dm_fixed[match(gr, fl$name)] %in% TRUE]
  if (any(dif("comp_part"))) s$comp_part <- stats::setNames(fl$comp_part[match(gr, fl$name)], gr)
  if (any(dif("lambda_index"))) s[["lambda"]] <- as.list(stats::setNames(fl$lambda_index[match(ix, fl$name)], ix))
  if (any(dif("se_add"))) { s$var_adj <- s$var_adj %||% list(); s$var_adj$index <- stats::setNames(fl$se_add[match(ix, fl$name)], ix) }
  if (any(dif("q_group"))) { s$q_group <- stats::setNames(fl$q_group[match(ix, fl$name)], ix); s$sets.q <- NULL }
  if (any(dif("var_group"))) { s$var_group <- stats::setNames(fl$var_group[match(ix, fl$name)], ix); s$sets.var <- NULL }
  list(data = data, settings = s, sel_changed = sel_changed)
}
