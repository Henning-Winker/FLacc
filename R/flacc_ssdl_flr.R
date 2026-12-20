# Conversion between the SS-DL csv format (read_ssdl() / write_ssdl()) and FLR objects (FLQuants, FLIndices, FLPar),
# the two ways of giving data to flacc_data().

#' SS-DL data as FLR objects, and FLR objects as SS-DL files
#'
#' `ssdl_to_flr()` turns data read from SS-DL files ([read_ssdl()]) into FLR objects: catch as `FLQuants` (one
#' `FLQuant` per fleet, by year), length compositions as `FLQuants` (length x year x unit, units `F`, `M` for sexed
#' and `unique` for unsexed samples, as FLicc), indices as `FLIndices` of `FLIndexBiomass` (`index.var()` holds the SE
#' of the log index, the `range()` start and end of the survey the time of year, as JABBA3), and the life history as an
#' `FLPar` (one sex) or a list of `FLPar` by sex. The other inputs of [flacc_data()] (selectivity forms, timing,
#' sample size caps) are kept as they are, so `do.call(flacc_data, ssdl_to_flr(x))` gives the same data object as
#' `x$data`.
#'
#' `flr_to_ssdl()` does the reverse: from FLR objects (or a list of [flacc_data()] arguments that holds them) to the
#' SS-DL csv files, through [write_ssdl()].
#'
#' @param x for `ssdl_to_flr()`: the result of [read_ssdl()]. For `flr_to_ssdl()`: a list of [flacc_data()]
#'   arguments with `catch` (`FLQuants` or named numeric vectors), `lfd` (`FLQuants`), `indices` (`FLIndices` or data
#'   frames) and `lhpar` (`FLPar`, list of `FLPar` by sex, or a list).
#' @param dir output folder of the csv files.
#' @return `ssdl_to_flr()`: a list of [flacc_data()] arguments with FLR objects (class `flacc_flr`).
#'   `flr_to_ssdl()`: the file paths, invisibly.
#' @examples
#' \dontrun{
#' x <- read_ssdl("Catches.csv", "Lengths.csv", index = "Index.csv", lh = "Life history file.csv")
#' fl <- ssdl_to_flr(x)            # FLQuants, FLIndices, FLPar
#' dat <- do.call(flacc_data, fl)  # the same data as x$data
#' flr_to_ssdl(fl, "ssdl_copy")    # and back to SS-DL files
#' }
#' @export
ssdl_to_flr <- function(x) {
  inp <- if (inherits(x, "flacc_ssdl")) x$inputs else x
  yr <- function(v) as.numeric(names(v))
  catch <- FLCore::FLQuants(lapply(inp$catch, function(v)
    FLCore::FLQuant(as.numeric(v), dimnames = list(age = "all", year = yr(v)), units = "t")))
  lfd <- FLCore::FLQuants(lapply(inp$lfd, function(m) {
    if (inherits(m, "FLQuant")) return(m)
    ms <- if (is.matrix(m)) list(unique = m) else { names(m)[names(m) == "U"] <- "unique"; m }
    a <- simplify2array(lapply(ms, as.matrix))
    if (length(dim(a)) == 2) a <- array(a, c(dim(a), 1))
    FLCore::FLQuant(array(a, c(dim(a), 1, 1, 1)), dimnames = list(len = rownames(ms[[1]]), year = colnames(ms[[1]]), unit = names(ms)),
                    units = "cm")
  }))
  out <- inp; out$catch <- catch; out$lfd <- lfd
  if (length(inp$indices)) {
    out$indices <- FLCore::FLIndices(lapply(stats::setNames(names(inp$indices), names(inp$indices)), function(n) {
      d <- inp$indices[[n]]
      q <- FLCore::FLQuant(d$value, dimnames = list(age = "all", year = d$year))
      ix <- FLCore::FLIndexBiomass(index = q, name = n)
      FLCore::index.var(ix) <- FLCore::FLQuant(d$se %||% 0.2, dimnames = dimnames(q))
      tt <- inp$index.time; t <- if (!is.null(tt) && n %in% names(tt)) tt[[n]] else 0.5
      ix@range[c("startf", "endf")] <- t
      ix
    }))
  }
  lp <- inp$lhpar
  tofp <- function(l) FLCore::FLPar(unlist(l[vapply(l, function(v) is.numeric(v) && length(v) == 1, TRUE)]))
  out$lhpar <- if (is.list(lp) && all(c("F", "M") %in% names(lp)) && is.list(lp$F)) list(F = tofp(lp$F), M = tofp(lp$M)) else tofp(lp)
  structure(out, class = c("flacc_flr", "list"))
}

#' @rdname ssdl_to_flr
#' @export
flr_to_ssdl <- function(x, dir) {
  inp <- unclass(x)
  # catch: FLQuants -> named numeric vectors
  inp$catch <- lapply(inp$catch, function(q) if (inherits(q, "FLQuant")) stats::setNames(c(q), dimnames(q)$year) else q)
  # indices: FLIndices -> data frames (year, value, se) and the time of year
  if (inherits(inp$indices, "FLIndices") || (length(inp$indices) && methods::is(inp$indices[[1]], "FLIndex"))) {
    tt <- c()
    inp$indices <- lapply(inp$indices, function(ix) {
      q <- FLCore::index(ix); v <- FLCore::index.var(ix)
      data.frame(year = as.numeric(dimnames(q)$year), value = c(q), se = if (all(is.na(v))) 0.2 else c(v))
    })
    for (n in names(x$indices)) { r <- x$indices[[n]]@range; tt[n] <- if (is.finite(r[["startf"]])) r[["startf"]] else 0.5 }
    inp$index.time <- inp$index.time %||% tt
    inp$index.sel <- inp$index.sel %||% stats::setNames(names(inp$indices), names(inp$indices))
  }
  # lengths: FLQuant units 'unique' -> unsexed
  inp$lfd <- lapply(inp$lfd, function(q) {
    if (!inherits(q, "FLQuant")) return(q)
    u <- dimnames(q)$unit
    if (length(u) == 1) return(matrix(q@.Data[, , 1, 1, 1, 1], nrow = dim(q)[1], dimnames = dimnames(q)[1:2]))
    stats::setNames(lapply(u, function(k) matrix(q@.Data[, , k, 1, 1, 1], nrow = dim(q)[1], dimnames = dimnames(q)[1:2])),
                    ifelse(u %in% c("unique", "U"), "U", u))
  })
  # life history: FLPar -> list
  lp <- inp$lhpar
  tol <- function(p) if (methods::is(p, "FLPar")) as.list(stats::setNames(c(p), dimnames(p)$params)) else p
  inp$lhpar <- if (is.list(lp) && all(c("F", "M") %in% names(lp)) && !methods::is(lp, "FLPar")) list(F = tol(lp$F), M = tol(lp$M)) else tol(lp)
  write_ssdl(inp, dir)
}
