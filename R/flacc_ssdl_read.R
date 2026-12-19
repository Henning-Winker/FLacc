# Read the data files of SS-DL (Cope's Stock Synthesis data-limited tool, the SAC tool) into FLacc inputs.

#' Read SS-DL data files into FLacc
#'
#' Reads the csv files of the SS-DL tool (Stock Synthesis data-limited / SAC tool, J. Cope) and returns the inputs
#' of [flacc_data()], the data object, starting settings and the fleet table, so a model set up for SS-DL can be fitted
#' with FLacc (and FLaccApp reads the same files).
#'
#' Files (any can be `NULL` except the catches or lengths, and the life history):
#' * `catch`: `Year`, then one column per fleet (the column names are the fleet names; fleet 1 is the first).
#' * `lengths`: `Year, Month, Fleet, Sex, Nsamps`, then one column per length bin (lower limit, cm). `Fleet` numbers
#'   above the number of catch fleets are surveys. Sex as SS3: 0 unsexed, 1 females, 2 males, 3 both sexes in one
#'   row (female bins, then male bins).
#' * `ages`: `Year, Month, Fleet, Sex, Ageing_error, Lbin_low, Lbin_hi, Nsamps`, then one column per age. Rows with
#'   `Lbin_low = -1` are age compositions (`caa`); others are conditional age at length (`alk`, at `Lbin_low`).
#' * `index`: `Year, Month, Fleet, Index, CV, Label`. The label names the index (and a survey fleet).
#' * `lh`: the life-history file, `Parameter, Female, Male` with rows M, Linf, k, t0, CV, L50%, L95%, W-L a, W-L b
#'   (fecundity rows are not used). A male column makes a two-sex model.
#'
#' Counts in each composition row are rescaled to sum to `Nsamps`; `ess` caps the input sample size as in
#' [flacc_data()]. Fleet length samples are treated as taken through the year (`"continuous"`); survey samples and
#' indices at the start of their month (SS3 month 7 = 0.5).
#'
#' @param catch,lengths,ages,index,lh file paths or data frames (see Details).
#' @param h,sigR steepness and recruitment SD (not in SS-DL's life-history file).
#' @param tmax maximum age (plus group); default from M: `ceiling(log(100) / M)`, at most 100.
#' @param sel_fun selectivity form for every gear with lengths, or a vector named by gear (see [sel_functions()]).
#' @param ess cap of the input sample size (number or named by gear).
#' @param index_units `"biomass"` (default) or `"numbers"`, one value or named by index.
#' @return a list of class `flacc_ssdl`: `data` ([flacc_data()]), `inputs` (its arguments), `settings`
#'   (`list(ngtg = 1)`), `fleets` ([flacc_fleets()]), `names` (fleet numbers to names) and `notes`.
#' @examples
#' \dontrun{
#' x <- read_ssdl(catch = "Catches.csv", lengths = "Lengths.csv", index = "Index.csv", lh = "Life history file.csv")
#' fit <- fit_flacc(x$data, x$settings)
#' }
#' @export
read_ssdl <- function(catch = NULL, lengths = NULL, ages = NULL, index = NULL, lh, h = 0.7, sigR = 0.5, tmax = NULL,
                      sel_fun = "logistic", ess = 200, index_units = "biomass") {
  rd <- function(x) if (is.null(x)) NULL else if (is.data.frame(x)) x else
    utils::read.csv(x, check.names = FALSE, stringsAsFactors = FALSE, strip.white = TRUE)
  ct <- rd(catch); ln <- rd(lengths); ag <- rd(ages); ix <- rd(index); lhd <- rd(lh)
  notes <- character(0); note <- function(...) notes <<- c(notes, paste0(...))
  clean <- function(x) gsub("[^A-Za-z0-9_.]+", "_", trimws(x))
  if (is.null(ct)) stop("read_ssdl: the catch file is needed (a catch-free model can be set up with flacc_data())")
  names(ct)[1] <- "Year"
  fleets <- clean(names(ct)[-1]); names(ct)[-1] <- fleets; nf <- length(fleets)
  # names of fleet numbers: catch fleets, then surveys named from the index labels
  fname <- stats::setNames(fleets, seq_len(nf))
  others <- sort(unique(c(if (!is.null(ln)) ln$Fleet, if (!is.null(ag)) abs(ag$Fleet), if (!is.null(ix)) ix$Fleet)))
  for (f in setdiff(abs(others), seq_len(nf))) {
    lab <- if (!is.null(ix) && "Label" %in% names(ix)) unique(clean(ix$Label[ix$Fleet == f])) else character(0)
    fname[as.character(f)] <- if (length(lab) == 1 && nzchar(lab) && !lab %in% fleets) lab else paste0("survey", f)
  }
  fid <- function(f) unname(fname[as.character(abs(f))])
  years <- sort(unique(ct$Year))
  catch_l <- lapply(stats::setNames(fleets, fleets), function(f) stats::setNames(as.numeric(ct[[f]]), ct$Year))
  for (f in fleets) if (all(catch_l[[f]] == 0, na.rm = TRUE)) note("fleet ", f, " has no catch")
  # lengths: per gear, a list of matrices len x year by sex (F, M, U), counts rescaled to Nsamps
  lfd <- list(); timing <- list(); n_by <- list()
  if (!is.null(ln) && nrow(ln)) {
    bins <- suppressWarnings(as.numeric(names(ln)[-(1:5)]))
    if (anyNA(bins)) stop("read_ssdl: length bin columns must be numeric (lower limits in cm)")
    nb <- length(bins)
    if (any(ln$Sex == 3)) {   # SS3 sex 3: female and male bins in one row (2 x bins)
      if (ncol(ln) - 5 == 2 * length(unique(bins))) { nb <- nb / 2; bins <- bins[seq_len(nb)] }
    }
    for (g in unique(ln$Fleet)) {
      gn <- fid(g); x <- ln[ln$Fleet == g, , drop = FALSE]; yrs <- sort(unique(x$Year))
      mats <- list()
      add <- function(sx, yr, v) {
        if (is.null(mats[[sx]])) mats[[sx]] <<- matrix(0, nb, length(yrs), dimnames = list(bins, yrs))
        mats[[sx]][, as.character(yr)] <<- mats[[sx]][, as.character(yr)] + v
      }
      for (r in seq_len(nrow(x))) {
        v <- as.numeric(unlist(x[r, -(1:5)])); v[is.na(v)] <- 0; ns <- x$Nsamps[r]
        if (sum(v) <= 0) next
        v <- v / sum(v) * (if (is.finite(ns) && ns > 0) ns else sum(v))
        if (x$Sex[r] == 3) { add("F", x$Year[r], v[seq_len(nb)]); add("M", x$Year[r], v[nb + seq_len(nb)]) }
        else add(c("U", "F", "M")[x$Sex[r] + 1], x$Year[r], v[seq_len(nb)])
      }
      lfd[[gn]] <- if (length(mats) == 1 && names(mats) == "U") mats$U else mats
      survey <- !(abs(g) %in% seq_len(nf))
      mo <- unique(x$Month)
      timing[[gn]] <- if (!survey) "continuous" else (mo[1] - 1) / 12
      if (survey && length(mo) > 1) note("lengths of ", gn, ": several months; the first (", mo[1], ") is used")
    }
  }
  gears <- names(lfd)
  if (!length(gears)) stop("read_ssdl: FLacc needs length (or age) compositions for at least one fleet")
  sf <- if (!is.null(names(sel_fun))) sel_fun else stats::setNames(rep(sel_fun, length(gears)), gears)
  sf <- stats::setNames(vapply(gears, function(g) unname(sf[g] %||% sf[1] %||% "logistic"), ""), gears)
  sf[is.na(sf)] <- "logistic"
  nolen <- setdiff(fleets, gears)
  if (length(nolen)) note("fleet(s) without lengths: ", paste(nolen, collapse = ", "),
                          " (FLacc needs a selectivity for every fleet: add lengths, or mirror a fleet in the fleet table)")
  # ages: compositions (Lbin_low = -1) and conditional age at length
  caa <- NULL; alk <- NULL
  if (!is.null(ag) && nrow(ag)) {
    acol <- names(ag)[-(1:8)]; ages_v <- suppressWarnings(as.numeric(acol))
    long <- do.call(rbind, lapply(seq_len(nrow(ag)), function(r) {
      v <- as.numeric(unlist(ag[r, -(1:8)])); v[is.na(v)] <- 0
      if (sum(v) <= 0) return(NULL)
      data.frame(gear = fid(ag$Fleet[r]), year = ag$Year[r], age = ages_v, n = v,
                 sex = c("U", "F", "M", "U")[ag$Sex[r] + 1], lbin = ag$Lbin_low[r], nsamp = ag$Nsamps[r])
    }))
    long <- long[long$n > 0, ]
    m <- long$lbin < 0
    if (any(m)) caa <- long[m, c("gear", "year", "age", "n", "sex", "nsamp")]
    if (any(!m)) { alk <- long[!m, c("gear", "year", "age", "n", "sex")]; alk$len <- long$lbin[!m] }
    if (!is.null(alk)) note("conditional age at length read as age-length samples (", sum(alk$n), " fish)")
  }
  # indices
  idx <- NULL; isel <- NULL; itime <- NULL
  if (!is.null(ix) && nrow(ix)) {
    ix$Label <- if ("Label" %in% names(ix)) clean(ix$Label) else ""
    idx <- list(); isel <- c(); itime <- c()
    for (f in unique(ix$Fleet)) {
      x <- ix[ix$Fleet == f, ]
      lab <- unique(x$Label)
      nm <- if (length(lab) == 1 && nzchar(lab) && !(lab %in% c(setdiff(c(fleets, gears), fid(f)), names(idx)))) lab
            else if (abs(f) %in% seq_len(nf)) paste0("cpue_", fid(f)) else fid(f)
      idx[[nm]] <- data.frame(year = x$Year, value = x$Index, se = sqrt(log(1 + x$CV^2)))
      isel[nm] <- if (fid(f) %in% gears) fid(f) else "B"
      itime[nm] <- if (abs(f) %in% seq_len(nf)) 0.5 else (x$Month[1] - 1) / 12
      if (isel[nm] == "B") note("index ", nm, ": no lengths for its fleet, so it follows exploitable biomass (index.sel = 'B')")
    }
  }
  # life history
  lhp <- ssdl_lh(lhd, h = h, sigR = sigR, tmax = tmax)
  inputs <- list(catch = catch_l, lfd = lfd, lhpar = lhp, sel_fun = sf, timing = timing, ess = ess,
                 surveys = setdiff(gears, fleets))
  if (!is.null(idx)) inputs <- c(inputs, list(indices = idx, index.sel = isel, index.time = itime,
                                              index.units = stats::setNames(rep_len(index_units, length(idx)), names(idx))))
  if (!is.null(alk)) inputs$alk <- alk
  if (!is.null(caa)) inputs$caa <- caa
  if (!length(inputs$surveys)) inputs$surveys <- NULL
  dat <- do.call(flacc_data, inputs)
  st <- list(ngtg = 1)
  structure(list(data = dat, inputs = inputs, settings = st, fleets = tryCatch(flacc_fleets(dat, st), error = function(e) NULL),
                 names = fname, notes = notes), class = "flacc_ssdl")
}

#' @export
print.flacc_ssdl <- function(x, ...) {
  d <- x$data
  cat("SS-DL data read for FLacc:", length(d$years), "years", paste(range(d$years), collapse = "-"), "\n")
  cat("fleets:", paste(d$fleets, collapse = ", "), "\n")
  cat("gears with lengths:", paste(d$gears, collapse = ", "), "\n")
  if (length(d$indices)) cat("indices:", paste(names(d$indices), collapse = ", "), "\n")
  cat("sexes:", d$biol$nsex, "\n")
  if (length(x$notes)) cat(paste0("- ", x$notes), sep = "\n")
  invisible(x)
}

# SS-DL life-history file -> FLacc lhpar (one sex, or list(F, M))
ssdl_lh <- function(lhd, h = 0.7, sigR = 0.5, tmax = NULL) {
  if (is.null(lhd)) stop("read_ssdl: the life-history file (lh) is needed")
  num <- function(v) suppressWarnings(as.numeric(gsub("\\s+", "", strsplit(as.character(v), ",")[[1]][1])))
  key <- tolower(gsub("[^A-Za-z0-9]", "", lhd[[1]]))
  get <- function(k, col) { r <- match(k, key); if (is.na(r)) NA_real_ else num(lhd[[col]][r]) }
  one <- function(col) {
    p <- list(M = get("m", col), linf = get("linf", col), k = get("k", col), t0 = get("t0", col), cvl = get("cv", col),
              L50 = get("l50", col), L95 = get("l95", col), a = get("wla", col), b = get("wlb", col))
    p[!vapply(p, is.na, TRUE)]
  }
  fem <- one(2)
  for (k in c("M", "linf", "k")) if (is.null(fem[[k]])) stop("read_ssdl: life history needs ", k, " for females")
  fem$t0 <- fem$t0 %||% 0; fem$cvl <- fem$cvl %||% 0.1
  if (is.null(fem$L50)) { fem$L50 <- 0.66 * fem$linf }
  if (is.null(fem$L95)) fem$L95 <- 1.1 * fem$L50
  if (is.null(fem$a)) { fem$a <- 1e-5; fem$b <- 3 }
  tm <- tmax %||% min(100, ceiling(log(100) / fem$M))
  fem <- c(fem, list(s = h, sigR = sigR, tmax = tm))
  male <- if (ncol(lhd) >= 3) one(3) else list()
  if (!is.null(male$linf) && !is.null(male$k)) {
    male <- utils::modifyList(fem[c("M", "t0", "cvl", "a", "b", "s", "sigR", "tmax")], male)
    male$L50 <- male$L50 %||% fem$L50; male$L95 <- male$L95 %||% fem$L95
    return(list(F = fem, M = male))
  }
  fem
}

#' Write FLacc inputs as SS-DL data files
#'
#' The inverse of [read_ssdl()] for annual, one-area inputs: writes `Catches.csv`, `Lengths.csv`, `Index.csv`
#' (and `Life history file.csv`) in SS-DL's format, e.g. to make example files for FLaccApp or to run SS-DL on the
#' same data.
#' @param inputs a list of [flacc_data()] arguments (`catch`, `lfd`, `indices`, `index.sel`, `index.time`, `lhpar`).
#' @param dir output folder.
#' @return the file paths, invisibly.
#' @export
write_ssdl <- function(inputs, dir) {
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  fl <- names(inputs$catch)
  yrs <- sort(unique(as.numeric(unlist(lapply(inputs$catch, names)))))
  ct <- data.frame(Year = yrs)
  for (f in fl) ct[[f]] <- unname(inputs$catch[[f]][as.character(yrs)])
  ct[is.na(ct)] <- 0
  gears <- names(inputs$lfd); sv <- setdiff(gears, fl)
  idxn <- names(inputs$indices); svx <- setdiff(names(inputs$indices), paste0("cpue_", fl))
  # fleet numbers: catch fleets, then surveys (gears without catch and indices of no fleet)
  extra <- unique(c(sv, setdiff(svx, sv)))
  num <- stats::setNames(seq_along(c(fl, extra)), c(fl, extra))
  rows <- list()
  for (g in gears) {
    x <- inputs$lfd[[g]]; sexl <- if (is.list(x) && !is.matrix(x)) x else list(U = x)
    if (inherits(x, "FLQuant")) { sexl <- lapply(stats::setNames(dimnames(x)$unit, dimnames(x)$unit), function(u) x[, , u, drop = TRUE]) }
    for (s in names(sexl)) {
      m <- as.matrix(sexl[[s]]); if (is.null(dim(m))) next
      mo <- if (identical(inputs$timing[[g]], "continuous") || is.null(inputs$timing[[g]])) 7 else round(inputs$timing[[g]] * 12) + 1
      for (j in seq_len(ncol(m))) if (sum(m[, j]) > 0)
        rows[[length(rows) + 1]] <- c(Year = as.numeric(colnames(m)[j]), Month = mo, Fleet = num[[g]],
                                       Sex = c(U = 0, F = 1, M = 2)[[if (s %in% c("F", "M")) s else "U"]], Nsamps = sum(m[, j]),
                                       stats::setNames(m[, j], rownames(m)))
    }
  }
  ln <- as.data.frame(do.call(rbind, rows), check.names = FALSE)
  out <- c(file.path(dir, "Catches.csv"), file.path(dir, "Lengths.csv"))
  utils::write.csv(ct, out[1], row.names = FALSE); utils::write.csv(ln, out[2], row.names = FALSE)
  if (length(idxn)) {
    ix <- do.call(rbind, lapply(idxn, function(n) {
      x <- inputs$indices[[n]]; g <- inputs$index.sel[[n]] %||% n
      f <- if (g %in% names(num)) num[[g]] else num[[n]]
      t <- inputs$index.time[[n]] %||% 0.5
      data.frame(Year = x$year, Month = round(t * 12) + 1, Fleet = f, Index = x$value,
                 CV = sqrt(exp((x$se %||% 0.2)^2) - 1), Label = n)
    }))
    out <- c(out, file.path(dir, "Index.csv")); utils::write.csv(ix, out[3], row.names = FALSE)
  }
  if (!is.null(inputs$lhpar)) {
    lp <- inputs$lhpar; F_ <- if (!is.null(lp$F)) lp$F else lp; M_ <- lp$M_ %||% if (!is.null(lp$F)) lp$M else NULL
    g <- function(p, k) if (is.null(p[[k]])) "" else format(p[[k]])
    keys <- c(M = "M", Linf = "linf", k = "k", t0 = "t0", CV = "cvl", `L50%` = "L50", `L95%` = "L95", `W-L a` = "a", `W-L b` = "b")
    lh <- data.frame(Parameter = names(keys), Female = vapply(keys, function(k) g(F_, k), ""),
                     Male = vapply(keys, function(k) if (is.list(M_)) g(M_, k) else "", ""), check.names = FALSE)
    if (!is.list(lp$F)) lh$Female[1] <- format(lp$M)    # one sex: M is natural mortality
    out <- c(out, file.path(dir, "Life history file.csv")); utils::write.csv(lh, out[length(out)], row.names = FALSE)
  }
  invisible(out)
}
