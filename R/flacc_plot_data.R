# Observed data as FLR objects, in the structure of the ss3diags2 extractors (ss3_catch(), ss3_indices(),
# ss3_lencomp()), so that the ss3diags2 plots draw FLacc data and fits in the same style as SS3.

flacc_data_of <- function(x) {
  if (!is.null(x$data) && !is.null(x$data$comps)) return(x$data)
  if (!is.null(x$comps)) return(x)
  stop("x must be a flacc_fit or FLacc data (a list with comps)")
}

#' Observed data as FLR objects (as the ss3diags2 extractors)
#'
#' Converts FLacc data (or the data of a fit) to the FLR objects that the ss3diags2 extractors return
#' for an SS3 report, so that `ss3plot_data()`, `ss3plot_comps()`, `ss3plot_ridges()`,
#' `ss3plot_sexratio()`, `ss3plot_indices()` and `ss3plot_catch()` can be used before a model is
#' fitted. For a fit, `ss3_lencomp(flacc2ss3rep(fit))` etc. give the same objects plus the expected values.
#' @param x A `flacc_fit` or FLacc data.
#' @return A list: `catch` (FLQuants, t, by fleet), `indices` (FLIndices; `index.var` = SE of the log
#'   index; `startf`/`endf` = sampling time) and `lencomp` (FLQuants of numbers at length, by gear;
#'   unit "F"/"M" for sexed gears, else "unique"; length bins by their lower bound).
#' @export
flacc_obs_flr <- function(x) {
  if (!requireNamespace("FLCore", quietly = TRUE)) stop("flacc_obs_flr() needs FLCore")
  d <- flacc_data_of(x); yrs <- d$years; LB <- d$LB[seq_along(d$Lmid)]
  catch <- FLCore::FLQuants(stats::setNames(lapply(seq_along(d$fleets), function(f)
    FLCore::FLQuant(d$C[, f], dimnames = list(age = "all", year = yrs), units = "t")), d$fleets))
  ind <- lapply(d$indices, function(ix) {
    ok <- which(!is.na(ix$obs)); yy <- yrs[min(ok):max(ok)]; j <- match(yy, yrs)
    fi <- FLCore::FLIndex(index = FLCore::FLQuant(ix$obs[j], dimnames = list(age = "all", year = yy)),
                          index.var = FLCore::FLQuant(ix$se[j], dimnames = list(age = "all", year = yy)))
    fi@range[c("startf", "endf")] <- ix$tau %||% 0.5
    fi
  })
  indices <- FLCore::FLIndices(stats::setNames(ind, vapply(d$indices, `[[`, "", "name")))
  gl <- names(d$comps)[vapply(d$comps, function(cp) sum(cp$obs) > 0, TRUE)]     # gears with length data
  len <- lapply(gl, function(g) {
    cp <- d$comps[[g]]; yy <- which(rowSums(cp$obs) > 0)
    sexed <- isTRUE(cp$sexed); un <- if (sexed) c("F", "M") else "unique"
    arr <- array(0, c(length(LB), length(yy), length(un), 1, 1, 1),
                 dimnames = list(len = LB, year = yrs[yy], unit = un, season = "all", area = "unique", iter = "1"))
    if (sexed) {
      tot <- rowSums(cp$obsF[yy, , drop = FALSE] + cp$obsM[yy, , drop = FALSE])
      arr[, , "F", 1, 1, 1] <- t(cp$obsF[yy, , drop = FALSE] * cp$n[yy] / tot)
      arr[, , "M", 1, 1, 1] <- t(cp$obsM[yy, , drop = FALSE] * cp$n[yy] / tot)
    } else arr[, , 1, 1, 1, 1] <- t(cp$obs[yy, , drop = FALSE])
    FLCore::FLQuant(arr, units = "numbers")
  })
  # marginal age compositions (counts scaled to the input sample size), by gear: age (read-age bins) x year, unit by sex code
  ab <- d$age_bins %||% d$biol$ages
  ga <- unique(vapply(d$caas, `[[`, "", "gear"))
  agec <- lapply(ga, function(g) {
    cs <- Filter(function(x) x$gear == g && !isTRUE(x$ghost), d$caas); yy <- sort(unique(vapply(cs, `[[`, 0, "year")))
    un <- intersect(c("U", "F", "M"), unique(unlist(lapply(cs, function(x) colnames(x$obs)[colSums(x$obs) > 0]))))
    arr <- array(0, c(length(ab), length(yy), length(un), 1, 1, 1),
                 dimnames = list(age = ab, year = yy, unit = if (identical(un, "U")) "unique" else un, season = "all", area = "unique", iter = "1"))
    for (x in cs) for (k in seq_along(un)) { o <- x$obs[, un[k]]; if (sum(o) > 0) arr[, match(x$year, yy), k, 1, 1, 1] <- o / sum(x$obs) * x$ess }
    FLCore::FLQuant(arr, units = "numbers")
  })
  list(catch = catch, indices = indices, lencomp = FLCore::FLQuants(stats::setNames(len, gl)),
       agecomp = FLCore::FLQuants(stats::setNames(agec, ga)))
}

# observed (and, for a fit, expected) FLR objects for the ss3diags2 plots (internal)
flacc_ss3d <- function(x) {
  if (!requireNamespace("ss3diags2", quietly = TRUE)) stop("this plot needs ss3diags2 (github.com/Henning-Winker/ss3diags2)")
  if (inherits(x, "flacc_fit") || !is.null(x$report)) {
    rp <- flacc2ss3rep(x)
    list(catch = ss3diags2::ss3_catch(rp), indices = ss3diags2::ss3_indices(rp), lencomp = ss3diags2::ss3_lencomp(rp),
         indices_exp = ss3diags2::ss3_indices(rp, what = "exp"), lencomp_exp = ss3diags2::ss3_lencomp(rp, what = "exp"))
  } else flacc_obs_flr(x)
}

#' Plots of the observed data with ss3diags2
#'
#' Thin wrappers that draw FLacc data or fits with the ss3diags2 plots, so FLacc and SS3 output look
#' the same. A fit adds the expected values where the plot takes them.
#' * `plot_data_flacc()`: data overview (`ss3plot_data()`);
#' * `plot_comps_flacc()`: length compositions (`ss3plot_comps()`);
#' * `plot_ridges_flacc()`: ridges with cohort tracks (`ss3plot_ridges()`; growth from the fit's females
#'   unless `lhpar` is given);
#' * `plot_sexratio_ss3d_flacc()`: sex ratio at length or by year (`ss3plot_sexratio()`);
#' * `plot_indices_flacc()`: indices with intervals (`ss3plot_indices()`).
#' @param x A `flacc_fit` or FLacc data.
#' @param ... passed to the ss3diags2 function.
#' @param lhpar `FLPar(linf, k, t0)` for cohort tracks (`plot_ridges_flacc()`).
#' @param type `"len"` or `"year"` (`plot_sexratio_ss3d_flacc()`).
#' @param smooth_df degrees of freedom of a smoothing spline through the observed proportion female, weighted by
#'   numbers (dashed line; `NULL`: none) (`plot_sexratio_ss3d_flacc()`).
#' @param obs_cells expected sex ratio summed only over the year and length cells with sexed observations, so it
#'   is comparable with the observed (`plot_sexratio_ss3d_flacc()`).
#' @param min_n_exp no expected sex ratio at lengths (or in years) with fewer sexed fish observed, pooled over years
#'   (or lengths) (`plot_sexratio_ss3d_flacc()`; with `obs_cells`).
#' @return A ggplot.
#' @name plot_data_flacc
#' @export
plot_data_flacc <- function(x, ...) {
  o <- flacc_ss3d(x); ss3diags2::ss3plot_data(catch = o$catch, indices = o$indices, lencomp = o$lencomp, ...)
}

#' @rdname plot_data_flacc
#' @export
plot_comps_flacc <- function(x, ...) {
  o <- flacc_ss3d(x); ss3diags2::ss3plot_comps(o$lencomp, ...)
}

#' @rdname plot_data_flacc
#' @export
plot_ridges_flacc <- function(x, lhpar = NULL, ...) {
  o <- flacc_ss3d(x)
  if (is.null(lhpar) && !is.null(x$report$linf) && requireNamespace("FLCore", quietly = TRUE))
    lhpar <- FLCore::FLPar(linf = x$report$linf[1], k = x$report$k[1], t0 = x$report$t0[1])
  a <- list(...); if (!is.null(o$lencomp_exp) && is.null(a$fit)) { a$fit <- o$lencomp_exp; a$type <- a$type %||% "both" }
  do.call(ss3diags2::ss3plot_ridges, c(list(o$lencomp, lhpar = lhpar), a))
}

#' @rdname plot_data_flacc
#' @export
plot_sexratio_ss3d_flacc <- function(x, type = c("len", "year"), smooth_df = NULL, obs_cells = TRUE, min_n_exp = 1, ...) {
  type <- match.arg(type); o <- flacc_ss3d(x); ex <- o$lencomp_exp
  sexed <- names(o$lencomp)[vapply(o$lencomp, function(q) all(c("F", "M") %in% dimnames(q)$unit), TRUE)]
  if (!is.null(ex) && obs_cells) for (g in intersect(sexed, names(ex))) {   # expected only where sexed fish were observed
    ob <- o$lencomp[[g]]@.Data; tot <- ob[, , "F", 1, 1, 1] + ob[, , "M", 1, 1, 1]   # length x year
    tot <- matrix(tot, nrow = dim(ob)[1], dimnames = dimnames(ob)[1:2])
    eq <- ex[[g]]; dn <- dimnames(eq)
    ri <- match(dn[[1]], rownames(tot)); ci <- match(dn[[2]], colnames(tot))
    keep <- outer(ri, ci, function(r, k) !is.na(r) & !is.na(k)); keep[keep] <- tot[cbind(ri[row(keep)[keep]], ci[col(keep)[keep]])] > 0
    keep[is.na(keep)] <- FALSE
    if (!is.null(min_n_exp) && min_n_exp > 0) {   # no expected value where (pooled) fewer than min_n_exp sexed fish were seen
      tk <- tot[cbind(ifelse(is.na(ri[row(keep)]), 1, ri[row(keep)]), ifelse(is.na(ci[col(keep)]), 1, ci[col(keep)]))] * keep
      tk <- matrix(tk, nrow(keep))
      if (type == "len") keep[rowSums(tk) < min_n_exp, ] <- FALSE else keep[, colSums(tk) < min_n_exp] <- FALSE
    }
    for (u in intersect(c("F", "M"), dn[[3]])) for (s in seq_len(dim(eq)[4])) for (a in seq_len(dim(eq)[5])) for (i in seq_len(dim(eq)[6])) {
      m <- eq@.Data[, , u, s, a, i]; m[!keep] <- NA; eq@.Data[, , u, s, a, i] <- m }
    ex[[g]] <- eq
  }
  p <- ss3diags2::ss3plot_sexratio(o$lencomp, fit = ex, type = type, ...)
  if (!is.null(smooth_df) && length(sexed)) {   # trend in the observed proportions: weighted smoothing spline
    by <- if (type == "len") "len" else "year"
    sm <- do.call(rbind, lapply(sexed, function(g) {
      ob <- o$lencomp[[g]]@.Data; k <- if (by == "len") 1 else 2
      sF <- apply(ob[, , "F", , , , drop = FALSE], k, sum, na.rm = TRUE); sM <- apply(ob[, , "M", , , , drop = FALSE], k, sum, na.rm = TRUE)
      w <- data.frame(v = as.numeric(dimnames(ob)[[k]]), F = sF, n = sF + sM); w <- w[w$n > 0, ]; w <- w[order(w$v), ]
      if (nrow(w) < 4) return(NULL)
      ss <- stats::smooth.spline(w$v, w$F / w$n, w = w$n / mean(w$n), df = min(smooth_df, nrow(w) - 1))
      xs <- seq(min(w$v), max(w$v), length.out = 200)
      data.frame(name = g, x = xs, y = pmin(pmax(stats::predict(ss, xs)$y, 0), 1))
    }))
    if (!is.null(sm)) p <- p + ggplot2::geom_line(data = sm, ggplot2::aes(x, y), inherit.aes = FALSE, colour = "grey15",
                                                  linetype = 2, linewidth = 0.6)
  }
  p
}

#' Compare stock trajectories of several models
#'
#' Draws SSB, F, recruitment and catch of FLacc fits and SS3 runs on one plot with
#' `ss3diags2::ss3plot_trj()` (r4ss colours, confidence intervals, reference points). Each element
#' is turned into an `FLStock` with `ss3diags2::ss3stk()`: an FLacc fit through [flacc2ss3rep()],
#' an SS3 report (`r4ss::SS_output()` list, or an `.rds` of one) as it is.
#' @param x named list of `flacc_fit`, SS3-style reports (lists with `derived_quants`), lists with an
#'   element `rep` (as saved by retro runs), paths of `.rds` files holding any of these, or `FLStock`.
#' @param type quantities, as `ss3plot_trj()`: `"SSB"`, `"F"`, `"Rec"`, `"Catch"`, `"B/Btgt"`, `"F/Ftgt"`.
#' @param colours colours by model (default: r4ss colours).
#' @param stk arguments passed to `ss3stk()`.
#' @param ... passed to `ss3plot_trj()`.
#' @return A ggplot.
#' @export
plot_compare_flacc <- function(x, type = c("B/Btgt", "F/Ftgt", "Rec", "Catch"), colours = NULL, stk = list(), ...) {
  if (!requireNamespace("ss3diags2", quietly = TRUE)) stop("this plot needs ss3diags2 (github.com/Henning-Winker/ss3diags2)")
  if (is.null(names(x)) || any(names(x) == "")) stop("x must be a named list")
  one <- function(m) {
    if (is.character(m)) m <- readRDS(m)
    if (methods::is(m, "FLStock")) return(m)
    if (inherits(m, "flacc_fit") || (!is.null(m$report) && !is.null(m$data))) m <- flacc2ss3rep(m)
    else if (is.null(m$derived_quants) && !is.null(m$rep)) m <- m$rep
    if (is.null(m$derived_quants)) stop("cannot read a stock from an element of x")
    do.call(ss3diags2::ss3stk, c(list(m), stk))
  }
  stks <- lapply(x, one)
  ss3diags2::ss3plot_trj(stks, type = type, colours = colours, ...)
}

#' @rdname plot_data_flacc
#' @export
plot_indices_flacc <- function(x, ...) {
  o <- flacc_ss3d(x); ss3diags2::ss3plot_indices(o$indices, fit = o$indices_exp, ...)
}

#' One-page summary of an FLacc fit (ss3diags2 `ss3plot()`)
#'
#' The ss3diags2 summary panel for an FLacc fit, as for SS3: SSB with indices scaled to SSB, F,
#' catch, B/Btgt, F/Ftgt, Kobe (MVLN draws), stock-recruitment, recruitment deviations and the
#' surplus-production phase plot. The fit goes through [flacc2ss3rep()]; an SS3-style report
#' (`r4ss::SS_output()` list or [flacc2ss3rep()] output) is used as it is.
#' @param x a `flacc_fit`, or an SS3-style report.
#' @param ... passed to `ss3diags2::ss3plot()` (e.g. `iters`, `indices`, `legend`).
#' @return a patchwork of ggplots.
#' @export
flaccplot <- function(x, ...) {
  if (!requireNamespace("ss3diags2", quietly = TRUE)) stop("flaccplot() needs ss3diags2 (github.com/Henning-Winker/ss3diags2)")
  rp <- if (inherits(x, "flacc_fit") || (!is.null(x$report) && !is.null(x$data))) flacc2ss3rep(x) else x
  ss3diags2::ss3plot(rp, ...)
}
