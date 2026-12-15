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
  len <- lapply(names(d$comps), function(g) {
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
  list(catch = catch, indices = indices, lencomp = FLCore::FLQuants(stats::setNames(len, names(d$comps))))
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
plot_sexratio_ss3d_flacc <- function(x, ...) {
  o <- flacc_ss3d(x); ss3diags2::ss3plot_sexratio(o$lencomp, fit = o$lencomp_exp, ...)
}

#' @rdname plot_data_flacc
#' @export
plot_indices_flacc <- function(x, ...) {
  o <- flacc_ss3d(x); ss3diags2::ss3plot_indices(o$indices, fit = o$indices_exp, ...)
}
