#' Autocorrelation of the estimated recruitment deviations
#'
#' The lag-1 autocorrelation (rho) of the recruitment deviations of a fit, computed after the fit from the estimated
#' deviations: the "external" estimator of Johnson et al. (2016), which was nearly unbiased in their simulations with 25
#' or more years of informative deviations, where rho estimated inside a penalised-likelihood model was biased towards
#' +-1. [flacc_fwd()] uses it for autocorrelated recruitment in forecasts.
#'
#' Only informative deviations enter: by default the years where the bias-adjustment fraction b = 1 - SE^2 / sigR^2
#' (Methot and Taylor 2011) is at least `min_b`. Deviations of years with little information (before the first length
#' data of the recruited ages, the last years) are shrunk towards zero and pull rho towards zero.
#' @param fit a `flacc_fit`.
#' @param years years of the deviations (default: the informative years, see `min_b`).
#' @param min_b smallest bias-adjustment fraction of an informative deviation (default 0.2, SE below 0.9 sigR); needs
#'   standard errors of the deviations (`fit$sdrep`), otherwise all estimated deviations are used.
#' @param rdev optional deviations (one per model year) instead of the fit's, e.g. of a parameter draw.
#' @return `flacc_rho`: a list with `rho`, `se` (approximate, sqrt((1 - rho^2) / n)), `n`, `years`, `b` (the
#'   bias-adjustment fractions of all years with deviations) and, if the fit estimates or fixes rho, `rho_model`.
#' @references Johnson KF, Councill E, Thorson JT, Brooks E, Methot RD, Punt AE (2016) Can autocorrelated recruitment be
#'   estimated using integrated assessment models and how does it affect population forecasts? Fish. Res. 183: 222-232.
#'
#'   Methot RD, Taylor IG (2011) Adjusting for bias due to variability of estimated recruitments in fishery assessment
#'   models. Can. J. Fish. Aquat. Sci. 68: 1744-1760.
#' @seealso [flacc_fwd()]; `settings$rho_R`, `settings$est_rho` in [flacc_settings()].
#' @export
flacc_rho <- function(fit, years = NULL, min_b = 0.2, rdev = NULL) {
  fit <- flacc_obj(fit); s <- fit$setup; yrs <- fit$data$years
  ron <- s$rec_on %||% rep(TRUE, length(yrs))
  dv <- as.numeric(rdev %||% fit$obj$env$parList(par = fit$obj$env$last.par.best)$rdev)
  if (length(dv) != length(yrs)) stop("deviations must have one value per model year")
  sg <- as.numeric(fit$report$sigR %||% s$sigR)
  b <- stats::setNames(rep(NA_real_, length(yrs)), yrs)
  se <- flacc_rdev_se(fit)
  if (!is.null(se)) b[ron] <- 1 - se[ron]^2 / sg^2
  if (is.null(years)) {
    use <- ron & (is.na(b) | b >= min_b)
    # a contiguous run: from the first to the last informative year
    if (any(use)) { k <- range(which(use)); use[] <- FALSE; use[k[1]:k[2]] <- TRUE; use <- use & ron }
  } else use <- yrs %in% years & ron
  n <- sum(use)
  rho <- if (n > 3) stats::acf(dv[use], lag.max = 1, plot = FALSE)$acf[2] else 0
  st <- fit$settings
  structure(list(rho = rho, se = sqrt(max(1 - rho^2, 0) / max(n, 1)), n = n, years = yrs[use], b = b[ron],
                 rho_model = if (isTRUE(st$est_rho) || (st$rho_R %||% 0) != 0) as.numeric(fit$report$rhoR %||% st$rho_R) else NULL,
                 est_rho = isTRUE(st$est_rho)),
            class = "flacc_rho")
}

#' @export
print.flacc_rho <- function(x, ...) {
  cat(sprintf("rho of the recruitment deviations: %.3f (approx. SE %.3f; %d years, %s-%s)\n", x$rho, x$se, x$n,
              min(x$years), max(x$years)))
  if (!is.null(x$rho_model))
    cat(sprintf("rho in the model: %.3f (%s)\n", x$rho_model, if (x$est_rho) "estimated" else "fixed"))
  invisible(x)
}

# standard errors of the recruitment deviations (one per model year, NA where none): fixed effects (penalised) from
# cov.fixed, random effects from diag.cov.random
flacc_rdev_se <- function(fit) {
  sd <- fit$sdrep; if (is.null(sd)) return(NULL)
  ny <- length(fit$data$years); out <- rep(NA_real_, ny)
  mp <- fit$obj$env$map$rdev; idx <- if (is.null(mp)) seq_len(ny) else as.integer(mp)
  v <- if ("rdev" %in% names(sd$par.random)) sqrt(sd$diag.cov.random[names(sd$par.random) == "rdev"])
       else if ("rdev" %in% names(sd$par.fixed)) sqrt(diag(sd$cov.fixed)[names(sd$par.fixed) == "rdev"]) else return(NULL)
  ok <- !is.na(idx); out[ok] <- v[idx[ok]]
  out
}
