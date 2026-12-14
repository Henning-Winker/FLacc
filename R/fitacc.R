#' Fit FLacc with FLicc-style inputs
#'
#' The FLicc front end for FLacc: same argument names and order as `FLicc::fiticc()`, so a FLicc
#' set-up runs in FLacc by changing the function name and adding the catch (and indices, if any).
#' `lfd` and `stklen` are the objects passed to `fiticc()`: length frequencies as `FLQuants` by gear
#' (len x year, sexes in `unit` "F"/"M"/"U"), and the `FLStockLen` from `FLicc::stocklen()` (or the
#' `list(F, M)` from `FLicc::stocklen_sex()`) holding the life history in its `lhpar` attribute.
#' Indices are `FLIndices` as in JABBA3 (`index.var()` = SD of the log index).
#'
#' FLicc settings with the same meaning are taken as they are: `ngtg`, `maxsd`, `CVL`, `obs_model`
#' (`"mn"` or `"dm"`), `dm_theta`, `catch.sd`, `linf.sd`. FLicc-only settings (`GL`, `pop_model`,
#' `Mpow`, `Mk.sd`, `CVL.sd`, priors on t0/Linf) are dropped with a message.
#'
#' @param lfd length frequencies (`FLQuants`), as for `fiticc()`.
#' @param stklen life history: FLicc `FLStockLen` (or `stocklen_sex()` list), or an FLicc `lhpar` `FLPar`.
#' @param sel_fun named character: selectivity function of each gear (FLicc functions).
#' @param catch catch by fleet (`FLQuants`, or named list of named numeric vectors by year).
#' @param indices optional `FLIndices`.
#' @param settings list of FLacc settings ([flacc_settings()]); FLicc names accepted.
#' @param years model years (default: the catch years).
#' @param alk optional age-length samples (FLicc `alk_flicc()` format).
#' @param lhpar optional parameters added to or replacing those in `stklen` (e.g. `list(t0 = -0.5, s = 0.75,
#'   sigR = 0.5)`; by sex as `list(F = , M = )`), since FLicc `stocklen()` keeps no t0, sigR or CVL and sets s = 0.7.
#' @param sel_fixed fixed selectivity parameters by gear (FLicc format).
#' @param start,map,control,newton,se passed to [fit_flacc()].
#' @param ... further arguments to [flacc_data()] (e.g. `timing`, `surveys`, `index.sel`,
#'   `index.time`, `ess`, `caa`).
#' @return a `flacc_fit`.
#' @export
fitacc <- function(lfd, stklen, sel_fun, catch, indices = NULL, settings = list(), years = NULL, alk = NULL, lhpar = NULL,
                   sel_fixed = NULL, start = NULL, map = NULL, control = list(iter.max = 20000, eval.max = 40000),
                   newton = 1, se = TRUE, ...) {
  flicc_only <- c("GL", "pop_model", "Mpow", "Mk.sd", "CVL.sd", "t0.prior", "linf.prior", "refit_GL")
  drop <- intersect(names(settings), flicc_only)
  if (length(drop)) message("fitacc: FLicc-only settings not used: ", paste(drop, collapse = ", "))
  settings <- settings[setdiff(names(settings), flicc_only)]
  settings <- settings[!vapply(settings, is.null, TRUE)]
  dat <- flacc_data(catch = catch, lfd = lfd, indices = indices, stklen = stklen, lhpar = lhpar, sel_fun = sel_fun,
                    years = years, alk = alk, ...)
  fit_flacc(dat, settings = settings, sel_fixed = sel_fixed, start = start, map = map, control = control,
            newton = newton, se = se)
}
