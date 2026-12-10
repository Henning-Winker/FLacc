#' FLacc settings
#'
#' Names and defaults follow FLicc (`fiticc(settings = )`) for growth groups, length
#' compositions, catch and reference points, and JABBA3 (`jb3_model()`, `jb3_priors()`) for the
#' indices, so the three packages can be set up alike.
#'
#' **Growth groups and lengths (FLicc)**
#' * `ngtg` (13), `maxsd` (3), `CVL` (0.1): growth-type groups, their range in SDs of Linf and
#'   the total CV of length at age. `cv_res`: within-group CV (default `CVL / sqrt(ngtg)`, as FLOSS;
#'   FLicc's GTGs have none, which a model with explicit ages needs for smooth gradients).
#' * `obs_model`: `"mn"` multinomial (default) or `"dm"` Dirichlet-multinomial;
#'   `dm_theta` `"saturating"` (alpha0 = beta) or `"linear"` (alpha0 = theta n), as FLicc.
#' * `lambda.lfd`: weights of the length likelihoods by gear (default 1).
#'
#' **Catch, F and recruitment**
#' * `catch.sd` (0.05): SD of log catch (FLicc).
#' * `sigmaF`: `NULL` (default) = F free in each year and fleet (catch conditioning, as RCM and
#'   JABBA3 `frw = "gaps"`); a number = random walk penalty on log F with that SD (FLicc).
#' * `init`: `"unfished"` or `"F"` (equilibrium at an estimated initial F of the first fleet).
#' * `sigR`: SD of log recruitment deviations (default from `lhpar`).
#'
#' **Indices (JABBA3)**
#' * `obs.error = "additive"`: total SD = sqrt(se^2 + sdi^2), se from the input (`index.var()`).
#' * `sdi.est` (TRUE): estimate the additional SD by variance group (or one logical per group);
#'   `sdi.bound` (1): soft upper bound.
#' * `se.min`: minimum observation SD (NULL = JABBA default: 0.1 without SEs, 0.001 with SEs);
#'   `se.na` (0.3): SE where an index has SEs but a year has none.
#' * `sets.q`, `sets.var`: catchability and variance groups, one entry per index (default one each).
#' * `q`: catchability prior, `NULL` = flat on log q; or a matrix/vector with one row
#'   `c(median, log.sd, on)` per q group.
#' * `lambda`: index likelihood weights (default 1).
#'
#' **Sexes, growth and age-length keys**
#' * `CVL_m`: CV of length at age of males (default `CVL`). `CVL` default: the life history's
#'   `cvl` if given, else 0.1.
#' * `est_growth`: growth parameters to estimate, any of `"linf"`, `"k"`, `"t0"`, `"cvl"`
#'   (default none: growth fixed and length keys precomputed, which is fastest). Estimated by sex
#'   for two sexes; needs informative data (age-length keys, or sexed lengths for male Linf).
#' * `linf.sd`, `k.sd`, `cvl.sd` (log scale), `t0.sd` (years): prior SDs around the input values
#'   for estimated growth parameters (`NULL` = flat), one value or one per sex (FLicc `linf.sd`).
#' * `lambda.alk` (1): weight of the age-length likelihood.
#'
#' **Other**
#' * `spr_ref` (40): SPR reference (%), as FLicc.
#' * `znodes` (12): within-year nodes for the annual selectivity at age (as FLOSS `nsub`).
#'
#' @param ... settings to change.
#' @return a list.
#' @export
flacc_settings <- function(...) {
  d <- list(ngtg = 13, maxsd = 3, CVL = NULL, CVL_m = NULL, cv_res = NULL,
            est_growth = character(0), linf.sd = NULL, k.sd = NULL, t0.sd = NULL, cvl.sd = NULL,
            lambda.alk = 1,
            obs_model = "mn", dm_theta = "saturating", lambda.lfd = NULL,
            catch.sd = 0.05, sigmaF = NULL, init = "unfished", sigR = NULL,
            obs.error = "additive", sdi.est = TRUE, sdi.bound = 1, se.min = NULL, se.na = 0.3,
            sets.q = NULL, sets.var = NULL, q = NULL, lambda = NULL,
            spr_ref = 40, znodes = 12)
  u <- list(...)
  if (length(u) == 1 && is.list(u[[1]]) && is.null(names(u))) u <- u[[1]]
  bad <- setdiff(names(u), names(d))
  if (length(bad)) stop("unknown setting(s): ", paste(bad, collapse = ", "))
  s <- utils::modifyList(d, u)
  s$obs_model <- match.arg(s$obs_model, c("mn", "dm"))
  s$dm_theta <- match.arg(s$dm_theta, c("saturating", "linear"))
  s$init <- match.arg(s$init, c("unfished", "F"))
  if (s$obs.error != "additive") stop("only obs.error = 'additive' is implemented")
  bad <- setdiff(s$est_growth, c("linf", "k", "t0", "cvl"))
  if (length(bad)) stop("est_growth: unknown parameter(s) ", paste(bad, collapse = ", "))
  s
}
