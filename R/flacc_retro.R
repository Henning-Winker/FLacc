# Refit-based diagnostics: retrospective peels (with hindcast predictions), jitter and likelihood profiles. Results
# convert to ss3diags2 inputs with flacc2ss3rep() (retro: list of reports for ss3_retro(), ss3_mohn(), ss3_hindcast()).

# data with the observations of the given years removed (catch kept)
flacc_drop_obs <- function(data, years) {
  yy <- which(data$years %in% years)
  if (!length(yy)) return(data)
  for (i in seq_along(data$indices)) data$indices[[i]]$obs[yy] <- NA
  for (j in seq_along(data$comps)) {
    cp <- data$comps[[j]]
    for (k in c("obs", "obsF", "obsM", "obsU")) if (!is.null(cp[[k]])) cp[[k]][yy, ] <- 0
    for (k in c("n", "ess", "ess_s", "ess_u")) if (!is.null(cp[[k]])) cp[[k]][yy] <- 0
    cp$ghost <- seq_along(data$years) %in% yy
    data$comps[[j]] <- cp
  }
  if (length(data$alks)) data$alks <- Filter(function(a) !(a$year %in% years), data$alks)
  if (length(data$caas)) data$caas <- Filter(function(a) !(a$year %in% years), data$caas)
  data
}

#' Retrospective analysis with hindcast predictions
#'
#' Refits the model with the observations of the last `p` years removed for each peel `p`
#' (indices, length and age data; the catch is kept, so the model still predicts the removed
#' observations one or more years ahead, as SS3 ghost data). Recruitment deviations end at the
#' peel's last data year. Each refit starts from the full fit. Convert with
#' `lapply(retro, flacc2ss3rep)` for `ss3diags2::ss3_retro()`, `ss3_mohn()` and `ss3_hindcast()`.
#'
#' @param fit a `flacc_fit`.
#' @param peels years removed (0 = the full fit).
#' @param ... passed to [fit_flacc()] (default: the arguments of the full fit), e.g. `newton = 0` for faster refits.
#' @param se compute standard errors for the peels (not needed for Mohn's rho or hindcasts; the full fit keeps its own).
#' @param cores refit the peels in parallel on this many cores (forked processes; not on Windows).
#' @return a list of `flacc_fit` (class `flacc_retro`), named by the peel's last data year; each has
#'   `peel_years`.
#' @export
flacc_retro <- function(fit, peels = 0:5, ..., se = FALSE, cores = 1) {
  yrs <- fit$data$years; ey <- max(yrs); start <- fit$par %||% fit$obj$env$parList(fit$opt$par)
  out <- flacc_lapply(peels, cores, function(p) {
    if (p == 0) { fit$peel_years <- NULL; return(fit) }
    T <- ey - p; py <- yrs[yrs > T]
    st <- fit$settings; ry <- st$rec_years %||% c(yrs[2], ey); st$rec_years <- c(ry[1], min(ry[2], T))
    a <- utils::modifyList(fit$args[c("sel_fixed", "sel_init", "map", "control", "newton")], list(...))
    f <- tryCatch(do.call(fit_flacc, c(list(data = flacc_drop_obs(fit$data, py), settings = st, start = start, se = se), a)),
                  error = function(e) { warning("peel ", p, ": ", conditionMessage(e)); NULL })
    if (!is.null(f)) { f$peel_years <- py; f$data_obs <- fit$data }  # full data: observed values of the peeled years
    f
  })
  names(out) <- ey - peels
  structure(out, class = c("flacc_retro", "list"))
}

#' Jitter analysis
#'
#' Refits from starting values perturbed on the parameter scale (normal with SD `sd`), to check that
#' the fit is the global minimum (as SS3 jitter).
#' @param fit a `flacc_fit`.
#' @param n number of jittered starts.
#' @param sd SD of the perturbation.
#' @param seed random seed.
#' @param ... passed to [fit_flacc()], e.g. `newton = 0`.
#' @param cores refit in parallel on this many cores (forked processes; not on Windows).
#' @return data frame by run: objective, max gradient, convergence, SSB/SSB0 in the last year,
#'   and the difference in objective to the original fit.
#' @export
flacc_jitter <- function(fit, n = 10, sd = 0.1, seed = 1, ..., cores = 1) {
  set.seed(seed); ny <- length(fit$data$years); pf <- fit$opt$par
  a <- utils::modifyList(fit$args[c("sel_fixed", "sel_init", "map", "control", "newton")], list(...))
  starts <- lapply(seq_len(n), function(i) {
    st <- if (is.function(fit$obj$env$parList)) fit$obj$env$parList(pf + stats::rnorm(length(pf), 0, sd)) else {
      # saved fit without the RTMB object: jitter the parameters that are estimated in full (none of their elements mapped)
      p <- fit$par; nf <- table(names(pf))
      for (k in names(p)) if (k %in% names(nf) && nf[[k]] == length(p[[k]])) p[[k]] <- p[[k]] + stats::rnorm(length(p[[k]]), 0, sd)
      p
    }  # jitter the estimated parameters only
    st
  })
  do.call(rbind, flacc_lapply(seq_len(n), cores, function(i) {
    f <- tryCatch(do.call(fit_flacc, c(list(data = fit$data, settings = fit$settings, start = starts[[i]], se = FALSE), a)), error = function(e) NULL)
    if (is.null(f)) return(data.frame(run = i, nll = NA, maxgrad = NA, conv = NA, dep = NA, dnll = NA))
    data.frame(run = i, nll = f$opt$objective, maxgrad = f$maxgrad, conv = f$opt$convergence,
               dep = f$report$SSB[ny] / f$report$SSB0, dnll = f$opt$objective - fit$opt$objective)
  }))
}

#' Likelihood profile
#'
#' Refits with one quantity fixed at each value: `"R0"` (log R0 fixed), `"h"` (steepness of a
#' Beverton-Holt fit), `"bp"` (hockey-stick breakpoint) or `"sigR"`. Returns the total objective
#' and its components (catch, lengths, ages, indices, recruitment, priors) relative to their
#' minimum, as the SS3 / r4ss profile plots.
#' @param fit a `flacc_fit`.
#' @param what quantity profiled.
#' @param values values (R0 on the natural scale).
#' @param ... passed to [fit_flacc()], e.g. `newton = 0`.
#' @param cores refit in parallel on this many cores (forked processes; not on Windows).
#' @return data frame by value with `nll`, the components and SSB/SSB0 in the last year.
#' @export
flacc_profile <- function(fit, what = c("R0", "h", "bp", "sigR"), values, ..., cores = 1) {
  what <- match.arg(what); ny <- length(fit$data$years); p0 <- fit$par %||% fit$obj$env$parList(fit$opt$par)
  a <- utils::modifyList(fit$args[c("sel_fixed", "sel_init", "control", "newton")], list(...))
  res <- flacc_lapply(values, cores, function(v) {
    st <- fit$settings; dat <- fit$data; start <- p0; map <- fit$args$map %||% list()
    if (what == "R0") { start$log_R0 <- log(v); map$log_R0 <- factor(NA) }
    if (what == "h") { st$est_h <- FALSE; dat$biol$h <- v }
    if (what == "bp") { st$est_h <- FALSE; st$hs.prior <- c(v, NA) }
    if (what == "sigR") { st$est_sigR <- FALSE; st$sigR <- v; start$log_sigR <- log(v) }
    f <- tryCatch(do.call(fit_flacc, c(list(data = dat, settings = st, start = start, map = map, se = FALSE), a)), error = function(e) NULL)
    if (is.null(f)) return(NULL)
    r <- f$report; cmp <- c(catch = sum(r$nll_c), lengths = sum(r$nll_l), alk = sum(r$nll_a), ages = sum(r$nll_aa),
                            index = sum(r$nll_i), recruitment = sum(r$nll_r), priors = sum(r$nll_s) + sum(r$nll_g))
    data.frame(what = what, value = v, nll = f$opt$objective, t(cmp), maxgrad = f$maxgrad, dep = r$SSB[ny] / r$SSB0)
  })
  d <- do.call(rbind, res)
  for (k in c("nll", "catch", "lengths", "alk", "ages", "index", "recruitment", "priors")) d[[paste0("d_", k)]] <- d[[k]] - min(d[[k]])
  d
}

# lapply, or forked parallel::mclapply with cores > 1 (not on Windows) (internal)
flacc_lapply <- function(X, cores, FUN) {
  if (cores > 1 && .Platform$OS.type != "windows")
    parallel::mclapply(X, FUN, mc.cores = cores, mc.preschedule = FALSE) else lapply(X, FUN)
}
