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
  if (!is.null(data$discards)) data$discards <- data$discards[!(data$discards$year %in% years), , drop = FALSE]
  # age compositions of the peeled years: kept as ghost data (predicted, not fitted), for hindcasts of mean age
  if (length(data$caas)) data$caas <- lapply(data$caas, function(a) { if (a$year %in% years) a$ghost <- TRUE; a })
  data
}


#' Fit with growth fixed at its estimates
#'
#' Returns a copy of `fit` whose von Bertalanffy parameters (Linf, k, t0 by sex) are set to their estimates and no
#' longer estimated, so that refits (retrospective peels, profiles) do not rebuild growth inside the likelihood. Each
#' evaluation is about twice as fast; growth estimates rarely change between peels.
#' @param fit a `flacc_fit`.
#' @return the modified `flacc_fit` (attribute `frozen_growth`).
#' @export
flacc_freeze_growth <- function(fit) {
  if (!length(fit$settings$est_growth)) return(fit)
  r <- fit$report; b <- fit$data$biol
  if (!is.null(b$bs)) { for (i in seq_along(b$bs)) { b$bs[[i]]$linf <- r$linf[i]; b$bs[[i]]$k <- r$k[i]; b$bs[[i]]$t0 <- r$t0[i] } }
  else { b$linf <- r$linf[1]; b$k <- r$k[1]; b$t0 <- r$t0[1] }
  fit$data$biol <- b
  fit$settings$est_growth <- setdiff(fit$settings$est_growth, c("linf", "k", "t0", "L1"))
  fit$settings[c("sex_offset", "growth_param")] <- list(FALSE, "t0")
  if (!is.null(fit$args$map)) fit$args$map <- fit$args$map[setdiff(names(fit$args$map), c("log_linf", "log_k", "t0", "log_L1"))]
  if (!is.null(fit$par)) { fit$par$log_linf <- log(r$linf); fit$par$log_k <- log(r$k); fit$par$t0 <- r$t0 }
  attr(fit, "frozen_growth") <- TRUE
  fit
}

# fitting arguments for fast refits: stop the quasi-Newton search early and finish with Newton steps (internal)
flacc_fast_args <- function(a, fast) {
  if (!isTRUE(fast)) return(a)
  a$control <- utils::modifyList(a$control %||% list(iter.max = 20000, eval.max = 40000), list(rel.tol = 1e-4))
  a$newton <- 2
  a
}

# fit_flacc with the fast stage first; if the largest gradient is still above gtol, finish with the normal settings
# from the fast estimates (internal)
flacc_fit_fast <- function(args, fast = FALSE, gtol = 0.1) {
  # refits of fits made before F_method existed keep F as parameters (same parameters as the full fit)
  if (!is.null(args$settings) && is.null(args$settings$F_method)) args$settings$F_method <- "parameter"
  if (!isTRUE(fast)) return(do.call(fit_flacc, args))
  f <- tryCatch(do.call(fit_flacc, flacc_fast_args(args, TRUE)), error = function(e) NULL)
  g <- if (is.null(f)) Inf else f$maxgrad_free %||% f$maxgrad
  if (is.finite(g) && g <= gtol) return(f)
  if (!is.null(f)) args$start <- f$par
  do.call(fit_flacc, args)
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
#' @param parallel refit in parallel with `foreach` and `%dofuture%` (packages future, doFuture, foreach) under the
#'   current `future::plan()`, e.g. `future::plan(future::multisession, workers = 4)`; works on every OS. Overrides `cores`.
#' @param fast faster refits: the quasi-Newton search stops at relative tolerance 1e-4 and 2 Newton steps finish it;
#'   if the largest gradient is still above 0.1, the normal settings finish from there (same optimum).
#' @param freeze_growth fix growth at the full fit's estimates in the peels ([flacc_freeze_growth()]; default with `fast`).
#' @return a list of `flacc_fit` (class `flacc_retro`), named by the peel's last data year; each has
#'   `peel_years`.
#' @export
flacc_retro <- function(fit, peels = 0:5, ..., se = FALSE, cores = 1, parallel = FALSE, fast = FALSE, freeze_growth = fast) {
  yrs <- fit$data$years; ey <- max(yrs)
  fp <- if (isTRUE(freeze_growth)) flacc_freeze_growth(fit) else fit     # model for the peels
  start <- fp$par %||% fp$obj$env$parList(fp$opt$par)
  obs <- fit$data
  out <- flacc_lapply(peels, cores, parallel = parallel, FUN = function(p) {
    if (p == 0) return(NULL)                         # the fit itself, added below (keeps its RTMB object)
    T <- ey - p; py <- yrs[yrs > T]
    st <- fp$settings; ry <- st$rec_years %||% c(yrs[2], ey); st$rec_years <- c(ry[1], min(ry[2], T))
    st$Finit_phase <- FALSE                          # peels start from the full fit: no first phase for the initial F
    a <- utils::modifyList(fp$args[c("sel_fixed", "sel_init", "map", "control", "newton")], list(...))
    f <- tryCatch(flacc_fit_fast(c(list(data = flacc_drop_obs(fp$data, py), settings = st, start = start, se = se), a), fast),
                  error = function(e) { warning("peel ", p, ": ", conditionMessage(e)); NULL })
    if (!is.null(f)) { f$peel_years <- py; f$data_obs <- obs }  # full data: observed values of the peeled years
    f
  })
  if (any(peels == 0)) { f0 <- fit; f0$peel_years <- NULL; out[[which(peels == 0)]] <- f0 }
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
#' @param parallel refit in parallel with `foreach` and `%dofuture%` (packages future, doFuture, foreach) under the
#'   current `future::plan()`, e.g. `future::plan(future::multisession, workers = 4)`; works on every OS. Overrides `cores`.
#' @param fast faster refits (relative tolerance 1e-4 and 2 Newton steps, finished normally if not converged), as in [flacc_retro()].
#' @param min_gain a run whose objective is lower than the fit's by more than this is reported, and its estimates kept.
#' @return data frame by run: objective, max gradient, convergence, SSB/SSB0 in the last year,
#'   and the difference in objective to the original fit. If a run found a lower objective (by more than `min_gain`),
#'   attribute `"best"` holds its estimates, to refit from with `update_flacc(fit, start = attr(jt, "best"))`.
#' @export
flacc_jitter <- function(fit, n = 10, sd = 0.1, seed = 1, ..., cores = 1, parallel = FALSE, fast = FALSE, min_gain = 0.01) {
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
  rr <- flacc_lapply(seq_len(n), cores, parallel = parallel, FUN = function(i) {
    f <- tryCatch(flacc_fit_fast(c(list(data = fit$data, settings = fit$settings, start = starts[[i]], se = FALSE), a), fast), error = function(e) NULL)
    if (is.null(f)) return(list(tab = data.frame(run = i, nll = NA, maxgrad = NA, conv = NA, dep = NA, dnll = NA), par = NULL))
    list(tab = data.frame(run = i, nll = f$opt$objective, maxgrad = f$maxgrad_free %||% f$maxgrad, conv = f$opt$convergence,
                          dep = f$report$SSB[ny] / f$report$SSB0, dnll = f$opt$objective - fit$opt$objective), par = f$par)
  })
  out <- do.call(rbind, lapply(rr, `[[`, "tab"))
  # a better optimum: its estimates, to refit from (update_flacc(fit, start = attr(jt, "best")))
  ib <- which.min(out$nll)
  if (length(ib) && isTRUE(out$dnll[ib] < -min_gain)) {
    attr(out, "best") <- rr[[ib]]$par
    message("flacc_jitter: run ", ib, " is ", signif(-out$dnll[ib], 3), " below the fit; refit with update_flacc(fit, start = attr(<jitter>, \"best\"))")
  }
  out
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
#' @param parallel refit in parallel with `foreach` and `%dofuture%` (packages future, doFuture, foreach) under the
#'   current `future::plan()`, e.g. `future::plan(future::multisession, workers = 4)`; works on every OS. Overrides `cores`.
#' @param fast faster refits (relative tolerance 1e-4 and 2 Newton steps, finished normally if not converged), as in [flacc_retro()].
#' @param chain run the values outward from the estimate in two chains, each starting from its neighbour's fit
#'   (continuation: fewer iterations, and fits far from the estimate converge); at most 2 cores are used.
#' @return data frame by value with `nll`, the components and SSB/SSB0 in the last year.
#' @export
flacc_profile <- function(fit, what = c("R0", "h", "bp", "sigR"), values, ..., cores = 1, parallel = FALSE, fast = FALSE, chain = TRUE) {
  what <- match.arg(what); ny <- length(fit$data$years); p0 <- fit$par %||% fit$obj$env$parList(fit$opt$par)
  a <- utils::modifyList(fit$args[c("sel_fixed", "sel_init", "control", "newton")], list(...))
  one <- function(v, p0) {
    st <- fit$settings; dat <- fit$data; start <- p0; map <- fit$args$map %||% list(); st$Finit_phase <- FALSE
    if (what == "R0") { start$log_R0 <- log(v); map$log_R0 <- factor(NA) }
    if (what == "h") { st$est_h <- FALSE; dat$biol$h <- v }
    if (what == "bp") { st$est_h <- FALSE; st$hs.prior <- c(v, NA) }
    if (what == "sigR") { st$est_sigR <- FALSE; st$sigR <- v; start$log_sigR <- log(v) }
    f <- tryCatch(flacc_fit_fast(c(list(data = dat, settings = st, start = start, map = map, se = FALSE), a), fast), error = function(e) NULL)
    if (is.null(f)) return(list(row = NULL, par = p0))
    r <- f$report; cmp <- c(catch = sum(r$nll_c), lengths = sum(r$nll_l), alk = sum(r$nll_a), ages = sum(r$nll_aa),
                            index = sum(r$nll_i), recruitment = sum(r$nll_r), priors = sum(r$nll_s) + sum(r$nll_g))
    list(row = data.frame(what = what, value = v, nll = f$opt$objective, t(cmp), maxgrad = f$maxgrad_free %||% f$maxgrad, dep = r$SSB[ny] / r$SSB0), par = f$par)
  }
  if (isTRUE(chain)) {
    # two chains outward from the estimate; each value starts from its neighbour's fit (continuation)
    est <- switch(what, R0 = fit$report$R0, h = fit$report$h, bp = fit$report$bp, sigR = fit$report$sigR %||% fit$settings$sigR)
    lo <- sort(values[values <= est], decreasing = TRUE); hi <- sort(values[values > est])
    res <- flacc_lapply(Filter(length, list(lo, hi)), min(cores, 2), parallel = parallel, FUN = function(vv) {
      p <- p0; rows <- list(); for (v in vv) { o <- one(v, p); rows[[length(rows) + 1]] <- o$row; p <- o$par }; do.call(rbind, rows) })
  } else res <- flacc_lapply(values, cores, parallel = parallel, FUN = function(v) one(v, p0)$row)
  d <- do.call(rbind, res); d <- d[order(d$value), ]; rownames(d) <- NULL
  for (k in c("nll", "catch", "lengths", "alk", "ages", "index", "recruitment", "priors")) d[[paste0("d_", k)]] <- d[[k]] - min(d[[k]])
  d
}

# lapply over X (internal): with parallel = TRUE, foreach %dofuture% under the user's future::plan() (any OS); otherwise
# forked parallel::mclapply with cores > 1 (not on Windows), or sequential
flacc_lapply <- function(X, cores, FUN, parallel = FALSE) {
  if (isTRUE(parallel)) {
    flacc_need_future()
    `%dofuture%` <- doFuture::`%dofuture%`
    return(foreach::foreach(x = X, .options.future = list(seed = TRUE)) %dofuture% FUN(x))
  }
  if (cores > 1 && .Platform$OS.type != "windows")
    parallel::mclapply(X, FUN, mc.cores = cores, mc.preschedule = FALSE) else lapply(X, FUN)
}

flacc_need_future <- function() {
  miss <- c("future", "doFuture", "foreach")[!vapply(c("future", "doFuture", "foreach"), requireNamespace, TRUE, quietly = TRUE)]
  if (length(miss)) stop("parallel = TRUE needs the packages ", paste(miss, collapse = ", "), call. = FALSE)
}
