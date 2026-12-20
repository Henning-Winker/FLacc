# label of index group k: its q_group / var_group name when several indices share it, else the index names
grp_label <- function(sets, k, gi) if (length(gi) > 1 && !is.null(names(sets))) names(sets)[which(sets == k)[1]] else paste(gi, collapse = "+")

# Parameter table of a fit (settings redesign, step 1): every parameter by name (block.gear.parameter), with its
# value on the natural scale, whether it is estimated, its SE, gradient and bounds. Year-indexed vectors (F,
# recruitment and selectivity deviations) are one block row each; par_values() returns their full vectors.

# names and natural values of one internal parameter vector
flacc_par_rows <- function(nm, v, fit) {
  d <- fit$data; s <- fit$setup; st <- fit$settings
  n <- length(v); yrs <- d$years
  one <- function(name, idx, value, transform, gear = NA_character_)
    data.frame(name = name, gear = gear, i0 = idx[1], n = length(idx), value = value, transform = transform, stringsAsFactors = FALSE)
  rows <- switch(nm,
    log_R0 = one("sr.R0", 1, exp(v), "log"),
    log_sigR = one("sr.sigR", 1, exp(v), "log"),
    atanh_rho = one("sr.rho", 1, tanh(v), "atanh"),
    logit_h = one("sr.h", 1, h_from_logit(v, st$h.bounds %||% c(0.2, 1)), "logit (h bounds)"),
    log_rmult = do.call(rbind, lapply(seq_len(n), function(k) one(paste0("sr.regime.", k), k, exp(v[k]), "log"))),
    rdev = one("rec.dev", seq_len(n), mean(v), "log deviation"),
    rdev_init = one("rec.init", seq_len(n), mean(v), "log deviation"),
    log_Fsp = one("spinup.F", seq_len(n), mean(exp(v)), "log"),
    log_F = { m <- matrix(v, ncol = s$nf); do.call(rbind, lapply(seq_len(s$nf), function(f)
      one(paste0("F.", d$fleets[f]), (f - 1) * nrow(m) + seq_len(nrow(m)), mean(exp(m[, f])), "log", d$fleets[f]))) },
    log_Finit = if (n == 1) one("Finit", 1, exp(v), "log") else {
      fl <- rep(d$fleets, each = n / s$nf); se <- rep_len(seq_len(n / s$nf), n)
      do.call(rbind, lapply(seq_len(n), function(k) one(paste0("Finit.", fl[k], if (n > s$nf) paste0(".s", se[k])), k, exp(v[k]), "log", fl[k]))) },
    Sm = do.call(rbind, lapply(seq_along(d$gears), function(j) {
      g <- d$gears[j]; sf <- d$sel_fun[[j]]; k <- s$sel_start[j] + seq_len(s$sel_n[j]); lab <- sel_par_labels(sf, s$sel_n[j])
      nat <- tryCatch(unlist(sel_unpack(sf, v[k], unname(s$sel_scale[j]))), error = function(e) v[k])
      tr <- if (sel_is_ss3(sf)) "SS3 value" else "packed (log rel. Linf / logit)"
      do.call(rbind, lapply(seq_along(k), function(i) one(paste0("sel.", g, ".", lab[i]), k[i], unname(nat[lab[i]] %||% nat[i]), tr, g)))
    })),
    sel_dev = do.call(rbind, lapply(s$tv, function(x) {
      g <- d$gears[x$j]; lab <- sel_par_labels(d$sel_fun[[x$j]], s$sel_n[x$j])[x$k]
      one(paste0("sel.", g, ".", lab, ".dev"), x$di, mean(v[x$di]), "deviation", g) })),
    log_dm = do.call(rbind, lapply(seq_len(n), function(k) one(paste0("dm.", d$gears[k]), k, exp(v[k]), "log", d$gears[k]))),
    log_q = do.call(rbind, lapply(seq_len(n), function(k) {
      gi <- names(d$indices)[s$sets.q == k]; lb <- grp_label(st$sets.q, k, gi); one(paste0("q.", lb), k, exp(v[k]), "log", paste(gi, collapse = "+")) })),
    log_sdi = do.call(rbind, lapply(seq_len(n), function(k) {
      gi <- names(d$indices)[s$sets.var == k]; lb <- grp_label(st$sets.var, k, gi); one(paste0("sdi.", lb), k, exp(v[k]), "log", paste(gi, collapse = "+")) })),
    log_linf = , log_k = , log_cvl = , log_cvl2 = , log_L1 = {
      lab <- c(log_linf = "linf", log_k = "k", log_cvl = "cv", log_cvl2 = "cv2", log_L1 = "L1")[[nm]]
      sx <- s$sexes %||% "U"
      do.call(rbind, lapply(seq_len(n), function(k) one(paste0("growth.", lab, if (n > 1) paste0(".", sx[k])), k, exp(v[k]), "log"))) },
    t0 = { sx <- s$sexes %||% "U"; do.call(rbind, lapply(seq_len(n), function(k) one(paste0("growth.t0", if (n > 1) paste0(".", sx[k])), k, v[k], "identity"))) },
    do.call(rbind, lapply(seq_len(n), function(k) one(if (n == 1) nm else paste0(nm, "[", k, "]"), k, v[k], "internal"))))
  rows$internal <- nm
  rows
}

#' Parameter table of a FLacc fit
#'
#' One row per named parameter (`block.gear.parameter`, e.g. `sel.OTB.mode`, `q.MEDITS`, `sr.h`), with the value on
#' the natural scale (cm, years, F, h), whether it is estimated (`est`: TRUE, FALSE, `"random"`, or `"partial"` for
#' a block with some elements fixed), its SE on the internal scale, the gradient, the internal bounds and an
#' at-bound flag. Year-indexed vectors (F by fleet, recruitment and selectivity deviations) are one block row each
#' (`n` elements; `value` their mean); [par_values()] returns a block's full vector. Modules that are switched off
#' are not listed.
#' @param fit a `flacc_fit`.
#' @param est_only only the estimated parameters.
#' @return a data frame of class `flacc_pars`.
#' @export
flacc_pars <- function(fit, est_only = FALSE, ...) {
  if (inherits(fit, "flacc_ss3"))                                   # a conversion: with its fixed and start selectivity
    fit <- flacc_pars_build(fit$data, fit$settings, sel_fixed = fit$sel_fixed, sel_init = fit$sel_init, ...)
  else if (inherits(fit, "flacc_data")) fit <- flacc_pars_build(fit, ...)   # before fitting: the table of a data set and settings
  pl <- fit$par; map <- fit$map; opt <- fit$opt
  rnd <- if (!is.null(fit$obj$env$random)) unique(names(fit$obj$env$par)[fit$obj$env$random]) else
    if (identical(fit$settings$rec_devs, "random")) c("rdev", "rdev_init") else character(0)
  # fits saved before the map was stored: estimated elements from the optimiser's parameter vector
  if (is.null(map)) map <- lapply(stats::setNames(names(pl), names(pl)), function(nm) {
    n <- length(pl[[nm]]); k <- sum(names(opt$par) == nm)
    if (nm %in% rnd) NULL else if (k == 0) factor(rep(NA, n)) else if (k == n) NULL else factor(c(seq_len(k), rep(NA, n - k)))
  })
  core <- c("log_R0", "logit_h", "log_sigR", "atanh_rho", "Sm", "log_q", "log_dm", "log_linf", "log_k", "t0", "log_cvl", "log_F")
  sdf <- if (!is.null(fit$sdrep)) sqrt(pmax(diag(fit$sdrep$cov.fixed), 0)) else NULL
  gr <- if (!is.null(fit$obj)) tryCatch(as.numeric(fit$obj$gr(opt$par)), error = function(e) rep(NA_real_, length(opt$par))) else rep(NA_real_, length(opt$par))
  out <- list()
  for (nm in names(pl)) {
    v <- as.numeric(pl[[nm]]); n <- length(v)
    m <- map[[nm]]; fi <- if (is.null(m)) seq_len(n) else as.integer(m)
    is_rnd <- nm %in% rnd
    if (!is_rnd && all(is.na(fi)) && !nm %in% core) next            # a module that is off
    if (nm == "log_F" && all(is.na(fi))) next                          # all fleets hybrid: F solved from the catch
    if (!n) next                                                         # an empty block (e.g. q with no index)
    rows <- flacc_par_rows(nm, v, fit)
    if (is.null(rows) || !nrow(rows)) next
    pos <- which(names(opt$par) == nm)
    for (r in seq_len(nrow(rows))) {
      idx <- rows$i0[r] + seq_len(rows$n[r]) - 1
      f <- fi[idx]
      rows$est[r] <- if (is_rnd) "random" else if (all(is.na(f))) "FALSE" else if (any(is.na(f))) "partial" else "TRUE"
      p1 <- if (!is_rnd && rows$n[r] == 1 && !is.na(f[1]) && length(pos) >= f[1]) pos[f[1]] else NA_integer_
      rows$se[r] <- if (!is.na(p1) && !is.null(sdf)) sdf[p1] else NA_real_
      rows$grad[r] <- if (!is.na(p1)) gr[p1] else NA_real_
      rows$lo[r] <- if (!is.na(p1)) fit$bounds$lo[p1] %||% NA_real_ else NA_real_
      rows$hi[r] <- if (!is.na(p1)) fit$bounds$hi[p1] %||% NA_real_ else NA_real_
      rows$internal_value[r] <- if (rows$n[r] == 1) v[idx] else NA_real_
    }
    out[[nm]] <- rows
  }
  tb <- do.call(rbind, out); rownames(tb) <- tb$name
  tb$block <- flacc_par_block(tb$internal)
  tb$at_bound <- !is.na(tb$lo) & ((abs(tb$internal_value - tb$lo) < 1e-6) | (abs(tb$internal_value - tb$hi) < 1e-6))
  sc <- function(g) { j <- match(g, fit$data$gears); if (is.na(j)) 1 else unname(fit$setup$sel_scale[j]) }
  tb$lower <- vapply(seq_len(nrow(tb)), function(i) par_bound_natural(tb$lo[i], tb$transform[i], sc(tb$gear[i])), 1)
  tb$upper <- vapply(seq_len(nrow(tb)), function(i) par_bound_natural(tb$hi[i], tb$transform[i], sc(tb$gear[i])), 1)
  tb$set <- FALSE; tb$prior <- I(vector("list", nrow(tb)))
  # priors as the model uses them, from the settings, whichever input form set them
  st <- fit$settings; d <- fit$data
  put <- function(nm, p) { k <- match(nm, tb$name); if (!is.na(k)) tb$prior[[k]] <<- p }
  for (g in names(st$sel_prior)) for (p in names(st$sel_prior[[g]])) {
    v <- st$sel_prior[[g]][[p]]
    put(paste0("sel.", g, ".", p), if (inherits(v, "flacc_prior")) v else pr_lnorm(v[1], v[2]))
  }
  if (!is.null(st$q) && length(d$indices)) {
    qm <- matrix(st$q, ncol = 3, byrow = !is.matrix(st$q))
    for (i in seq_len(nrow(qm))) if (qm[i, 3] > 0) put(paste0("q.", names(d$indices)[i]), pr_lnorm(qm[i, 1], qm[i, 2]))
  }
  if (isTRUE(st$est_h) && length(st$h.prior) == 2 && is.finite(st$h.prior[2])) put("sr.h", pr_norm(st$h.prior[1], st$h.prior[2]))
  if (isTRUE(st$est_sigR) && length(st$sigR.prior) == 2 && is.finite(st$sigR.prior[2])) put("sr.sigR", pr_lnorm(st$sigR.prior[1], st$sigR.prior[2]))
  if (isTRUE(st$est_rho) && length(st$rho.prior) == 2 && is.finite(st$rho.prior[2])) put("sr.rho", pr_norm(st$rho.prior[1], st$rho.prior[2]))
  if (!is.null(fit$pars_in$set)) { k <- match(fit$pars_in$name[fit$pars_in$set %in% TRUE], tb$name); tb$set[k[!is.na(k)]] <- TRUE }
  tb <- tb[, c("name", "block", "gear", "n", "value", "est", "lower", "upper", "se", "grad", "at_bound", "set", "prior",
               "internal", "internal_value", "lo", "hi", "transform", "i0")]
  if (est_only) tb <- tb[tb$est != "FALSE", ]
  structure(tb, class = c("flacc_pars", "data.frame"))
}

#' @export
print.flacc_pars <- function(x, digits = 4, ...) {
  y <- as.data.frame(unclass(x)); y <- y[, intersect(c("name", "n", "value", "est", "lower", "upper", "se", "grad", "at_bound"), names(y)), drop = FALSE]
  if (!is.null(y$lower)) y$lower <- signif(y$lower, digits); if (!is.null(y$upper)) y$upper <- signif(y$upper, digits)
  if (!is.null(x$prior)) y$prior <- vapply(x$prior, function(p) if (is.null(p)) "" else
    paste0(p$type, if (is.finite(p$mu)) paste0("(", signif(p$mu, 3), ", ", p$sd, ")") else paste0("(", p$sd, ")")), "")
  if (!is.null(x$set)) y$set <- ifelse(x$set, "*", "")
  if (!is.null(y$value)) y$value <- signif(y$value, digits); if (!is.null(y$se)) y$se <- signif(y$se, 3); if (!is.null(y$grad)) y$grad <- signif(y$grad, 2)
  print(y, row.names = FALSE)
  invisible(x)
}

#' Full vector of a parameter block of a fit
#' @param fit a `flacc_fit`.
#' @param name a row name of [flacc_pars()], e.g. `"rec.dev"`, `"F.OTB"`, `"sel.OTB.mode.dev"`.
#' @param natural `TRUE` (default) on the natural scale (exp of log parameters).
#' @return a named vector (years where the block is by year).
#' @export
par_values <- function(fit, name, natural = TRUE) {
  tb <- flacc_pars(fit); r <- tb[tb$name == name, ]
  if (!nrow(r)) stop("no parameter '", name, "'; see flacc_pars(fit)$name")
  v <- as.numeric(fit$par[[r$internal]])[r$i0 + seq_len(r$n) - 1]
  if (natural && r$n == 1) v <- r$value                    # the table's natural value (selectivity relative to Linf etc.)
  else if (natural && r$transform == "log") v <- exp(v)
  yrs <- fit$data$years
  nms <- if (r$internal %in% c("rdev") && r$n == length(yrs)) yrs else
    if (r$internal == "log_F" && r$n == length(yrs)) yrs else
    if (r$internal == "sel_dev") { x <- Filter(function(z) z$di[1] == r$i0, fit$setup$tv)[[1]]; yrs[x$yi] } else seq_len(r$n)
  stats::setNames(v, nms)
}

# ---- parameter table as input (settings redesign, step 2) -------------------------------------------------------------

# natural-scale value of an internal bound (NA where the transform has no simple inverse)
par_bound_natural <- function(x, transform, scale = 1) {
  if (is.na(x)) return(NA_real_)
  switch(transform, log = exp(x), identity = , "SS3 value" = , internal = x,
         "packed (log rel. Linf / logit)" = exp(x) * scale, NA_real_)
}

# the table before fitting: the model built without fitting, read as a fit
flacc_pars_build <- function(data, settings = list(), ...) {
  b <- fit_flacc(data, settings, ..., build_only = TRUE)
  structure(list(par = b$par, map = b$map, setup = b$setup, data = b$data, settings = b$settings,
                 opt = list(par = b$obj$par), obj = b$obj, sdrep = NULL,
                 bounds = list(lo = stats::setNames(b$lo, names(b$obj$par)), hi = stats::setNames(b$hi, names(b$obj$par)))),
            class = "flacc_fit")
}

#' Change rows of a parameter table
#'
#' Rows are picked by name with `*` as a wildcard within one part of the name (`"sel.*.lsd"`, `"q.*"`) and `(a|b)`
#' for alternatives (`"sel.OTB.(mode|lsd)"`).
#' @param pp a table from [flacc_pars()].
#' @param name the row name(s) or pattern.
#' @param value start value, or the fixed value with `est = FALSE` (natural scale).
#' @param est `TRUE` to estimate, `FALSE` to fix.
#' @param lo,hi bounds on the natural scale.
#' @param prior a prior object ([pr_lnorm()], [pr_norm()], [pr_symbeta()]).
#' @return the table, the changed rows marked (`set`).
#' @export
par_set <- function(pp, name, value = NULL, est = NULL, lo = NULL, hi = NULL, prior = NULL) {
  rx <- paste0("^", gsub("*", "[^.]*", gsub(".", "\\.", name, fixed = TRUE), fixed = TRUE), "$")
  i <- grep(rx, pp$name)
  if (!length(i)) stop("par_set: no parameter matches '", name, "' (see the name column of flacc_pars())")
  if (is.null(pp$set)) pp$set <- FALSE
  if (is.null(pp$prior)) pp$prior <- I(vector("list", nrow(pp)))
  if (is.null(pp$lower)) { pp$lower <- NA_real_; pp$upper <- NA_real_ }
  for (k in i) {
    if (!is.null(value)) { if (pp$n[k] > 1) stop("par_set: '", pp$name[k], "' is a block of ", pp$n[k], " values; fix or free it with est only")
                           pp$value[k] <- value }
    if (!is.null(est)) pp$est[k] <- if (isTRUE(est)) "TRUE" else "FALSE"
    if (!is.null(lo)) pp$lower[k] <- lo
    if (!is.null(hi)) pp$upper[k] <- hi
    if (!is.null(prior)) pp$prior[[k]] <- prior
    pp$set[k] <- TRUE
  }
  pp
}

# translate the changed rows of a parameter table into FLacc's existing inputs: sel_fixed / sel_init (selectivity,
# natural scale), settings switches and priors, start values, fixed elements and bounds of other parameters
flacc_pars_apply <- function(pp, data, settings, sel_fixed = NULL, sel_init = NULL) {
  rows <- pp[!is.null(pp$set) & pp$set %in% TRUE, , drop = FALSE]
  fix <- list(); start <- list(); bounds <- list()
  for (r in seq_len(nrow(rows))) {
    x <- rows[r, ]; nm <- x$name; int <- x$internal; idx <- x$i0 + seq_len(x$n) - 1
    est <- x$est; pr <- if (!is.null(x$prior)) x$prior[[1]] else NULL
    if (int == "Sm") {                                      # selectivity: natural scale, by gear and parameter
      g <- x$gear; p <- sub(paste0("^sel\\.", g, "\\."), "", nm)
      if (est == "FALSE") sel_fixed[[g]][[p]] <- x$value else sel_init[[g]][[p]] <- x$value
      if (!is.na(x$lower) || !is.na(x$upper)) {
        b <- settings$sel_bounds[[g]] %||% structure(list(), natural = TRUE)
        if (!isTRUE(attr(b, "natural")) && length(b)) stop("par_set bounds for ", g, ": sel_bounds already given in the old packed form")
        b[[p]] <- c(if (is.na(x$lower)) -Inf else x$lower, if (is.na(x$upper)) Inf else x$upper); attr(b, "natural") <- TRUE
        settings$sel_bounds[[g]] <- b
      }
      if (!is.null(pr)) {
        if (pr$type == "symbeta") { v <- settings$sel_symbeta[[g]] %||% stats::setNames(numeric(0), character(0)); v[[p]] <- pr$sd; settings$sel_symbeta[[g]] <- v }
        else settings$sel_prior[[g]][[p]] <- c(pr$mu, pr$sd)
      }
      next
    }
    # switches for parameters that settings fix
    if (est == "TRUE") {
      if (int == "logit_h") settings$est_h <- TRUE
      if (int == "log_sigR") settings$est_sigR <- TRUE
      if (int == "atanh_rho") settings$est_rho <- TRUE
      gmap <- c(log_linf = "linf", log_k = "k", t0 = "t0", log_cvl = "cvl", log_L1 = "L1")
      if (int %in% names(gmap)) settings$est_growth <- unique(c(settings$est_growth, gmap[[int]]))
    }
    if (est == "FALSE" && int %in% c("logit_h", "log_sigR")) { if (int == "logit_h") settings$est_h <- FALSE else settings$est_sigR <- FALSE }
    if (est == "FALSE" && int == "atanh_rho") { settings$est_rho <- FALSE; if (!is.na(x$value)) settings$rho_R <- x$value }
    # priors
    if (!is.null(pr)) {
      if (int == "log_q") { q <- settings$q; ng <- max(x$i0, if (is.null(q)) 0 else NROW(matrix(q, ncol = 3, byrow = !is.matrix(q))))
        qm <- matrix(c(1, 1, 0), ng, 3, byrow = TRUE); if (!is.null(q)) { q0 <- matrix(q, ncol = 3, byrow = !is.matrix(q)); qm[seq_len(nrow(q0)), ] <- q0 }
        qm[x$i0, ] <- c(pr$mu, pr$sd, 1); settings$q <- qm }
      else if (int == "logit_h") settings$h.prior <- c(pr$mu, pr$sd)
      else if (int == "log_sigR") settings$sigR.prior <- c(pr$mu, pr$sd)
      else if (int == "atanh_rho") settings$rho.prior <- c(pr$mu, pr$sd)
      else if (int %in% c("log_linf", "log_k", "log_cvl")) settings[[c(log_linf = "linf.sd", log_k = "k.sd", log_cvl = "cvl.sd")[[int]]]] <- pr$sd
      else stop("par_set: priors on '", nm, "' are not available yet")
    }
    # values (start or fixed) on the internal scale
    if (x$n == 1 && !is.na(x$value)) {
      iv <- switch(x$transform, log = log(x$value), atanh = atanh(x$value), "logit (h bounds)" = h_to_logit(x$value, settings$h.bounds %||% c(0.2, 1)), x$value)
      start[[int]] <- rbind(start[[int]], c(idx, iv))
      if (int == "logit_h" && est == "FALSE") settings$h.prior <- c(x$value, settings$h.prior[2] %||% NA)[1:2]
    }
    if (est == "FALSE" && !int %in% c("logit_h", "log_sigR", "atanh_rho")) fix[[int]] <- c(fix[[int]], idx)
    if (!is.na(x$lower) || !is.na(x$upper)) {
      tr <- function(v) if (is.na(v)) NA_real_ else switch(x$transform, log = log(v), atanh = atanh(v), "logit (h bounds)" = h_to_logit(v, settings$h.bounds %||% c(0.2, 1)), v)
      bounds[[length(bounds) + 1]] <- list(internal = int, idx = idx, lo = tr(x$lower), hi = tr(x$upper))
    }
  }
  if (length(bounds)) settings$par_bounds <- c(settings$par_bounds, bounds)
  list(settings = settings, sel_fixed = sel_fixed, sel_init = sel_init, start = start, fix = fix)
}
