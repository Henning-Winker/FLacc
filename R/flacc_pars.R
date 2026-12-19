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
      gi <- names(d$indices)[s$sets.q == k]; one(paste0("q.", paste(gi, collapse = "+")), k, exp(v[k]), "log", paste(gi, collapse = "+")) })),
    log_sdi = do.call(rbind, lapply(seq_len(n), function(k) {
      gi <- names(d$indices)[s$sets.var == k]; one(paste0("sdi.", paste(gi, collapse = "+")), k, exp(v[k]), "log", paste(gi, collapse = "+")) })),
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
flacc_pars <- function(fit, est_only = FALSE) {
  pl <- fit$par; map <- fit$map; opt <- fit$opt
  rnd <- if (!is.null(fit$obj$env$random)) unique(names(fit$obj$env$par)[fit$obj$env$random]) else
    if (identical(fit$settings$rec_devs, "random")) c("rdev", "rdev_init") else character(0)
  # fits saved before the map was stored: estimated elements from the optimiser's parameter vector
  if (is.null(map)) map <- lapply(stats::setNames(names(pl), names(pl)), function(nm) {
    n <- length(pl[[nm]]); k <- sum(names(opt$par) == nm)
    if (nm %in% rnd) NULL else if (k == 0) factor(rep(NA, n)) else if (k == n) NULL else factor(c(seq_len(k), rep(NA, n - k)))
  })
  core <- c("log_R0", "logit_h", "log_sigR", "Sm", "log_q", "log_dm", "log_linf", "log_k", "t0", "log_cvl", "log_F")
  sdf <- if (!is.null(fit$sdrep)) sqrt(pmax(diag(fit$sdrep$cov.fixed), 0)) else NULL
  gr <- if (!is.null(fit$obj)) tryCatch(as.numeric(fit$obj$gr(opt$par)), error = function(e) rep(NA_real_, length(opt$par))) else rep(NA_real_, length(opt$par))
  out <- list()
  for (nm in names(pl)) {
    v <- as.numeric(pl[[nm]]); n <- length(v)
    m <- map[[nm]]; fi <- if (is.null(m)) seq_len(n) else as.integer(m)
    is_rnd <- nm %in% rnd
    if (!is_rnd && all(is.na(fi)) && !nm %in% core) next            # a module that is off
    if (nm == "log_F" && all(is.na(fi))) next                          # all fleets hybrid: F solved from the catch
    rows <- flacc_par_rows(nm, v, fit)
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
  tb <- tb[, c("name", "block", "gear", "n", "value", "est", "se", "grad", "at_bound", "internal", "internal_value", "lo", "hi", "transform", "i0")]
  if (est_only) tb <- tb[tb$est != "FALSE", ]
  structure(tb, class = c("flacc_pars", "data.frame"))
}

#' @export
print.flacc_pars <- function(x, digits = 4, ...) {
  y <- as.data.frame(unclass(x))[, c("name", "n", "value", "est", "se", "grad", "at_bound")]
  y$value <- signif(y$value, digits); y$se <- signif(y$se, 3); y$grad <- signif(y$grad, 2)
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
  if (natural && r$transform == "log") v <- exp(v)
  yrs <- fit$data$years
  nms <- if (r$internal %in% c("rdev") && r$n == length(yrs)) yrs else
    if (r$internal == "log_F" && r$n == length(yrs)) yrs else
    if (r$internal == "sel_dev") { x <- Filter(function(z) z$di[1] == r$i0, fit$setup$tv)[[1]]; yrs[x$yi] } else seq_len(r$n)
  stats::setNames(v, nms)
}
