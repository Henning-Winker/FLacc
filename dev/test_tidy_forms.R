# The tidy (name-based, natural-scale) forms give the same objective as the old forms: each saved fit's settings are
# rewritten into the new forms (sel_tv -> tv_rw by name, sel_symbeta by name, sets.q/sets.var -> q_group/var_group,
# SS3-form sel_bounds -> natural by name) and the objective at the fit's estimates is compared.
.libPaths(c("/root/claude-science-work/claude-042486f3/.cache/Rlib", .libPaths()))
suppressPackageStartupMessages({library(FLCore); library(data.table)})
suppressMessages(pkgload::load_all("/home/claude/flacc", quiet = TRUE))
W <- "/home/claude/flaccworld"
to_new <- function(fit) {
  d <- fit$data; st <- fit$settings; n <- character(0); nage <- length(d$biol$ages)
  if (length(st$sel_tv)) { n <- c(n, "sel_tv")
    st$sel_tv <- lapply(names(st$sel_tv), function(g) { xs <- st$sel_tv[[g]]; if (!is.null(names(xs))) xs <- list(xs)
      lab <- sel_par_labels(d$sel_fun[[g]], sel_npar(d$sel_fun[[g]], nage))
      stats::setNames(lapply(xs, function(x) { tv <- tv_rw(x$years, x$se); tv$link <- x$link %||% 23; tv }), lab[vapply(xs, function(x) x$par %||% 1, 1)]) })
    names(st$sel_tv) <- names(fit$settings$sel_tv) }
  if (length(st$sel_symbeta)) { n <- c(n, "sel_symbeta")
    for (g in names(st$sel_symbeta)) { v <- st$sel_symbeta[[g]]; lab <- sel_par_labels(d$sel_fun[[g]], sel_npar(d$sel_fun[[g]], nage))
      st$sel_symbeta[[g]] <- stats::setNames(v[!is.na(v)], lab[seq_along(v)][!is.na(v)]) } }
  if (length(st$sel_bounds)) { n <- c(n, "sel_bounds")
    for (g in names(st$sel_bounds)) { b <- st$sel_bounds[[g]]; if (!sel_is_ss3(d$sel_fun[[g]])) next
      lab <- sel_par_labels(d$sel_fun[[g]], sel_npar(d$sel_fun[[g]], nage))
      st$sel_bounds[[g]] <- stats::setNames(lapply(seq_along(b$lo), function(k) c(b$lo[k], b$hi[k])), lab[seq_along(b$lo)]) } }
  ni <- length(d$indices)
  if (ni > 1 && !is.null(st$sets.q)) { n <- c(n, "q_group"); st$q_group <- stats::setNames(paste0("g", st$sets.q), names(d$indices)); st$sets.q <- NULL }
  if (ni > 1 && !is.null(st$sets.var)) { n <- c(n, "var_group"); st$var_group <- stats::setNames(paste0("v", st$sets.var), names(d$indices)); st$sets.var <- NULL }
  list(settings = st, changed = n)
}
files <- c(Sys.glob(file.path(W, "*/output/fits/guide/f[12].rds")), Sys.glob(file.path(W, "*/output/fits/guide/fit.rds")),
           Sys.glob(file.path(W, "sol_274/output/fits/fit_base.rds")))
res <- rbindlist(lapply(files, function(f) {
  fit <- readRDS(f); nw <- to_new(fit)
  r <- tryCatch({ b <- suppressMessages(fit_flacc(fit$data, nw$settings, sel_fixed = fit$args$sel_fixed, sel_init = fit$args$sel_init,
                   map = fit$args$map, start = fit$par, build_only = TRUE)); as.numeric(b$obj$fn(b$obj$par)) },
                error = function(e) { message(f, ": ", conditionMessage(e)); NA_real_ })
  data.table(stock = basename(dirname(dirname(dirname(dirname(f))))), fit = basename(f), new_forms = paste(nw$changed, collapse = ", "),
             saved = fit$opt$objective, new = r, diff = r - fit$opt$objective)
}))
print(res, digits = 10)
# spec and parameter table on two fits
fh <- readRDS(file.path(W, "hke_1718/output/fits/guide/f2.rds"))
print(flacc_spec(fh$data, to_new(fh)$settings, sel_fixed = fh$args$sel_fixed, map = fh$args$map))
fp <- readRDS(file.path(W, "sol_274/output/fits/guide/f2.rds"))
pt <- tryCatch(flacc_pars(fp), error = function(e) { print(e); NULL }); if (!is.null(pt)) print(head(pt, 30))
