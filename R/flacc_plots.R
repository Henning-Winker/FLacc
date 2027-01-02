# ggplot2 graphics in the style of JABBA3 (theme, colours, trajectories, index fits, residuals, runs tests,
# Kobe) and FLicc (length compositions, selectivity, length residual bubbles).

#' FLacc ggplot theme
#'
#' `theme_bw()` with the compact legend of JABBA3's `theme_jabba3()` / `FLRef::plotAdvice()`.
#' @param base_size base font size.
#' @export
theme_flacc <- function(base_size = 11) {
  ggplot2::theme_bw(base_size = base_size) +
    ggplot2::theme(legend.key.size = ggplot2::unit(0.3, "cm"), legend.key.height = ggplot2::unit(0.5, "cm"),
                   legend.key.width = ggplot2::unit(0.3, "cm"), legend.title = ggplot2::element_blank(),
                   legend.text = ggplot2::element_text(size = 7), strip.background = ggplot2::element_rect(fill = "grey92"),
                   panel.spacing.x = ggplot2::unit(1, "lines"), panel.grid.minor = ggplot2::element_blank())
}

#' Colours for runs, gears or indices (r4ss rule, as JABBA3 `jb3cols()` and ss3diags)
#' @param n number of colours.
#' @param alpha transparency.
#' @export
flacc_cols <- function(n, alpha = 1) {
  rc <- function(n) { x <- seq(0, 1, length.out = n); r <- 1 / (1 + exp(20 - 35 * x))
    g <- pmin(pmax(0, -0.8 + 6 * x - 5 * x^2), 1)
    b <- stats::dnorm(x, 0.25, 0.15) / max(stats::dnorm(x, 0.25, 0.15)); grDevices::rgb(r, g, b) }
  col <- if (n > 3) rc(n + 1)[-1] else if (n < 3) rc(n) else c("blue", "red", "green3")
  if (n == 1) col <- "dodgerblue"
  if (alpha < 1) col <- grDevices::adjustcolor(col, alpha.f = alpha)
  col
}

scale_x_year_flacc <- function(n = 5) ggplot2::scale_x_continuous(breaks = function(x) unique(round(pretty(x, n = n))))

# a fit or a named list of fits -> named list
fitlist_flacc <- function(x) {
  if (inherits(x, "flacc_fit")) return(list(FLacc = x))
  if (is.null(names(x))) names(x) <- paste0("run", seq_along(x))
  x
}

#' Time series of a FLacc fit with 95% confidence intervals
#'
#' SSB, F (in the reporting basis `settings$F_report`, default Fbar; [flacc_F()]), recruitment, catch, SSB/SSB0,
#' SSB/SSBmsy and F/Fmsy (Fmsy in the same basis). Intervals from the `sdreport` (log scale, delta method); ratios to SSBmsy and Fmsy
#' use their point estimates.
#' @param fit a `flacc_fit`.
#' @return data frame `year, quant, est, lci, uci`.
#' @param spinup include the spin-up years (default `FALSE`: from the first data year).
#' @export
flacc_ts <- function(fit, spinup = FALSE) {
  r <- fit$report; yrs <- fit$data$years; ny <- length(yrs); rp <- fit$refpts
  ci <- function(nm, est) {
    if (is.null(fit$sdrep)) return(cbind(est, NA, NA))
    v <- fit$sdrep$value[names(fit$sdrep$value) == nm]; s <- fit$sdrep$sd[names(fit$sdrep$value) == nm]
    if (length(v) != ny || all(!is.finite(s))) return(cbind(est, NA, NA))
    cbind(exp(v), exp(v - 1.96 * s), exp(v + 1.96 * s))
  }
  mk <- function(q, m) data.frame(year = yrs, quant = q, est = m[, 1], lci = m[, 2], uci = m[, 3])
  ssb <- ci("log_SSB", r$SSB); f <- ci("log_F", r$Ftot)
  fb <- flacc_F(fit); f <- f * fb$scale          # F in the reporting basis (settings$F_report); CIs scaled
  out <- rbind(mk("SSB", ssb), mk("F", f), mk("Recruitment", ci("log_R", r$R)),
               mk("Catch", cbind(rowSums(r$Cpred), NA, NA)), mk("SSB/SSB0", ci("log_dep", r$SSB / r$SSB0)))
  if (!is.null(rp)) out <- rbind(out, mk("SSB/SSBmsy", ssb / rp[["SSBmsy"]]), mk("F/Fmsy", f / attr(fb, "Fmsy")))
  if (!spinup) out <- out[!out$year %in% flacc_spinup_years(fit), ]
  rownames(out) <- NULL
  out
}

#' Trajectories (as JABBA3 `jbplot_trj()`)
#'
#' @param x a `flacc_fit` or a named list of fits (compared in colour).
#' @param type quantities: any of "SSB", "F", "Recruitment", "Catch", "SSB/SSB0", "SSB/SSBmsy",
#'   "F/Fmsy".
#' @param refpts draw reference levels (SSBmsy/SSB0 on SSB/SSB0, 1 on the MSY ratios, `spr_ref`).
#' @param colour ribbon colour for a single fit.
#' @param ncol columns of panels.
#' @param truth optional data frame `year, quant, value` drawn as a black line (e.g. an operating model's truth).
#' @param spinup show the spin-up years before the first data year (default `FALSE`).
#' @export
plot_trj_flacc <- function(x, type = c("SSB", "F", "Recruitment", "Catch", "SSB/SSBmsy", "F/Fmsy"), refpts = TRUE,
                           colour = "grey45", ncol = NULL, truth = NULL, spinup = FALSE) {
  fl <- fitlist_flacc(x)
  d <- do.call(rbind, lapply(names(fl), function(n) { t <- flacc_ts(fl[[n]], spinup = spinup); t$run <- n; t[t$quant %in% type, ] }))
  d$quant <- factor(d$quant, levels = type); d$run <- factor(d$run, levels = names(fl))
  dr <- d[is.finite(d$lci) & is.finite(d$uci), ]
  p <- ggplot2::ggplot(d, ggplot2::aes(.data$year, .data$est))
  if (length(fl) == 1) {
    if (nrow(dr)) p <- p + ggplot2::geom_ribbon(data = dr, ggplot2::aes(ymin = .data$lci, ymax = .data$uci), fill = colour, alpha = 0.35)
    p <- p + ggplot2::geom_line(linewidth = 0.6)
  } else {
    cols <- stats::setNames(flacc_cols(length(fl)), names(fl))
    if (nrow(dr)) p <- p + ggplot2::geom_ribbon(data = dr, ggplot2::aes(ymin = .data$lci, ymax = .data$uci, fill = .data$run), alpha = 0.15)
    p <- p + ggplot2::geom_line(ggplot2::aes(colour = .data$run), linewidth = 0.7) +
      ggplot2::scale_colour_manual(values = cols) + ggplot2::scale_fill_manual(values = cols)
  }
  if ("Catch" %in% type) {
    f1 <- fl[[1]]; co <- data.frame(year = f1$data$years, quant = factor("Catch", levels = type), obs = rowSums(f1$data$C))
    if (!spinup) co <- co[!co$year %in% flacc_spinup_years(f1), ]
    p <- p + ggplot2::geom_point(data = co, ggplot2::aes(.data$year, .data$obs), shape = 21, fill = "white", size = 1.4)
  }
  if (!is.null(truth)) {
    truth <- truth[truth$quant %in% type, ]; truth$quant <- factor(truth$quant, levels = type)
    p <- p + ggplot2::geom_line(data = truth, ggplot2::aes(.data$year, .data$value), colour = "black", linewidth = 1, inherit.aes = FALSE)
  }
  if (refpts) {
    rp <- fl[[1]]$refpts
    rl <- data.frame(quant = c("SSB/SSBmsy", "F/Fmsy"), value = 1, name = c("SSBmsy", "Fmsy"))
    if (!is.null(rp)) rl <- rbind(rl, data.frame(quant = "SSB/SSB0", value = rp[["SSBmsy"]] / rp[["SSB0"]], name = "SSBmsy"))
    rl <- rl[rl$quant %in% type, ]
    if (nrow(rl)) { rl$quant <- factor(rl$quant, levels = type)
      p <- p + ggplot2::geom_hline(data = rl, ggplot2::aes(yintercept = .data$value), colour = "darkgreen", linetype = 2, linewidth = 0.5) }
  }
  p + ggplot2::facet_wrap(~quant, scales = "free_y", ncol = ncol) + scale_x_year_flacc() +
    ggplot2::expand_limits(y = 0) + ggplot2::labs(x = "Year", y = NULL) + theme_flacc()
}

#' Observed and fitted catch by fleet
#' @param fit a `flacc_fit`.
#' @export
plot_catch_flacc <- function(fit) {
  d <- fit$data; r <- fit$report
  df <- do.call(rbind, lapply(seq_along(d$fleets), function(f)
    data.frame(year = d$years, fleet = d$fleets[f], obs = d$C[, f], hat = r$Cpred[, f])))
  df$fleet <- factor(df$fleet, levels = d$fleets)
  ggplot2::ggplot(df, ggplot2::aes(.data$year)) +
    ggplot2::geom_col(ggplot2::aes(y = .data$obs), fill = "grey80", colour = "grey60", width = 0.8) +
    ggplot2::geom_line(ggplot2::aes(y = .data$hat), colour = "dodgerblue", linewidth = 0.7) +
    ggplot2::facet_wrap(~fleet, scales = "free_y") + scale_x_year_flacc() +
    ggplot2::labs(x = "Year", y = "Catch") + theme_flacc()
}

# index observations, fits and residuals
index_df_flacc <- function(fit) {
  s <- fit$setup; r <- fit$report; d <- fit$data
  if (!s$ni) return(NULL)
  do.call(rbind, lapply(seq_len(s$ni), function(i) {
    ix <- s$idx[[i]]
    sdv <- if (s$nv > 0) sqrt(ix$se_use^2 + r$sdi[s$sets.var[i]]^2) else ix$se_use
    hat <- exp(r$Ilog[[i]])
    data.frame(index = ix$name, year = d$years, obs = ix$obs, hat = hat, sd = sdv,
               lci = hat * exp(-1.96 * sdv), uci = hat * exp(1.96 * sdv),
               residual = log(ix$obs) - log(hat))
  }))
}

#' Index fits (as JABBA3 `jbplot_fits()`)
#'
#' Observed indices (points) and fitted indices (line) with 95% observation intervals (total SD,
#' `se` and estimated `sdi` combined as `obs.error = "additive"`).
#' @param x a `flacc_fit` or named list of fits.
#' @param log log scale.
#' @param colour line colour for one fit.
#' @param years "observed" (default) or "all" model years.
#' @export
plot_index_flacc <- function(x, log = FALSE, colour = "dodgerblue", years = c("observed", "all")) {
  years <- match.arg(years); fl <- fitlist_flacc(x)
  d <- do.call(rbind, lapply(names(fl), function(n) { i <- index_df_flacc(fl[[n]]); i$run <- n; i }))
  if (years == "observed") {
    rng <- do.call(rbind, lapply(split(d, d$index), function(z) data.frame(index = z$index[1],
      y0 = min(z$year[is.finite(z$obs)]), y1 = max(z$year[is.finite(z$obs)]))))
    d <- merge(d, rng); d <- d[d$year >= d$y0 & d$year <= d$y1, ]
  }
  d$index <- factor(d$index, levels = unique(d$index))
  p <- ggplot2::ggplot(d, ggplot2::aes(.data$year))
  if (length(fl) == 1) {
    p <- p + ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$lci, ymax = .data$uci), fill = colour, alpha = 0.2) +
      ggplot2::geom_line(ggplot2::aes(y = .data$hat), colour = colour, linewidth = 0.7)
  } else {
    cols <- stats::setNames(flacc_cols(length(fl)), names(fl))
    p <- p + ggplot2::geom_line(ggplot2::aes(y = .data$hat, colour = .data$run), linewidth = 0.7) + ggplot2::scale_colour_manual(values = cols)
  }
  o <- d[d$run == names(fl)[1] & is.finite(d$obs), ]
  p <- p + ggplot2::geom_point(data = o, ggplot2::aes(y = .data$obs), shape = 21, fill = "white", size = 1.8) +
    ggplot2::facet_wrap(~index, scales = "free") + scale_x_year_flacc() + ggplot2::labs(x = "Year", y = "Index") + theme_flacc()
  if (log) p + ggplot2::scale_y_log10() else p + ggplot2::expand_limits(y = 0)
}

#' Index residuals by year (as JABBA3 `jbplot_residuals()`)
#'
#' Log residuals of all indices coloured by index, a boxplot per year, a loess smoother and the RMSE. A fit without
#' an index shows the residuals of mean length instead, standardised by gear.
#' @param fit a `flacc_fit`.
#' @param what `"auto"` (indices, or mean length when there is no index), `"index"` or `"mlen"`.
#' @export
plot_resid_flacc <- function(fit, what = c("auto", "index", "mlen")) {
  what <- match.arg(what)
  if (what == "auto") what <- if (length(fit$data$indices)) "index" else "mlen"
  if (what == "index") {
    d <- index_df_flacc(fit); d <- data.frame(year = d$year, residual = d$residual, series = d$index)
    ylab <- "log residual"; sub <- function(r) sprintf("RMSE = %.1f%%", 100 * sqrt(mean(r^2)))
  } else {   # no index: residuals of mean length, standardised by gear (observed - expected) / SD
    z <- mlen_df_flacc(fit); z <- z[is.finite(z$resid), ]
    sdg <- tapply(z$resid, z$gear, stats::sd); d <- data.frame(year = z$year, residual = z$resid / sdg[z$gear], series = z$gear)
    ylab <- "standardised residual of mean length"; sub <- function(r) sprintf("RMSE = %.2f SD", sqrt(mean(r^2)))
  }
  d <- d[is.finite(d$residual), ]
  if (!nrow(d)) stop("no residuals to plot")
  ni <- length(unique(d$series))
  ggplot2::ggplot(d, ggplot2::aes(.data$year, .data$residual)) + ggplot2::geom_hline(yintercept = 0, linetype = 2) +
    ggplot2::geom_boxplot(ggplot2::aes(group = .data$year), fill = "grey90", colour = "grey60", outlier.shape = NA, width = 0.7) +
    ggplot2::geom_line(ggplot2::aes(colour = .data$series), alpha = 0.6) + ggplot2::geom_point(ggplot2::aes(colour = .data$series), size = 1.6) +
    ggplot2::geom_smooth(method = "loess", formula = y ~ x, se = FALSE, colour = "black", linewidth = 0.9) +
    ggplot2::scale_colour_manual(values = flacc_cols(max(ni, 2))[seq_len(ni)]) + scale_x_year_flacc() +
    ggplot2::labs(x = "Year", y = ylab, colour = NULL, subtitle = sub(d$residual)) +
    theme_flacc()
}

#' Runs test (ss3diags / JABBA3)
#'
#' Wald-Wolfowitz runs test on residual signs with three-sigma limits from the average moving range
#' (as ss3diags `SSrunstest()` and JABBA3 `jb3_runs()`).
#' @param x residuals in time order.
#' @param mixing alternative: "less" (too few runs; default), "two.sided" or "greater".
#' @return list with `sig3lim` and `p.runs`.
#' @export
runs_flacc <- function(x, mixing = c("less", "two.sided", "greater")) {
  mixing <- match.arg(mixing); x <- x[is.finite(x)]
  if (length(x) < 3) return(list(sig3lim = c(NA, NA), p.runs = NA))
  mr <- abs(diff(x)); amr <- mean(mr); mr <- mr[mr < 3.267 * amr]
  sdv <- mean(mr) / 1.128; lim <- c(-3 * sdv, 3 * sdv)
  s <- sign(x); s <- s[s != 0]; n1 <- sum(s > 0); n2 <- sum(s < 0); n <- n1 + n2
  if (n1 == 0 || n2 == 0) return(list(sig3lim = lim, p.runs = 0.001))
  runs <- 1 + sum(diff(s) != 0)
  mu <- 2 * n1 * n2 / n + 1; v <- 2 * n1 * n2 * (2 * n1 * n2 - n) / (n^2 * (n - 1))
  z <- (runs - mu) / sqrt(v)
  p <- switch(mixing, less = stats::pnorm(z), greater = 1 - stats::pnorm(z),
              two.sided = 2 * min(stats::pnorm(z), 1 - stats::pnorm(z)))
  list(sig3lim = lim, p.runs = round(p, 3))
}

#' Runs tests for indices and mean length (as JABBA3 `jbplot_runs()`, ss3diags `SSplotRunstest()`)
#'
#' @param fit a `flacc_fit`.
#' @param what "index" (log residuals) or "mlen" (residuals of mean length by gear).
#' @param mixing see [runs_flacc()].
#' @return ggplot; the test table is in attribute "runs".
#' @export
plot_runs_flacc <- function(fit, what = c("index", "mlen"), mixing = c("less", "two.sided", "greater")) {
  what <- match.arg(what); mixing <- match.arg(mixing)
  d <- if (what == "index") { z <- index_df_flacc(fit); data.frame(series = z$index, year = z$year, r = z$residual) } else {
    z <- mlen_df_flacc(fit); data.frame(series = z$gear, year = z$year, r = z$resid) }
  d <- d[is.finite(d$r), ]
  rt <- do.call(rbind, lapply(split(d, factor(d$series, unique(d$series))), function(di) {
    rr <- runs_flacc(di$r[order(di$year)], mixing)
    data.frame(series = di$series[1], p.runs = rr$p.runs, lcl = rr$sig3lim[1], ucl = rr$sig3lim[2],
               test = ifelse(is.finite(rr$p.runs) & rr$p.runs < 0.05, "Failed", "Passed"),
               xmin = min(di$year) - 0.5, xmax = max(di$year) + 0.5) }))
  d <- merge(d, rt[, c("series", "lcl", "ucl")], by = "series"); d$outlier <- d$r < d$lcl | d$r > d$ucl
  lab <- stats::setNames(sprintf("%s\np = %.3f", rt$series, rt$p.runs), rt$series)
  p <- ggplot2::ggplot(d, ggplot2::aes(.data$year, .data$r)) +
    ggplot2::geom_rect(data = rt, ggplot2::aes(xmin = .data$xmin, xmax = .data$xmax, ymin = .data$lcl, ymax = .data$ucl,
                                               fill = .data$test), inherit.aes = FALSE, alpha = 0.8) +
    ggplot2::scale_fill_manual(values = c(Passed = "#cbe368", Failed = "#ef8575"), drop = FALSE) +
    ggplot2::geom_hline(yintercept = 0, linetype = 2) + ggplot2::geom_segment(ggplot2::aes(xend = .data$year, yend = 0)) +
    ggplot2::geom_point(size = 1.8) + ggplot2::geom_point(ggplot2::aes(colour = .data$outlier), size = 1.1) +
    ggplot2::scale_colour_manual(values = c(`FALSE` = "white", `TRUE` = "#d50102"), guide = "none") +
    ggplot2::facet_wrap(~series, scales = "free_x", labeller = ggplot2::as_labeller(lab)) + scale_x_year_flacc(4) +
    ggplot2::labs(x = "Year", y = if (what == "index") "log residual" else "mean length residual") + theme_flacc() +
    ggplot2::theme(legend.position = "bottom")
  attr(p, "runs") <- rt[, c("series", "p.runs", "test", "lcl", "ucl")]
  p
}

# length compositions: observed and fitted proportions by gear and year
len_df_flacc <- function(fit) {
  d <- fit$data; r <- fit$report; bw <- diff(d$LB)[1]
  do.call(rbind, lapply(seq_along(d$gears), function(j) {
    cp <- d$comps[[j]]; yy <- which(cp$ess > 0)
    if (!length(yy)) return(NULL)
    do.call(rbind, lapply(yy, function(y) data.frame(gear = d$gears[j], year = d$years[y], len = d$LB, w = bw,
      observed = cp$obs[y, ] / sum(cp$obs[y, ]), fitted = r$Lpred[[j]][y, ], n = cp$n[y], ess = cp$ess[y])))
  }))
}

#' Observed and fitted length compositions (as FLicc `plot_len()`)
#'
#' Observed proportions as bars, fitted as a line, by year (or one gear per column with
#' `by_gear = TRUE`, or pooled over years with `pooled = TRUE`).
#' @param fit a `flacc_fit`.
#' @param year,gear years and gears to show (default all).
#' @param by_gear facets year x gear.
#' @param pooled pool over years (sample-size weighted) by gear.
#' @param observed_fill,observed_colour,fitted_colour,fitted_linewidth styling as FLicc.
#' @export
plot_len_flacc <- function(fit, year = NULL, gear = NULL, by_gear = FALSE, pooled = FALSE,
                           observed_fill = "grey75", observed_colour = "grey60", fitted_colour = "blue",
                           fitted_linewidth = 1) {
  df <- len_df_flacc(fit)
  if (!is.null(gear)) df <- df[df$gear %in% gear, ]
  if (!is.null(year)) df <- df[df$year %in% year, ]
  if (pooled) {
    df$observed <- df$observed * df$n; df$fitted <- df$fitted * df$n
    df <- stats::aggregate(cbind(observed, fitted) ~ gear + len + w, df, sum)
    tot <- stats::ave(df$observed, df$gear, FUN = sum); ftot <- stats::ave(df$fitted, df$gear, FUN = sum)
    df$observed <- df$observed / tot; df$fitted <- df$fitted / ftot
  }
  df$gear <- factor(df$gear, levels = fit$data$gears)
  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$len)) +
    ggplot2::geom_rect(ggplot2::aes(xmin = .data$len, xmax = .data$len + .data$w, ymin = 0, ymax = .data$observed),
                       fill = observed_fill, colour = observed_colour, linewidth = 0.2) +
    ggplot2::geom_line(ggplot2::aes(x = .data$len + .data$w / 2, y = .data$fitted), colour = fitted_colour,
                       linewidth = fitted_linewidth) +
    ggplot2::labs(x = "Length", y = "Proportion", title = "Observed and fitted length compositions") +
    ggplot2::theme_bw() + ggplot2::theme(panel.grid.minor = ggplot2::element_blank(),
                                         strip.background = ggplot2::element_rect(fill = "grey90"),
                                         plot.title = ggplot2::element_text(hjust = 0.5))
  if (pooled) p + ggplot2::facet_wrap(~gear, scales = "free_y")
  else if (by_gear) p + ggplot2::facet_grid(year ~ gear, scales = "free_y")
  else if (length(unique(df$gear)) > 1) p + ggplot2::facet_wrap(~gear + year, scales = "free_y")
  else p + ggplot2::facet_wrap(~year, scales = "free_y")
}

#' Pearson residuals of the length compositions (as FLicc `resid_flicc()`)
#'
#' (o - n p) / sqrt(n p (1 - p)) with n the input effective sample size; cells with an expected
#' count below `min_expected` are dropped and residuals are capped at +-`cap`.
#' @param fit a `flacc_fit`.
#' @param cap cap on absolute residuals.
#' @param min_expected minimum expected count (n p) of a cell.
#' @export
resid_len_flacc <- function(fit, cap = 4, min_expected = 0.1) {
  df <- len_df_flacc(fit)
  df$lmid <- df$len + df$w / 2
  e <- df$ess * df$fitted
  df$resid <- (df$ess * df$observed - e) / sqrt(pmax(e * (1 - df$fitted), 1e-12))
  df$resid[e < min_expected] <- NA
  df$resid <- pmax(pmin(df$resid, cap), -cap)
  df
}

#' Bubble plot of length composition residuals (as FLicc `plot_resid_bubble()`)
#'
#' @param fit a `flacc_fit`.
#' @param cohorts draw von Bertalanffy tracks of year classes (every `cohort_by` years).
#' @param cohort_by years between tracks.
#' @param max_size maximum bubble size.
#' @param cap cap on absolute residuals (see [resid_len_flacc()]).
#' @export
plot_bubble_flacc <- function(fit, cohorts = FALSE, cohort_by = 2, max_size = 6, cap = 4) {
  d <- resid_len_flacc(fit, cap = cap); d <- d[is.finite(d$resid), ]
  d$sign <- factor(ifelse(d$resid >= 0, "positive", "negative"), levels = c("positive", "negative"))
  d$gear <- factor(d$gear, levels = fit$data$gears)
  p <- ggplot2::ggplot(d, ggplot2::aes(.data$year, .data$lmid))
  if (cohorts) {
    b <- fit$data$biol; yrs <- range(d$year)
    births <- seq(floor(yrs[1] - max(b$ages)), yrs[2], by = cohort_by)
    tr <- do.call(rbind, lapply(births, function(bb) { yy <- seq(yrs[1], yrs[2], by = 0.25)
      data.frame(year = yy, lmid = b$linf * (1 - exp(-b$k * (yy - bb - b$t0))), cohort = bb) }))
    tr <- tr[tr$lmid > min(d$lmid) & tr$lmid < max(d$lmid) & tr$year >= tr$cohort, ]
    p <- p + ggplot2::geom_line(data = tr, ggplot2::aes(.data$year, .data$lmid, group = .data$cohort), colour = "grey70", linewidth = 0.3)
  }
  p + ggplot2::geom_point(ggplot2::aes(size = abs(.data$resid), fill = .data$sign), shape = 21, colour = "grey30",
                          stroke = 0.2, alpha = 0.8) +
    ggplot2::scale_fill_manual(values = c(positive = "#2166AC", negative = "#D6604D"),
                               labels = c(positive = "observed > expected", negative = "observed < expected"), name = NULL) +
    ggplot2::scale_size_area(max_size = max_size, name = "|residual|") +
    ggplot2::facet_wrap(~gear, scales = "free_y") + scale_x_year_flacc() +
    ggplot2::labs(x = "Year", y = "Length", title = "Pearson residuals of the length compositions") +
    ggplot2::theme_bw() + ggplot2::theme(legend.position = "bottom", panel.grid.minor = ggplot2::element_blank())
}

# mean length: observed vs expected, with Francis (2011) standard errors from the input sample size
mlen_df_flacc <- function(fit) {
  df <- len_df_flacc(fit); df$lmid <- df$len + df$w / 2
  do.call(rbind, lapply(split(df, list(df$gear, df$year), drop = TRUE), function(z) {
    mo <- sum(z$observed * z$lmid); me <- sum(z$fitted * z$lmid)
    ve <- sum(z$fitted * z$lmid^2) - me^2; se <- sqrt(ve / z$ess[1])
    data.frame(gear = z$gear[1], year = z$year[1], obs = mo, hat = me, se = se, resid = mo - me)
  }))
}

#' Mean length fits by gear (ss3diags / Francis 2011 style)
#'
#' Observed mean length with 95% intervals from the input effective sample size, and the expected
#' mean length.
#' @param fit a `flacc_fit`.
#' @export
plot_mlen_flacc <- function(fit) {
  d <- mlen_df_flacc(fit); d$gear <- factor(d$gear, levels = fit$data$gears)
  ggplot2::ggplot(d, ggplot2::aes(.data$year)) +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = .data$obs - 1.96 * .data$se, ymax = .data$obs + 1.96 * .data$se), width = 0, colour = "grey50") +
    ggplot2::geom_point(ggplot2::aes(y = .data$obs), shape = 21, fill = "white", size = 1.8) +
    ggplot2::geom_line(ggplot2::aes(y = .data$hat), colour = "dodgerblue", linewidth = 0.7) +
    ggplot2::facet_wrap(~gear, scales = "free_y") + scale_x_year_flacc() +
    ggplot2::labs(x = "Year", y = "Mean length") + theme_flacc()
}

#' Selectivity at length and at age (as FLicc `plot_sel()` / JABBA3 `jbplot_selex()`)
#'
#' @param fit a `flacc_fit`.
#' @param at "length" (FLicc functions by gear, with the observed pooled length composition in grey
#'   when `lfd = TRUE`) or "age" (annual selectivity at age of the fleets, averaged over growth groups
#'   with unfished weights; maturity dashed).
#' @param lfd show the pooled observed length composition (scaled to 1) behind selectivity at length.
#' @param truth optional named list by gear of known selectivity, each `list(sel_fun, pars)` on the
#'   length scale (as [sel_flacc()]), drawn dashed (e.g. from an operating model).
#' @export
plot_sel_flacc <- function(fit, at = c("length", "age"), lfd = TRUE, truth = NULL) {
  at <- match.arg(at); d <- fit$data; r <- fit$report; s <- fit$setup
  if (at == "length") {
    df <- do.call(rbind, lapply(seq_along(d$gears), function(j)
      data.frame(gear = d$gears[j], len = d$Lmid, sel = r$sel[[j]], type = if (d$comps[[j]]$survey) "survey" else "fleet")))
    df$gear <- factor(df$gear, levels = d$gears)
    p <- ggplot2::ggplot(df, ggplot2::aes(.data$len, .data$sel))
    if (lfd) {
      lo <- do.call(rbind, lapply(seq_along(d$gears), function(j) { o <- colSums(d$comps[[j]]$obs)
        data.frame(gear = factor(d$gears[j], levels = d$gears), len = d$Lmid, p = o / max(o)) }))
      p <- p + ggplot2::geom_col(data = lo, ggplot2::aes(.data$len, .data$p), fill = "grey85", width = diff(d$LB)[1], inherit.aes = FALSE)
    }
    p <- p + ggplot2::geom_line(ggplot2::aes(colour = .data$gear), linewidth = 0.8)
    if (!is.null(truth)) {
      tr <- do.call(rbind, lapply(intersect(names(truth), d$gears), function(g)
        data.frame(gear = factor(g, levels = d$gears), len = d$Lmid, sel = sel_flacc(d$Lmid, truth[[g]]$sel_fun, truth[[g]]$pars))))
      p <- p + ggplot2::geom_line(data = tr, ggplot2::aes(.data$len, .data$sel), colour = "black", linetype = 2, linewidth = 0.7)
    }
    p + ggplot2::scale_colour_manual(values = flacc_cols(max(2, length(d$gears)))[seq_along(d$gears)]) +
      ggplot2::facet_wrap(~gear) + ggplot2::labs(x = "Length", y = "Selectivity",
        subtitle = if (!is.null(truth)) "estimated (colour), true (dashed)") + theme_flacc() +
      ggplot2::theme(legend.position = "none")
  } else {
    nb <- s$nb %||% s$ng
    n0 <- eq_npr_num(s$M_v, s$na, nb, s$wb %||% s$wg, s$sc)
    sumg <- function(v) rowSums(matrix(v, s$na, nb))
    fem <- if (is.null(s$ind)) 1 else s$ind[[1]]
    df <- do.call(rbind, lapply(seq_along(d$fleets), function(f)
      data.frame(fleet = d$fleets[f], age = d$biol$ages, sel = sumg(r$vz[[f]] * n0) / sumg(n0))))
    df$sel <- stats::ave(df$sel, df$fleet, FUN = function(x) x / max(x))
    mat <- data.frame(age = d$biol$ages, mat = sumg((r$mat_v %||% s$mat_v) * n0 * fem) / sumg(n0 * fem))
    ggplot2::ggplot(df, ggplot2::aes(.data$age, .data$sel, colour = .data$fleet)) + ggplot2::geom_line(linewidth = 0.8) +
      ggplot2::geom_line(data = mat, ggplot2::aes(.data$age, .data$mat), colour = "black", linetype = 2, inherit.aes = FALSE) +
      ggplot2::scale_colour_manual(values = flacc_cols(max(2, length(d$fleets)))[seq_along(d$fleets)]) +
      ggplot2::labs(x = "Age", y = "Selectivity, maturity (dashed)") + theme_flacc()
  }
}

#' Kobe plot (as JABBA3 `jbplot_kobe()`)
#'
#' SSB/SSBmsy and F/Fmsy trajectory with the joint uncertainty of a year from [flacc_mvln()] and
#' the percentage of draws in each quadrant.
#' @param fit a `flacc_fit` with `sdrep`.
#' @param year year of the uncertainty cloud (default the last).
#' @param npoints number of draws.
#' @param contours highest-density contours (needs MASS); `FALSE` for none.
#' @export
plot_kobe_flacc <- function(fit, year = max(fit$data$years), npoints = 2000, contours = c(0.5, 0.8, 0.95)) {
  ts <- flacc_ts(fit)   # data years only (no spin-up)
  trj <- data.frame(year = ts$year[ts$quant == "SSB/SSBmsy"], stock = ts$est[ts$quant == "SSB/SSBmsy"], harvest = ts$est[ts$quant == "F/Fmsy"])
  pt <- flacc_mvln(fit, year, npoints); names(pt)[1:2] <- c("stock", "harvest")
  zone <- ifelse(pt$stock >= 1 & pt$harvest <= 1, "green", ifelse(pt$stock < 1 & pt$harvest <= 1, "yellow",
                 ifelse(pt$stock >= 1 & pt$harvest > 1, "orange", "red")))
  pct <- round(100 * prop.table(table(factor(zone, c("green", "yellow", "orange", "red")))), 1)
  xmax <- max(2, trj$stock, stats::quantile(pt$stock, 0.995)) * 1.05
  ymax <- max(2, trj$harvest, stats::quantile(pt$harvest, 0.995), na.rm = TRUE) * 1.05
  qd <- data.frame(xmin = c(1, 0, 1, 0), xmax = c(Inf, 1, Inf, 1), ymin = c(0, 0, 1, 1), ymax = c(1, 1, Inf, Inf),
                   zone = c("green", "yellow", "orange", "red"))
  qd$lab <- sprintf("%.1f%%", pct[qd$zone])
  fills <- c(green = "#2ca25f", yellow = "#fee391", orange = "#fd8d3c", red = "#de2d26")
  ends <- trj[c(1, nrow(trj)), ]
  ct <- NULL
  if (!isFALSE(contours) && requireNamespace("MASS", quietly = TRUE) && nrow(pt) >= 50) {
    k <- MASS::kde2d(pt$stock, pt$harvest, n = 100, lims = c(range(pt$stock) * c(0.8, 1.2), range(pt$harvest) * c(0.8, 1.2)))
    z <- sort(k$z, decreasing = TRUE); cz <- cumsum(z) / sum(z)
    lev <- sapply(contours, function(p) z[which(cz >= p)[1]])
    g <- expand.grid(stock = k$x, harvest = k$y); g$z <- as.vector(k$z)
    ct <- ggplot2::geom_contour(data = g, ggplot2::aes(.data$stock, .data$harvest, z = .data$z), breaks = sort(lev),
                                colour = "black", linewidth = 0.4)
  }
  ggplot2::ggplot() +
    ggplot2::geom_rect(data = qd, ggplot2::aes(xmin = .data$xmin, xmax = .data$xmax, ymin = .data$ymin, ymax = .data$ymax,
                                               fill = .data$zone), alpha = 0.85) +
    ggplot2::scale_fill_manual(values = fills, breaks = qd$zone, labels = qd$lab, name = paste("Uncertainty", year)) +
    ggplot2::geom_point(data = pt, ggplot2::aes(.data$stock, .data$harvest), colour = "grey15", alpha = 0.35, size = 0.8) + ct +
    ggplot2::geom_path(data = trj, ggplot2::aes(.data$stock, .data$harvest), linewidth = 0.6) +
    ggplot2::geom_point(data = trj, ggplot2::aes(.data$stock, .data$harvest), shape = 21, fill = "white", size = 1.4) +
    ggplot2::geom_point(data = ends, ggplot2::aes(.data$stock, .data$harvest), shape = c(22, 24), fill = "white", size = 3) +
    ggplot2::geom_text(data = ends, ggplot2::aes(.data$stock, .data$harvest, label = .data$year), vjust = -1.1, size = 3) +
    ggplot2::coord_cartesian(xlim = c(0, xmax), ylim = c(0, ymax), expand = FALSE) +
    ggplot2::labs(x = expression(SSB/SSB[MSY]), y = expression(F/F[MSY])) +
    theme_flacc() + ggplot2::theme(legend.title = ggplot2::element_text(size = 8), legend.position = "right")
}

#' Equilibrium curves (as FLicc `plot_eqcurves()`)
#'
#' Equilibrium yield and SPR against F (fleet F shares of the last years), with Fmsy and Fspr.
#' @param fit a `flacc_fit`.
#' @export
plot_eq_flacc <- function(fit) {
  pb <- fit$prbrp; rp <- fit$refpts; h <- fit$report$h %||% fit$data$biol$h; R0 <- fit$report$R0
  spr <- pb$SBPR / pb$spr0
  rr0 <- pmax((4 * h * spr - (1 - h)) / ((5 * h - 1) * spr), 0)
  df <- rbind(data.frame(F = pb$Fseq, value = pb$YPR * rr0 * R0, quant = "Equilibrium yield"),
              data.frame(F = pb$Fseq, value = spr, quant = "SPR"),
              data.frame(F = pb$Fseq, value = rr0 * spr, quant = "SSB/SSB0"))
  df <- df[df$F <= min(max(pb$Fseq), 4 * rp[["Fmsy"]]), ]
  vl <- data.frame(x = c(rp[["Fmsy"]], rp[["Fspr"]]), name = c("Fmsy", paste0("F", fit$settings$spr_ref)))
  ggplot2::ggplot(df, ggplot2::aes(.data$F, .data$value)) + ggplot2::geom_line(linewidth = 0.8) +
    ggplot2::geom_vline(data = vl, ggplot2::aes(xintercept = .data$x, colour = .data$name), linetype = 2) +
    ggplot2::scale_colour_manual(values = stats::setNames(c("darkgreen", "darkorange"), vl$name)) +
    ggplot2::facet_wrap(~quant, scales = "free_y") + ggplot2::expand_limits(y = 0) +
    ggplot2::labs(x = "F (sum of fleets, at full selectivity at length)", y = NULL) + theme_flacc() +
    ggplot2::theme(legend.position = "bottom")
}

#' Save all FLacc plots
#'
#' @param fit a `flacc_fit`.
#' @param dir output folder.
#' @param width,height,dpi passed to [ggplot2::ggsave()].
#' @return file names (invisibly).
#' @export
plot_all_flacc <- function(fit, dir = ".", width = 8, height = 5.5, dpi = 150) {
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  pl <- list(trajectories = plot_trj_flacc(fit), catch = plot_catch_flacc(fit), index_fits = plot_index_flacc(fit),
             index_residuals = plot_resid_flacc(fit), runs_index = plot_runs_flacc(fit, "index"),
             lengths_pooled = plot_len_flacc(fit, pooled = TRUE), length_bubbles = plot_bubble_flacc(fit),
             mean_length = plot_mlen_flacc(fit), runs_mlen = plot_runs_flacc(fit, "mlen"),
             selectivity_length = plot_sel_flacc(fit, "length"), selectivity_age = plot_sel_flacc(fit, "age"),
             equilibrium = plot_eq_flacc(fit))
  if (!is.null(fit$sdrep) && !is.null(fit$refpts)) pl$kobe <- plot_kobe_flacc(fit)
  f <- file.path(dir, paste0("flacc_", names(pl), ".png"))
  for (i in seq_along(pl)) ggplot2::ggsave(f[i], pl[[i]], width = width, height = height, dpi = dpi)
  invisible(f)
}
