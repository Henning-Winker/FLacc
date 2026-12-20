# Comparison plots: FLacc fits, SS3 reports and FLStocks on the same definitions (FLacc style)

# lognormal 95% interval from an estimate and its standard deviation
cmp_lnci <- function(est, sd) {
  s <- sqrt(log(1 + (sd / est)^2)); s[!is.finite(s)] <- NA
  cbind(est = est, lci = est * exp(-1.96 * s), uci = est * exp(1.96 * s))
}

# short axis labels: 1.5e+08 -> 150M
cmp_lab <- function(x) {
  a <- abs(x); f <- function(v) formatC(v, format = "fg", digits = 3)
  out <- ifelse(a >= 1e9, paste0(f(x / 1e9), "B"), ifelse(a >= 1e6, paste0(f(x / 1e6), "M"), ifelse(a >= 1e4, paste0(f(x / 1e3), "k"), f(x))))
  out[is.na(x)] <- NA; trimws(out)
}

cmp_is_ss3 <- function(m) is.list(m) && !inherits(m, "flacc_fit") && !is.null(m$derived_quants)
cmp_is_fit <- function(m) inherits(m, "flacc_fit") || (is.list(m) && !is.null(m$report) && !is.null(m$data) && !is.null(m$setup))

# read one element of x: a fit, an SS3 report, a retro list (element rep), an FLStock, or an .rds path of these
cmp_read <- function(m) {
  if (is.character(m)) m <- readRDS(m)
  if (!methods::is(m, "FLStock") && !cmp_is_fit(m) && !cmp_is_ss3(m) && is.list(m) && !is.null(m$rep)) m <- m$rep
  if (!methods::is(m, "FLStock") && !cmp_is_fit(m) && !cmp_is_ss3(m)) stop("cannot read a stock from an element of x")
  m
}

#' SS3's F and target definitions from a report
#'
#' The ages of SS3's F (`F_std_basis`, when it is Z-M over a range of ages) and the target SSB/SSB0 of its
#' benchmark (`SSB_Btgt / SSB_Virgin`, or `SSB_MSY / SSB_Virgin`).
#' @param rep an SS3 report (`r4ss::SS_output()` list).
#' @return list `ages` (or `NULL`), `target`, `ref` (`"Btgt"` or `"MSY"`).
#' @export
flacc_ss3_basis <- function(rep) {
  b <- paste(rep$F_std_basis %||% "", rep$F_report_basis %||% "")
  ages <- NULL
  if (grepl("Z-M", b)) {
    m <- regmatches(b, regexec("ages[^0-9]*([0-9]+)[^0-9]+([0-9]+)", b))[[1]]
    if (length(m) == 3) ages <- as.numeric(m[2:3])
  }
  dq <- rep$derived_quants; v <- function(l) { i <- match(l, dq$Label); if (is.na(i)) NA_real_ else dq$Value[i] }
  ref <- if (is.finite(v("SSB_Btgt"))) "Btgt" else "MSY"
  list(ages = ages, target = v(paste0("SSB_", ref)) / v("SSB_Virgin"), ref = ref)
}

# series of an SS3 report: year, quant, est, lci, uci
cmp_series_ss3 <- function(rep) {
  dq <- rep$derived_quants; yrs <- (rep$startyr %||% -Inf):(rep$endyr %||% Inf)
  g <- function(p) {
    i <- grepl(paste0("^", p, "_[0-9]+$"), dq$Label); y <- as.numeric(sub(".*_", "", dq$Label[i]))
    k <- y %in% yrs; data.frame(year = y[k], cmp_lnci(dq$Value[i][k], dq$StdDev[i][k]))
  }
  b <- flacc_ss3_basis(rep); v <- function(l) dq$Value[match(l, dq$Label)]
  Bt <- v(paste0("SSB_", b$ref)); Ft <- v(paste0("annF_", b$ref))
  ssb <- g("SSB"); f <- g("F"); rec <- g("Recr")
  ts <- rep$timeseries; ts <- ts[ts$Era == "TIME", ]
  dead <- grep("^dead\\(B\\)", names(ts), value = TRUE)
  cy <- tapply(rowSums(ts[dead], na.rm = TRUE), ts$Yr, sum)
  ctch <- data.frame(year = as.numeric(names(cy)), est = as.numeric(cy), lci = NA, uci = NA)
  rt <- function(d, ref) { d[c("est", "lci", "uci")] <- d[c("est", "lci", "uci")] / ref; d }
  out <- rbind(cbind(quant = "SSB", ssb), cbind(quant = "F", f), cbind(quant = "Recruitment", rec),
               cbind(quant = "Catch", ctch[ctch$year %in% ssb$year, ]),
               cbind(quant = "B/Btgt", rt(ssb, Bt)), cbind(quant = "F/Ftgt", rt(f, Ft)))
  attr(out, "refs") <- c(Btgt = Bt, Ftgt = Ft)
  out
}

# annual series of an FLStock (iterations give the interval; FLStockR refpts give the ratios)
cmp_series_stk <- function(stk, ages = NULL, est = c("median", "first")) {
  est <- match.arg(est)
  ns <- dim(stk@stock.n)[4]; ann <- function(q, sum = TRUE) if (ns > 1) { if (sum) FLCore::seasonSums(q) else q[, , , 1] } else q
  agg <- function(q) FLCore::areaSums(FLCore::unitSums(q))
  ssb <- ann(agg(FLCore::ssb(stk)))                       # spawning in season 1, mat = 0 in the others
  rec <- ann(agg(FLCore::rec(stk)), sum = FALSE)          # recruits enter in season 1
  ctch <- ann(agg(FLCore::catch(stk)))
  Fb <- function(st) ann(FLCore::areaMeans(FLCore::unitMeans(FLCore::fbar(st))))   # seasonal F add up to the annual (Z - M)
  fo <- Fb(stk)                                           # on the stock's own ages, as its Ftgt
  if (!is.null(ages)) FLCore::range(stk, c("minfbar", "maxfbar")) <- ages
  fb <- Fb(stk)
  long <- function(q, nm) {
    a <- matrix(as.numeric(q), nrow = dim(q)[2]); y <- as.numeric(dimnames(q)[[2]])
    e <- if (est == "first" || ncol(a) == 1) a[, 1] else apply(a, 1, stats::median)
    ci <- if (ncol(a) > 1) t(apply(a, 1, stats::quantile, c(0.025, 0.975), na.rm = TRUE)) else cbind(NA, NA)
    data.frame(quant = nm, year = y, est = e, lci = ci[, 1], uci = ci[, 2])
  }
  out <- rbind(long(ssb, "SSB"), long(fb, "F"), long(rec, "Recruitment"), long(ctch, "Catch"))
  if (methods::is(stk, "FLStockR") && all(c("Btgt", "Ftgt") %in% dimnames(stk@refpts)$params)) {
    rp <- stk@refpts; ni <- dim(ssb)[6]
    per <- function(q, nm) { r <- as.numeric(rp[nm, ]); q / FLCore::FLQuant(rep(r, each = dim(q)[2]), dimnames = dimnames(q)) }
    if (dim(rp)[2] == ni) out <- rbind(out, long(per(ssb, "Btgt"), "B/Btgt"), long(per(fo, "Ftgt"), "F/Ftgt"))
    else { m <- FLCore::iterMedians(rp)
      out <- rbind(out, long(ssb / as.numeric(m["Btgt"]), "B/Btgt"), long(fo / as.numeric(m["Ftgt"]), "F/Ftgt")) }
  }
  out
}

# series of a fit: as its FLStockR (MLE, F on the given ages), with intervals from the sdreport
cmp_series_fit <- function(fit, ages = NULL, target = NULL, spinup = FALSE) {
  if (!is.null(ages)) fit$settings$fbar_range <- ages
  stk <- flacc2FLStockR(fit, nsim = 1, seasons = TRUE, target = target)
  if (!is.null(ages)) FLCore::range(stk, c("minfbar", "maxfbar")) <- ages
  out <- cmp_series_stk(stk, est = "first")
  ts <- flacc_ts(fit, spinup = TRUE)                      # log-scale CVs of SSB, F and R
  cv <- function(q) { t <- ts[ts$quant == q, ]; stats::setNames(log(t$uci / t$est) / 1.96, t$year) }
  for (k in list(c("SSB", "SSB"), c("B/Btgt", "SSB"), c("F", "F"), c("F/Ftgt", "F"), c("Recruitment", "Recruitment"))) {
    i <- out$quant == k[1]; s <- cv(k[2])[as.character(out$year[i])]
    out$lci[i] <- out$est[i] * exp(-1.96 * s); out$uci[i] <- out$est[i] * exp(1.96 * s)
  }
  if (!spinup) out <- out[!out$year %in% flacc_spinup_years(fit), ]
  out
}

#' Compare stock trajectories of FLacc fits, SS3 runs and FLStocks
#'
#' SSB, F, recruitment, catch, B/Btgt and F/Ftgt of several models on one plot (FLacc style), on the same
#' definitions:
#' * an SS3 report from `derived_quants` (SSB, recruitment and F with lognormal 95% intervals from their SD) and
#'   the dead catch from `timeseries`; Btgt and Ftgt are SS3's benchmark (`SSB_Btgt`, `annF_Btgt`, or the MSY ones).
#' * an FLacc fit through [flacc2FLStockR()] (MLE), with intervals from its `sdreport`; catch is the dead catch
#'   (landings and dead discards). When an SS3 report is in `x`, F is on SS3's basis (Z - M averaged over SS3's
#'   ages, [flacc_ss3_basis()]) and the target is SS3's (e.g. Btgt = 0.3 SSB0 and Ftgt the F that gives it);
#'   otherwise F is FLacc's Fbar and the target MSY.
#' * an `FLStock` / `FLStockR` as it is (annual or seasonal; units and areas summed): median and 95% range over
#'   iterations; B/Btgt and F/Ftgt from `refpts` (`Btgt`, `Ftgt`). With an SS3 report in `x`, F is `fbar()` over
#'   SS3's ages, while F/Ftgt stays on the stock's own Fbar ages, on which its `Ftgt` is defined. Use
#'   `flacc2FLStockR(fit, target = )` with SS3's target to compare B/Btgt and F/Ftgt against SS3's benchmark.
#' @param x named list of `flacc_fit`, SS3 reports (`r4ss::SS_output()` lists, or [flacc2ss3rep()] output), lists
#'   with an element `rep` (retro runs), `FLStock` / `FLStockR`, or paths of `.rds` files holding any of these.
#' @param type quantities: any of `"SSB"`, `"F"`, `"Recruitment"` (or `"Rec"`), `"Catch"`, `"B/Btgt"`, `"F/Ftgt"`.
#' @param colours colours by model (default FLacc colours).
#' @param ages ages for F (Z - M); default SS3's, when an SS3 report is in `x`.
#' @param target SSB/SSB0 target for the fits (`NULL`: SS3's when an SS3 report is in `x`, else MSY).
#' @param ci draw 95% intervals.
#' @param ncol columns of panels.
#' @param data return the series instead of the plot.
#' @param spinup show the spin-up years of FLacc fits before their first data year (default `FALSE`).
#' @param ... unused (backward compatibility).
#' @return A ggplot, or with `data = TRUE` a data frame `model, quant, year, est, lci, uci`.
#' @export
plot_compare_flacc <- function(x, type = c("SSB", "F", "Recruitment", "Catch", "B/Btgt", "F/Ftgt"), colours = NULL,
                               ages = NULL, target = NULL, ci = TRUE, ncol = NULL, data = FALSE, spinup = FALSE, ...) {
  if (is.null(names(x)) || any(names(x) == "")) stop("x must be a named list")
  type[type == "Rec"] <- "Recruitment"
  x <- lapply(x, cmp_read)
  s3 <- Filter(cmp_is_ss3, x)
  if (length(s3)) { b <- flacc_ss3_basis(s3[[1]]); ages <- ages %||% b$ages; target <- target %||% b$target }
  d <- do.call(rbind, lapply(names(x), function(n) {
    m <- x[[n]]
    o <- if (cmp_is_ss3(m)) cmp_series_ss3(m) else if (cmp_is_fit(m)) cmp_series_fit(m, ages, target, spinup) else cmp_series_stk(m, ages)
    cbind(model = n, o)
  }))
  d <- d[d$quant %in% type, ]
  if (data) return(d)
  d$quant <- factor(d$quant, levels = type); d$model <- factor(d$model, levels = names(x))
  cols <- if (is.null(colours)) stats::setNames(flacc_cols(length(x)), names(x)) else stats::setNames(rep_len(colours, length(x)), names(x))
  dr <- d[is.finite(d$lci) & is.finite(d$uci), ]
  lts <- stats::setNames(rep_len(c("solid", "22", "dotted", "longdash", "dotdash", "twodash"), length(x)), names(x))
  p <- ggplot2::ggplot(d, ggplot2::aes(.data$year, .data$est, colour = .data$model, linetype = .data$model))
  if (ci && nrow(dr)) p <- p + ggplot2::geom_ribbon(data = dr, ggplot2::aes(ymin = .data$lci, ymax = .data$uci, fill = .data$model),
                                                    colour = NA, alpha = 0.15)
  hl <- intersect(c("B/Btgt", "F/Ftgt"), type)
  if (length(hl)) p <- p + ggplot2::geom_hline(data = data.frame(quant = factor(hl, levels = type), y = 1),
                                               ggplot2::aes(yintercept = .data$y), colour = "darkgreen", linetype = 2, linewidth = 0.5)
  p + ggplot2::geom_line(linewidth = 0.7) + ggplot2::scale_colour_manual(values = cols) +
    ggplot2::scale_fill_manual(values = cols) + ggplot2::scale_linetype_manual(values = lts) +
    ggplot2::scale_y_continuous(labels = cmp_lab) +
    ggplot2::facet_wrap(~quant, scales = "free_y", ncol = ncol) + scale_x_year_flacc() + ggplot2::expand_limits(y = 0) +
    ggplot2::labs(x = "Year", y = NULL, colour = NULL, fill = NULL, linetype = NULL) + theme_flacc() + ggplot2::theme(legend.position = "top")
}

# area series from an SS3-style timeseries: Yr, Area, SSB, Biomass, Recruitment, Catch
cmp_area_ts <- function(ts) {
  ts <- ts[ts$Era == "TIME", ]; dead <- grep("^dead\\(B\\)", names(ts), value = TRUE)
  s1 <- ts$Seas == min(ts$Seas)
  k <- list(ts$Yr, ts$Area)
  f <- function(v, sub = rep(TRUE, nrow(ts))) { a <- tapply(v[sub], lapply(k, `[`, sub), sum, na.rm = TRUE)
    data.frame(year = as.numeric(rownames(a))[row(a)], area = colnames(a)[col(a)], est = as.numeric(a)) }
  rbind(cbind(quant = "SSB", f(ts$SpawnBio)), cbind(quant = "Biomass", f(ts$Bio_all, s1)),
        cbind(quant = "Recruitment", f(ts$Recruit_0)), cbind(quant = "Catch", f(rowSums(ts[dead], na.rm = TRUE))))
}

# area series from an FLStock with areas (units summed; seasonal stocks as in cmp_series_stk)
cmp_area_stk <- function(stk) {
  if (dim(stk@stock.n)[5] < 2) stop("the FLStock has no areas")
  ns <- dim(stk@stock.n)[4]; ann <- function(q, sum = TRUE) if (ns > 1) { if (sum) FLCore::seasonSums(q) else q[, , , 1] } else q
  u <- function(q) FLCore::iterMedians(FLCore::unitSums(q))
  long <- function(q, nm) { a <- matrix(as.numeric(q), nrow = dim(q)[2])
    data.frame(quant = nm, year = as.numeric(dimnames(q)[[2]])[row(a)], area = dimnames(q)[[5]][col(a)], est = as.numeric(a)) }
  rbind(long(ann(u(FLCore::ssb(stk))), "SSB"), long(ann(u(FLCore::stock(stk)), FALSE), "Biomass"),
        long(ann(u(FLCore::rec(stk)), FALSE), "Recruitment"), long(ann(u(FLCore::catch(stk))), "Catch"))
}

#' Stock dynamics by area
#'
#' SSB, total biomass (start of the year), recruitment and dead catch by area, for a spatial FLacc fit (through
#' [flacc2ss3rep()]), an SS3 report or an `FLStock` with areas; several models are compared in colour, one panel
#' column per area. With `share = TRUE`, each area's share of the total.
#' @param x a `flacc_fit`, SS3 report or `FLStock`, or a named list of them.
#' @param type quantities: any of `"SSB"`, `"Biomass"`, `"Recruitment"`, `"Catch"`.
#' @param share plot the share of each area instead of the values.
#' @param areas optional area names (in the order of the model's areas).
#' @param colours colours by model, or by area for a single model.
#' @param data return the series instead of the plot.
#' @return A ggplot, or with `data = TRUE` a data frame `model, quant, year, area, est`.
#' @export
plot_area_flacc <- function(x, type = c("SSB", "Biomass", "Recruitment", "Catch"), share = FALSE, areas = NULL,
                            colours = NULL, data = FALSE) {
  if (!is.list(x) || cmp_is_fit(x) || cmp_is_ss3(x)) x <- list(model = x)
  if (methods::is(x, "FLStock")) x <- list(model = x)
  if (is.null(names(x)) || any(names(x) == "")) stop("x must be a named list")
  x <- lapply(x, cmp_read)
  d <- do.call(rbind, lapply(names(x), function(n) {
    m <- x[[n]]
    o <- if (methods::is(m, "FLStock")) cmp_area_stk(m) else cmp_area_ts((if (cmp_is_fit(m)) flacc2ss3rep(m) else m)$timeseries)
    cbind(model = n, o)
  }))
  d <- d[d$quant %in% type, ]
  if (!is.null(areas)) d$area <- factor(d$area, labels = areas) else d$area <- factor(d$area)
  if (share) { tot <- stats::ave(d$est, d$model, d$quant, d$year, FUN = sum); d$est <- d$est / tot }
  if (data) return(d)
  d$quant <- factor(d$quant, levels = type); d$model <- factor(d$model, levels = names(x))
  ylab <- if (share) "share of total" else NULL
  if (length(x) == 1) {
    cols <- if (is.null(colours)) flacc_gear_cols(levels(d$area)) else stats::setNames(rep_len(colours, nlevels(d$area)), levels(d$area))
    p <- ggplot2::ggplot(d, ggplot2::aes(.data$year, .data$est, colour = .data$area)) + ggplot2::geom_line(linewidth = 0.7) +
      ggplot2::scale_colour_manual(values = cols) + ggplot2::facet_wrap(~quant, scales = "free_y") +
      ggplot2::labs(x = "Year", y = ylab, colour = "Area")
  } else {
    cols <- if (is.null(colours)) stats::setNames(flacc_cols(length(x)), names(x)) else stats::setNames(rep_len(colours, length(x)), names(x))
    p <- ggplot2::ggplot(d, ggplot2::aes(.data$year, .data$est, colour = .data$model, linetype = .data$model)) +
      ggplot2::geom_line(linewidth = 0.7) + ggplot2::scale_colour_manual(values = cols) +
      ggplot2::scale_linetype_manual(values = stats::setNames(rep_len(c("solid", "22", "dotted", "longdash"), length(x)), names(x))) +
      ggplot2::facet_grid(quant ~ area, scales = "free_y", labeller = ggplot2::labeller(area = function(a) paste("Area", a))) +
      ggplot2::labs(x = "Year", y = ylab, colour = NULL, linetype = NULL)
  }
  if (!share) p <- p + ggplot2::scale_y_continuous(labels = cmp_lab)
  p + scale_x_year_flacc() + ggplot2::expand_limits(y = 0) + theme_flacc() + ggplot2::theme(legend.position = "top")
}

#' Observed and fitted discards
#'
#' Observed discards (points) and FLacc's fit (line) by fleet, summed over seasons, for a retention model. An SS3
#' report (`discard` table) can be added for comparison.
#' @param fit a `flacc_fit` with retention.
#' @param ss3 optional SS3 report, drawn as a dashed line.
#' @param colour line colour of the fit.
#' @return A ggplot.
#' @export
plot_discards_flacc <- function(fit, ss3 = NULL, colour = "firebrick") {
  rp <- flacc2ss3rep(fit)
  if (is.null(rp$discard) || !nrow(rp$discard)) stop("the fit has no discard data")
  agg <- function(dd, m) { a <- stats::aggregate(cbind(obs = dd$Obs, exp = dd$Exp), list(fleet = dd$Fleet_Name, year = dd$Yr), sum)
    cbind(model = m, a) }
  d <- agg(rp$discard, "FLacc")
  p <- ggplot2::ggplot(d, ggplot2::aes(.data$year)) + ggplot2::geom_point(ggplot2::aes(y = .data$obs), size = 0.9) +
    ggplot2::geom_line(ggplot2::aes(y = .data$exp), colour = colour, linewidth = 0.7)
  if (!is.null(ss3) && !is.null(ss3$discard)) {
    d3 <- agg(ss3$discard, "SS3"); d3 <- d3[d3$fleet %in% d$fleet, ]
    p <- p + ggplot2::geom_line(data = d3, ggplot2::aes(y = .data$exp), colour = "dodgerblue3", linetype = 2, linewidth = 0.6)
  }
  p + ggplot2::facet_wrap(~fleet, scales = "free_y") + scale_x_year_flacc() + ggplot2::expand_limits(y = 0) +
    ggplot2::labs(x = "Year", y = "Discards (t)", subtitle = if (!is.null(ss3)) "points: observed; line: FLacc; dashed: SS3") +
    theme_flacc()
}
