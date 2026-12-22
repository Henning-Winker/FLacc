# Plots of the observations as FLR objects (catch, length compositions as ridges with life-history lines), the
# growth-type groups (FLicc's plot_growth() for FLacc) and the vulnerable biomass by gear with the indices scaled to it.

# FLQuant -> long data frame (without FLCore attached, as.data.frame would dispatch to the array method)
flq_df <- function(q) {
  dn <- dimnames(q); g <- expand.grid(dn, stringsAsFactors = FALSE)
  g$data <- as.vector(q@.Data); g
}

# ---------------------------------------------------------------------------------------------------------------------
# gradient colours (years, surfaces): one option for all FLacc plots, default "viridis"
# ---------------------------------------------------------------------------------------------------------------------

#' Gradient colours of FLacc plots
#'
#' All FLacc plots with a colour gradient (years in the 3-D waterfalls and time-varying selectivity, heat maps and
#' surfaces) take `option`; by default it is `getOption("flacc.gradient", "viridis")`, so `options(flacc.gradient =
#' "viridis")` changes every plot at once and `plot_...(..., option = "grey")` one plot.
#' Options: `"viridis"` (default), `"plasma"` (purple to orange), `"magma"`, `"inferno"`, `"cividis"` (viridis family),
#' `"grey"` (light grey to black), `"blue"` (light to dark blue), `"black"` (lines all black) and `"decade"` (r4ss
#' colours by decade; waterfalls only, otherwise as `"viridis"`).
#' @param n number of colours.
#' @param option gradient option (see above); `NULL` uses `getOption("flacc.gradient", "viridis")`.
#' @param lines `TRUE` for coloured lines on white (the light yellow end of the viridis family is cut off).
#' @return `flacc_gradient()`: a vector of `n` colours; `flacc_gradient_options`: the options.
#' @export
flacc_gradient <- function(n, option = NULL, lines = FALSE) {
  option <- flacc_grad_option(option)
  if (option %in% c("plasma", "viridis", "magma", "inferno", "cividis", "decade")) {
    o <- if (option == "decade") "viridis" else option
    end <- if (!lines) 1 else switch(o, plasma = 0.8, viridis = 0.9, magma = 0.85, inferno = 0.85, cividis = 0.9)
    if (requireNamespace("viridisLite", quietly = TRUE)) return(viridisLite::viridis(n, option = o, end = end))
    return(grDevices::hcl.colors(n, switch(o, magma = "Inferno", cividis = "Cividis", tools::toTitleCase(o))))
  }
  switch(option, grey = grDevices::colorRampPalette(c("grey80", "black"))(n), blue = grDevices::colorRampPalette(c("#C6DBEF", "#08306B"))(n),
         black = rep("black", n))
}
#' @rdname flacc_gradient
#' @export
flacc_gradient_options <- c("viridis", "plasma", "magma", "inferno", "cividis", "grey", "blue", "black", "decade")

flacc_grad_option <- function(option = NULL) {
  option <- option %||% getOption("flacc.gradient", "viridis")
  if (!option %in% flacc_gradient_options) stop("option must be one of ", paste(flacc_gradient_options, collapse = ", "))
  option
}
flacc_scale_grad <- function(aes = c("colour", "fill"), option = NULL, name = NULL, lines = aes == "colour", ...) {
  aes <- match.arg(aes); cl <- flacc_gradient(100, option, lines)
  if (aes == "colour") ggplot2::scale_colour_gradientn(colours = cl, name = name, ...) else ggplot2::scale_fill_gradientn(colours = cl, name = name, ...)
}

# r4ss colours (rich.colors.short) and ss3diags' sscol(): contrasting blue - green - yellow - red
flacc_rich_colors <- function(n, alpha = 1) {
  x <- seq(0, 1, length.out = n)
  r <- 1 / (1 + exp(20 - 35 * x)); g <- pmin(pmax(0, -0.8 + 6 * x - 5 * x^2), 1)
  b <- stats::dnorm(x, 0.25, 0.15) / max(stats::dnorm(x, 0.25, 0.15))
  grDevices::rgb(r, g, b, alpha = alpha)
}
flacc_sscol <- function(n, alpha = 1, contrast = TRUE) {
  if (n == 1) return(grDevices::adjustcolor("blue", alpha))
  if (n == 2) return(grDevices::adjustcolor(c("blue", "red"), alpha))
  if (n == 3) return(grDevices::adjustcolor(c("blue", "darkgreen", "red"), alpha))
  cl <- flacc_rich_colors(n + 1)[-1]
  if (!contrast || n < 5) return(grDevices::adjustcolor(cl, alpha))
  # contrast between neighbours (r4ss palette interleaved: 1, k+1, 2, k+2, ...) and light yellows darkened
  k <- ceiling(n / 2); o <- as.vector(rbind(seq_len(k), k + seq_len(k)))[seq_len(2 * k)]; o <- o[o <= n]
  cl <- cl[o]
  rgb <- grDevices::col2rgb(cl) / 255; lum <- colSums(rgb * c(0.299, 0.587, 0.114))
  dk <- lum > 0.6; rgb[, dk] <- rgb[, dk] * (0.6 / lum[dk])
  grDevices::adjustcolor(grDevices::rgb(rgb[1, ], rgb[2, ], rgb[3, ]), alpha)
}

# one colour per gear (r4ss palette)
flacc_gear_cols <- function(gears) stats::setNames(flacc_sscol(length(gears)), gears)

# fitted (or input) growth of sex sx: linf, k, t0, CV, two-phase and Richards/Schnute shape, mean length function
flacc_grw <- function(fit, sx = 1, r = fit$report) {
  s <- fit$setup; g0 <- s$growth0[[sx]]
  rv <- function(nm, d) { v <- r[[nm]]; if (!is.null(v) && length(v) >= sx) as.numeric(v[sx]) else d }
  G <- list(linf = rv("linf", g0[["linf"]]), k = rv("k", g0[["k"]]), t0 = rv("t0", g0[["t0"]]), cv1 = rv("cvl", g0[["cv"]]),
            cv2 = rv("cvl2", if ("cv2" %in% names(g0)) g0[["cv2"]] else g0[["cv"]]))
  G$k2 <- if (!is.null(r$k2) && length(r$k2) >= sx) as.numeric(r$k2[sx]) else NULL
  G$a2 <- if (!is.null(r$a2) && length(r$a2) >= sx) as.numeric(r$a2[sx]) else Inf
  G$linf2 <- if (!is.null(r$linf2) && length(r$linf2) >= sx) as.numeric(r$linf2[sx]) else G$linf
  G$p <- if (isTRUE(s$use_rp) && length(r$rp_rep) >= sx) as.numeric(r$rp_rep[sx]) else NULL
  G$ps <- if (!is.null(G$p)) sign(G$p) else 1
  G$L <- function(a, linf = G$linf) as.numeric(vb_mu(a, linf, G$k, G$t0, G$k2, G$a2, if (identical(linf, G$linf)) G$linf2 else linf * G$linf2 / G$linf, G$p, G$ps))
  G$cv <- function(a) as.numeric(cv_at_age(a, G$linf, G$k, G$t0, G$cv1, G$cv2, s$cvp, G$k2, G$a2, G$linf2, G$p, G$ps))
  G
}

# setup-like object for data (no fit): the model's growth inputs and growth-type groups
flacc_as_fitlike <- function(x, settings = list()) {
  if (inherits(x, "flacc_fit") || (!is.null(x$setup) && !is.null(x$data))) return(x)
  d <- flacc_data_of(x)
  list(data = d, setup = flacc_setup(d, do.call(flacc_settings, settings)), report = list(), settings = settings)
}

#' Life-history parameters of FLacc data or a fit
#'
#' `FLPar` by sex with `linf`, `k`, `t0` (the fitted growth for a fit, von Bertalanffy form), `L50`, `L95` and the
#' mean adult M, for the ridge and growth plots.
#' @param x a `flacc_fit` or FLacc data.
#' @return a named list of `FLPar` (`F`, `M`, or one element for one sex).
#' @export
flacc_lhpar <- function(x) {
  fl <- flacc_as_fitlike(x); b <- fl$data$biol; sx <- b$sexes %||% "unique"
  stats::setNames(lapply(seq_along(sx), function(i) {
    bs <- if (length(sx) > 1) b$bs[[i]] else b; G <- flacc_grw(fl, i)
    FLCore::FLPar(linf = G$linf, k = G$k, t0 = G$t0, L50 = bs$L50 %||% b$L50 %||% NA, L95 = bs$L95 %||% b$L95 %||% NA,
                  M = mean(utils::tail(bs$M_a %||% b$M_a, max(1, length(b$ages) %/% 2))))
  }), sx)
}

# FLQuants of catch / length compositions from a fit, data or FLR objects
flacc_flq_of <- function(x, what = c("catch", "lencomp")) {
  what <- match.arg(what)
  if (inherits(x, "FLQuant")) return(FLCore::FLQuants(stats::setNames(list(x), what)))
  if (inherits(x, c("FLQuants")) || (is.list(x) && length(x) && all(vapply(x, inherits, TRUE, "FLQuant")))) return(FLCore::FLQuants(x))
  flacc_obs_flr(x)[[what]]
}

#' Catch by fleet from FLR objects
#'
#' @param x `FLQuants` of catch by fleet (as `flacc_obs_flr()$catch`), or a `flacc_fit` / FLacc data.
#' @param type `"stack"` (bars), `"line"` or `"share"` (proportions by fleet).
#' @param seasons show seasons as facets (when the catch has seasons); otherwise summed.
#' @return a ggplot.
#' @export
plot_catch_flr <- function(x, type = c("stack", "line", "share"), seasons = FALSE) {
  type <- match.arg(type); cq <- flacc_flq_of(x, "catch")
  df <- do.call(rbind, lapply(names(cq), function(g) {
    q <- FLCore::unitSums(FLCore::areaSums(cq[[g]]))
    if (!seasons) q <- FLCore::seasonSums(q)
    z <- flq_df(FLCore::iter(q, 1)); z$fleet <- g; z
  }))
  df$fleet <- factor(df$fleet, levels = names(cq)); df$year <- as.numeric(as.character(df$year))
  cols <- flacc_gear_cols(names(cq))
  p <- ggplot2::ggplot(df, ggplot2::aes(.data$year, .data$data, fill = .data$fleet, colour = .data$fleet))
  p <- p + switch(type, stack = ggplot2::geom_col(colour = NA, width = 0.9),
                  share = ggplot2::geom_col(position = "fill", colour = NA, width = 0.9),
                  line = ggplot2::geom_line(linewidth = 0.8))
  if (seasons && length(unique(df$season)) > 1) p <- p + ggplot2::facet_wrap(~season, labeller = ggplot2::label_both)
  p + ggplot2::scale_fill_manual(values = cols) + ggplot2::scale_colour_manual(values = cols) +
    ggplot2::labs(x = NULL, y = if (type == "share") "Share of catch" else "Catch", fill = NULL, colour = NULL) +
    ggplot2::theme_bw() + ggplot2::theme(panel.grid.minor = ggplot2::element_blank(), legend.position = "bottom")
}

#' Length compositions as ridges along the time axis, with life-history lines
#'
#' Each year's (and season's) length composition as a ridge, one panel per gear (and sex), so that modes can be
#' followed over time, as FLicc's `flicc_ridgeplot()` and FLRef's `plot_lfd_ridgeline()`, for FLacc's sexed and
#' seasonal FLR length data (seasons are placed within the year). One panel per gear, and per sex for sexed gears.
#' With `lhpar`: Linf (dashed) and L50 (dotted), by sex for sexed panels (unsexed panels take the first sex), and
#' optionally cohort lines; the largest fish of each panel is marked (solid blue).
#' @param x `FLQuants` of numbers at length by gear (as `flacc_obs_flr()$lencomp`; length classes by their lower
#'   bound, unit = sex, seasons allowed), an `FLQuant`, or a `flacc_fit` / FLacc data.
#' @param lhpar `NULL`, `TRUE` (from `x` with [flacc_lhpar()], needs a fit or data), an `FLPar` (`linf`, `k`, optional
#'   `t0`, `L50`) or a list of `FLPar` by sex (`F`, `M`).
#' @param sex `"facet"` (rows F / M for sexed gears) or `"sum"`.
#' @param cohorts draw von Bertalanffy cohort lines (needs `lhpar` with `linf` and `k`; default `FALSE`).
#' @param lmax mark the largest observed fish of each panel.
#' @param scale ridge height as a fraction of the time step.
#' @param gears gears to show (default all).
#' @param ncol panel columns (default one row).
#' @return a ggplot.
#' @export
plot_lfd_ridges <- function(x, lhpar = NULL, sex = c("facet", "sum"), cohorts = FALSE, lmax = TRUE,
                            scale = 0.9, gears = NULL, ncol = NULL) {
  sex <- match.arg(sex); lq <- flacc_flq_of(x, "lencomp")
  if (isTRUE(lhpar)) lhpar <- flacc_lhpar(x)
  if (inherits(lhpar, "FLPar")) lhpar <- list(all = lhpar)
  gears <- gears %||% names(lq); cols <- flacc_gear_cols(names(lq))
  df <- do.call(rbind, lapply(gears, function(g) {
    q <- FLCore::areaSums(FLCore::iter(lq[[g]], 1))
    if (sex == "sum") q <- FLCore::unitSums(q)
    L <- as.numeric(dimnames(q)[[1]]); bw <- c(diff(L), utils::tail(diff(L), 1))
    z <- flq_df(q); z$len <- as.numeric(as.character(z[[1]])); z$len <- z$len + bw[match(z$len, L)] / 2
    nse <- dim(q)[4]; si <- if (nse > 1) as.numeric(as.character(z$season)) else 1
    z$t <- as.numeric(as.character(z$year)) + (si - 1) / nse
    z$gear <- g; z$sex <- as.character(z$unit); z$sex[z$sex == "unique"] <- if (sex == "sum") "all" else "unsexed"
    z$step <- 1 / nse
    z[, c("gear", "sex", "t", "len", "data", "step")]
  }))
  df$data[!is.finite(df$data)] <- 0
  mx <- stats::ave(df$data, df$gear, df$sex, df$t, FUN = max)
  df <- df[mx > 0, ]; mx <- mx[mx > 0]; df$mx <- mx
  df$dens <- df$data / mx * scale * df$step
  # the largest fish of each panel before trimming; then each ridge only where it is above 1% of its peak at its ends
  # (thin tails draw as hairlines)
  df$panel <- ifelse(df$sex %in% c("F", "M"), paste(df$gear, df$sex, sep = ": "), df$gear)
  lm0 <- stats::aggregate(len ~ panel, data = df[df$data > 0, ], FUN = max)
  rg <- interaction(df$gear, df$sex, df$t, drop = TRUE); big <- df$data > 0.002 * mx
  lo <- stats::ave(ifelse(big, df$len, Inf), rg, FUN = min); hi <- stats::ave(ifelse(big, df$len, -Inf), rg, FUN = max)
  df <- df[df$len >= lo & df$len <= hi, ]
  df$dens[df$data <= 0.002 * df$mx] <- NA        # break ridges at (near-)empty bins: no hairline ribbons
  df$panel <- ifelse(df$sex %in% c("F", "M"), paste(df$gear, df$sex, sep = ": "), df$gear)
  df$grp <- interaction(df$gear, df$sex, df$t, drop = TRUE); df <- df[order(df$grp, df$len), ]
  df$gear <- factor(df$gear, levels = gears)
  p <- ggplot2::ggplot(df) +
    ggplot2::geom_ribbon(ggplot2::aes(x = .data$len, ymin = .data$t, ymax = .data$t + .data$dens, group = .data$grp, fill = .data$gear),
                         alpha = 0.75, colour = NA, na.rm = TRUE) +
    ggplot2::geom_line(ggplot2::aes(x = .data$len, y = .data$t + .data$dens, group = .data$grp), colour = "grey30", linewidth = 0.15, na.rm = TRUE) +
    ggplot2::scale_fill_manual(values = cols, guide = "none") + ggplot2::coord_flip() +
    ggplot2::labs(x = "Length (cm)", y = "Year") + ggplot2::theme_bw() +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank(), legend.position = "bottom")
  pl <- unique(df[order(match(df$gear, gears), df$sex), "panel"]); df$panel <- factor(df$panel, levels = pl)
  p <- p + if (is.null(ncol)) ggplot2::facet_wrap(~panel, nrow = 1) else ggplot2::facet_wrap(~panel, ncol = ncol)
  pan <- unique(df[, c("gear", "sex", "panel")])
  lh_of <- function(sx) { if (is.null(lhpar)) return(NULL); v <- lhpar[[if (sx %in% names(lhpar)) sx else 1]]
    stats::setNames(as.numeric(v[, 1]), dimnames(v)$params) }
  if (isTRUE(lmax)) {
    lm <- lm0; lm$panel <- factor(lm$panel, levels = pl)
    p <- p + ggplot2::geom_vline(data = lm, ggplot2::aes(xintercept = .data$len), colour = "#2166AC", linewidth = 0.4)
  }
  if (!is.null(lhpar)) {
    rl <- do.call(rbind, lapply(seq_len(nrow(pan)), function(i) { v <- lh_of(pan$sex[i])
      data.frame(panel = pan$panel[i], L = c(v["linf"], v["L50"]), what = c("Linf", "L50")) }))
    rl <- rl[is.finite(rl$L), ]; rl$panel <- factor(rl$panel, levels = pl)
    p <- p + ggplot2::geom_vline(data = rl, ggplot2::aes(xintercept = .data$L, linetype = .data$what), colour = "grey15", linewidth = 0.4) +
      ggplot2::scale_linetype_manual(values = c(L50 = 3, Linf = 2), name = NULL)
    if (isTRUE(cohorts)) {
      tr <- range(df$t) + c(0, 1)
      co <- do.call(rbind, lapply(seq_len(nrow(pan)), function(i) {
        v <- lh_of(pan$sex[i]); if (!all(c("linf", "k") %in% names(v))) return(NULL)
        t0 <- if ("t0" %in% names(v) && is.finite(v["t0"])) v[["t0"]] else 0
        ages <- seq(0, t0 - log(0.05) / v[["k"]], by = 0.05)
        lr <- range(df$len[df$gear == pan$gear[i] & df$sex == pan$sex[i]])
        z <- do.call(rbind, lapply(seq(floor(tr[1] - max(ages)), ceiling(tr[2])), function(cy)
          data.frame(t = cy + ages, L = v[["linf"]] * (1 - exp(-v[["k"]] * (ages - t0))), cohort = cy)))
        z <- z[z$t >= tr[1] & z$t <= tr[2] & z$L >= lr[1] & z$L <= lr[2], ]
        if (nrow(z)) cbind(panel = pan$panel[i], z)
      }))
      if (!is.null(co) && nrow(co)) {
        co$panel <- factor(co$panel, levels = pl)
        p <- p + ggplot2::geom_line(data = co, ggplot2::aes(x = .data$L, y = .data$t, group = .data$cohort), colour = "grey40",
                                    linetype = 2, linewidth = 0.25)
      }
    }
  }
  p
}

#' Growth-type groups of a FLacc model
#'
#' The mean length at age of each growth-type group (FLicc's `plot_growth()`, Hordyk et al. 2015, Fig. 1), for the
#' fitted growth of a FLacc model (von Bertalanffy, two-phase or Richards/Schnute) or its inputs, by sex: one curve
#' per group (shade = share of recruits), the band of length at age within groups (+/- 1.96 SD) and reference lines:
#' Linf, the Linf of the largest group, L50 and the largest observed fish of each gear (gear colours). Fish above the
#' largest group's band are hard for the model to produce.
#' @param x a `flacc_fit` or FLacc data (with `settings` for its growth-type groups).
#' @param sex `"both"` (panels), `"F"` or `"M"`.
#' @param lfd optional `FLQuants` of length compositions for the largest fish (default: the data's).
#' @param maxage oldest age shown (default the plus group).
#' @param settings FLacc settings for data (`ngtg`, `maxsd`, ...).
#' @return a ggplot.
#' @export
plot_gtg_flacc <- function(x, sex = c("both", "F", "M"), lfd = NULL, maxage = NULL, settings = list()) {
  sex <- match.arg(sex); fl <- flacc_as_fitlike(x, settings); s <- fl$setup; b <- fl$data$biol
  sx_all <- b$sexes %||% "unique"; ii <- if (sex == "both" || length(sx_all) == 1) seq_along(sx_all) else match(sex, sx_all)
  maxage <- maxage %||% max(b$ages); age <- seq(0, maxage + 1, length.out = 200)
  gt <- s$gtgs[[1]] %||% s$gtg
  cur <- do.call(rbind, lapply(ii, function(i) { G <- flacc_grw(fl, i); g <- s$gtgs[[i]] %||% gt
    cvb <- G$cv(age) * sqrt(max(1 - s$rho^2, 0))
    do.call(rbind, lapply(seq_len(g$n), function(k) {
      Lg <- G$L(age, G$linf * (1 + cvb * g$z[k]))
      data.frame(sex = sx_all[i], group = k, age = age, L = Lg, lo = Lg * (1 - 1.96 * s$rho * G$cv(age)),
                 hi = Lg * (1 + 1.96 * s$rho * G$cv(age)), w = g$w[k] / max(g$w), central = k == which.min(abs(g$z))) })) }))
  lfd <- lfd %||% flacc_obs_flr(fl)$lencomp
  ref <- do.call(rbind, lapply(ii, function(i) { G <- flacc_grw(fl, i); bs <- if (length(sx_all) > 1) b$bs[[i]] else b
    top <- max(cur$hi[cur$sex == sx_all[i] & cur$group == max(cur$group[cur$sex == sx_all[i]])])
    data.frame(sex = sx_all[i], what = c("Linf", "upper band, largest group", "L50"),
               L = c(G$linf, top, bs$L50 %||% b$L50 %||% NA), col = c("black", "#D6604D", "darkgreen")) }))
  lm <- do.call(rbind, lapply(names(lfd), function(g) {
    q <- FLCore::areaSums(FLCore::seasonSums(FLCore::iter(lfd[[g]], 1))); L <- as.numeric(dimnames(q)[[1]])
    un <- dimnames(q)$unit
    do.call(rbind, lapply(seq_along(un), function(u) { n <- apply(q@.Data[, , u, , , , drop = FALSE], 1, sum)
      if (!any(n > 0)) return(NULL)
      sxs <- if (un[u] %in% sx_all) un[u] else sx_all[ii]
      data.frame(sex = sxs, gear = g, L = max(L[n > 0]) + (if (length(L) > 1) diff(L)[1] else 1)) })) }))
  lm <- lm[lm$sex %in% sx_all[ii], ]; lm <- stats::aggregate(L ~ sex + gear, data = lm, FUN = max)
  cols <- flacc_gear_cols(names(lfd))
  p <- ggplot2::ggplot(cur, ggplot2::aes(.data$age, .data$L, group = .data$group)) +
    ggplot2::geom_ribbon(data = cur[cur$central, ], ggplot2::aes(ymin = .data$lo, ymax = .data$hi), fill = "grey85", colour = NA) +
    ggplot2::geom_line(ggplot2::aes(alpha = .data$w), colour = "grey20", linewidth = 0.5) +
    ggplot2::geom_line(data = cur[cur$central, ], colour = "black", linewidth = 1.1) +
    ggplot2::geom_hline(data = ref[is.finite(ref$L), ], ggplot2::aes(yintercept = .data$L), colour = ref$col[is.finite(ref$L)],
                        linetype = c(2, 2, 3)[match(ref$what[is.finite(ref$L)], ref$what[1:3])]) +
    ggplot2::geom_text(data = ref[is.finite(ref$L), ], ggplot2::aes(x = 0, y = .data$L, label = .data$what), inherit.aes = FALSE,
                       hjust = 0, vjust = -0.3, size = 2.8, colour = ref$col[is.finite(ref$L)]) +
    ggplot2::geom_hline(data = lm, ggplot2::aes(yintercept = .data$L, colour = .data$gear), linewidth = 0.5) +
    ggplot2::scale_colour_manual(values = cols, name = "Largest fish") + ggplot2::scale_alpha(range = c(0.25, 1), guide = "none") +
    ggplot2::labs(x = "Age (years)", y = "Length (cm)",
                  title = sprintf("Growth-type groups: %d per sex, CV of length at age %.2f-%.2f (band: within-group 95%%)",
                                  gt$n, min(G_cv <- unlist(lapply(ii, function(i) flacc_grw(fl, i)$cv1))), max(G_cv))) +
    ggplot2::theme_bw() + ggplot2::theme(panel.grid.minor = ggplot2::element_blank(), legend.position = "bottom",
                                         plot.title = ggplot2::element_text(size = 10))
  if (length(ii) > 1) p <- p + ggplot2::facet_wrap(~sex)
  p
}

# vulnerable biomass by gear and year (internal; flacc_vb() and plot_vb_flacc())
flacc_vb_df <- function(fit, gears = NULL) {
  r <- flacc_full_report(fit); s <- fit$setup; d <- fit$data; yrs <- d$years; ny <- s$ny; nse <- s$nse %||% 1
  gears <- gears %||% unique(c(d$fleets, vapply(s$idx, `[[`, "", "sel")))   # fleets and index gears
  sst <- s$sstart %||% ((seq_len(nse) - 1) / nse)
  N_at <- function(y, tau) { q <- if (nse == 1) 1 else flacc_season_of(tau, sst); as.numeric(r$Nse[[y]][[q]]) * exp(-as.numeric(r$Zse[[y]][[q]]) * (tau - sst[q])) }
  PLt <- function(t) { P <- r$PL[[s$key(t)]]; if (is.null(P)) stop("no length key at time ", t); P }
  ix_of <- function(g) { i <- unname(which(vapply(s$idx, function(z) identical(z$sel, g), TRUE))); if (length(i)) i[1] else NA }
  vb <- do.call(rbind, lapply(gears, function(g) {
    j <- match(g, d$gears); i <- ix_of(g)
    tau <- if (is.na(i)) 0.5 else s$idx[[i]]$tau
    w <- if (is.na(i)) as.numeric(r$cwt_v) else if (identical(s$idx[[i]]$units, "numbers")) 1 else as.numeric(r$wt_v)
    P <- PLt(tau)
    v <- if (!is.na(i)) exp(r$Ilog[[i]]) / as.numeric(r$q[s$sets.q[i]]) else   # index gear: exactly the model's index / q
      vapply(seq_len(ny), function(y) { sv <- as.numeric(sel_at(r, j, y))
      va <- if (length(sv) == ncol(P)) as.vector(P %*% sv) else sv           # selectivity at length (through the key) or at age
      nn <- N_at(y, tau); gk <- s$area$gmask[[j]]; if (!is.null(gk)) nn <- nn * gk   # the gear's area only
      sum(nn * va * w) }, 0)
    data.frame(gear = g, year = yrs, vb = v, index = !is.na(i), units = if (!is.na(i) && identical(s$idx[[i]]$units, "numbers")) "numbers" else "biomass")
  }))
  attr(vb, "report") <- r
  vb
}

#' Vulnerable biomass by gear, with the indices scaled to it
#'
#' Biomass vulnerable to each gear by year, one colour per gear. For a gear with an index, the model's expected index
#' divided by q (the index's sampling time, area, weights or numbers, as fitted); for the other gears at mid-year in
#' the gear's area, with catch weights. With `obs = TRUE`, each observed index divided by its catchability (q) is drawn as
#' points in the colour of its gear, with 95% intervals from its standard error, so fits and trends of the indices
#' can be read against the biomass that each fleet sees.
#' @param fit a `flacc_fit`.
#' @param gears gears to show (default: the fleets and the index gears).
#' @param obs add the scaled indices.
#' @param rel divide each curve (and its index) by its mean, to compare trends.
#' @param facet one panel per gear (default) or all in one.
#' @return a ggplot (the data as attribute `"vb_data"`).
#' @seealso [flacc_vb()] for the same values as FLQuants.
#' @export
plot_vb_flacc <- function(fit, gears = NULL, obs = TRUE, rel = FALSE, facet = TRUE) {
  d <- fit$data; s <- fit$setup; gears <- gears %||% unique(c(d$fleets, vapply(s$idx, `[[`, "", "sel"))); cols <- flacc_gear_cols(d$gears); yrs <- d$years; ny <- s$ny
  vb <- flacc_vb_df(fit, gears); r <- attr(vb, "report"); attr(vb, "report") <- NULL
  ob <- if (obs) do.call(rbind, lapply(seq_along(s$idx), function(i) { ix <- s$idx[[i]]
    if (!ix$sel %in% gears) return(NULL); q <- as.numeric(r$q[s$sets.q[i]]); ok <- !is.na(ix$obs)
    se <- (ix$se_use %||% ix$se %||% rep(0, ny))[ok]
    data.frame(gear = ix$sel, index = ix$name %||% ix$sel, year = yrs[ok], o = ix$obs[ok] / q,
               lo = ix$obs[ok] / q * exp(-1.96 * se), hi = ix$obs[ok] / q * exp(1.96 * se)) })) else NULL
  if (rel) {
    mu <- tapply(vb$vb, vb$gear, mean); vb$vb <- vb$vb / mu[vb$gear]
    if (!is.null(ob)) { k <- mu[ob$gear]; ob$o <- ob$o / k; ob$lo <- ob$lo / k; ob$hi <- ob$hi / k }
  }
  vb$gear <- factor(vb$gear, levels = gears)
  p <- ggplot2::ggplot(vb, ggplot2::aes(.data$year, .data$vb, colour = .data$gear)) + ggplot2::geom_line(linewidth = 0.8)
  if (!is.null(ob) && nrow(ob)) {
    ob$gear <- factor(ob$gear, levels = gears)
    p <- p + ggplot2::geom_linerange(data = ob, ggplot2::aes(y = .data$o, ymin = .data$lo, ymax = .data$hi), alpha = 0.6) +
      ggplot2::geom_point(data = ob, ggplot2::aes(y = .data$o), shape = 21, fill = "white", size = 1.8, stroke = 0.8)
  }
  if (facet) p <- p + ggplot2::facet_wrap(~gear, scales = "free_y")
  p <- p + ggplot2::scale_colour_manual(values = cols) + ggplot2::expand_limits(y = 0) +
    ggplot2::labs(x = NULL, y = if (rel) "Vulnerable biomass / mean" else "Vulnerable biomass", colour = NULL,
                  caption = if (obs) "Lines: vulnerable biomass (index gears at the survey time, as the expected index / q). Points: index / q, 95% interval." else NULL) +
    ggplot2::theme_bw() + ggplot2::theme(panel.grid.minor = ggplot2::element_blank(), legend.position = "bottom",
                                         plot.caption = ggplot2::element_text(hjust = 0))
  attr(p, "vb_data") <- list(vb = vb, obs = ob)
  p
}

#' Time-varying selectivity
#'
#' Selectivity at length by year for each gear (the r4ss 3-D time-varying selectivity plots, as 2-D views): curves
#' coloured by year (`type = "lines"`; gears with constant selectivity show one black curve), or a year x length heat
#' map (`type = "heat"`) where changes over time read as shifts of the colour bands, with the length at 50% (ascending,
#' white dashed) and the peak (black) marked. FLacc's selectivity is at length and shared by the sexes; the length composition
#' range of each gear is shaded in the lines view.
#' @param fit a `flacc_fit`.
#' @param gears gears to show (default: those with time-varying selectivity, or all if none).
#' @param type `"lines"`, `"heat"`, `"3d"` (a waterfall: each year's curve offset in depth, drawn back to front so that
#'   later years hide earlier ones, coloured by year) or `"persp"` (base-graphics surface shaded by selectivity, r4ss
#'   gradient colours, one panel per gear; returns `NULL` invisibly).
#' @param theta,phi viewing angles of `"persp"`.
#' @param option gradient colours (see [flacc_gradient()]; default `getOption("flacc.gradient", "viridis")`).
#' @param ... for `"3d"`: `fill`, `depth`, `height` (see [plot_waterfall_flq()]).
#' @param years optional years to show (lines: every year by default).
#' @return a ggplot.
#' @export
plot_sel_tv_flacc <- function(fit, gears = NULL, type = c("lines", "heat", "3d", "persp"), years = NULL, theta = -35, phi = 25,
                              option = NULL, ...) {
  type <- match.arg(type); option <- flacc_grad_option(option); r <- flacc_full_report(fit); d <- fit$data; L <- d$Lmid
  tv <- vapply(seq_along(d$gears), function(j) !is.null(r$sel_y) && length(r$sel_y) >= j && !is.null(r$sel_y[[j]]), TRUE)
  gears <- gears %||% (if (any(tv)) d$gears[tv] else d$gears)
  years <- years %||% d$years
  # gears with selectivity at age (SS3 age patterns): plotted against age; length and age gears not mixed
  sa <- vapply(gears, function(g) sel_is_age(d$sel_fun[[g]]), TRUE)
  if (any(sa) && !all(sa)) stop("plot gears with selectivity at length and at age separately (gears = )")
  isage <- all(sa); if (isage) L <- d$biol$ages
  xl <- if (isage) "Age" else "Length (cm)"
  df <- do.call(rbind, lapply(gears, function(g) { j <- match(g, d$gears)
    do.call(rbind, lapply(match(years, d$years), function(y) { v <- as.numeric(sel_at(r, j, y))[seq_along(L)]
      data.frame(gear = g, year = d$years[y], len = L, sel = v / max(v), tv = tv[j]) })) }))
  df$gear <- factor(df$gear, levels = gears)
  th <- ggplot2::theme_bw() + ggplot2::theme(panel.grid.minor = ggplot2::element_blank(), legend.position = "right")
  if (type == "persp") {
    op <- graphics::par(mfrow = c(1, length(gears)), mar = c(1, 1, 2, 1)); on.exit(graphics::par(op))
    for (g in gears) { z <- df[df$gear == g, ]; yy <- sort(unique(z$year))
      Z <- matrix(z$sel[order(z$year, z$len)], length(L), length(yy))
      zf <- (Z[-1, -1] + Z[-1, -ncol(Z)] + Z[-nrow(Z), -1] + Z[-nrow(Z), -ncol(Z)]) / 4
      cols <- flacc_gradient(100, option)[pmax(1, ceiling(zf * 100))]
      graphics::persp(L, yy, Z, theta = theta, phi = phi, col = cols, border = grDevices::adjustcolor("grey20", 0.25), shade = 0.3,
                      ticktype = "detailed", xlab = xl, ylab = "Year", zlab = "Selectivity", main = g, cex.axis = 0.7, expand = 0.7) }
    return(invisible(NULL))
  }
  if (type == "3d") {
    return(waterfall_gg(data.frame(panel = df$gear, year = df$year, x = df$len, v = df$sel), paste0(xl, ", years shifted in depth"),
                        "Selectivity (stacked by year)", option = option, ...))
  }
  if (type == "lines") {
    obsr <- do.call(rbind, lapply(gears, function(g) {
      o <- if (isage) { ca <- Filter(function(x) x$gear == g, d$caas); if (length(ca)) Reduce(`+`, lapply(ca, function(x) rowSums(x$obs))) else 0 * L }
           else colSums(d$comps[[g]]$obs)
      ok <- which(o > 0); if (!length(ok)) return(NULL)
      xa <- if (isage) (d$age_bins %||% L) else L
      data.frame(gear = g, lo = xa[min(ok)], hi = xa[max(ok)]) }))
    if (is.null(obsr)) obsr <- data.frame(gear = gears[1], lo = NA_real_, hi = NA_real_)
    obsr$gear <- factor(obsr$gear, levels = gears)
    p <- ggplot2::ggplot(df, ggplot2::aes(.data$len, .data$sel, group = .data$year)) +
      ggplot2::geom_rect(data = obsr, ggplot2::aes(xmin = .data$lo, xmax = .data$hi, ymin = -Inf, ymax = Inf), inherit.aes = FALSE,
                         fill = "grey92") +
      ggplot2::geom_line(data = df[df$tv, ], ggplot2::aes(colour = .data$year), linewidth = 0.5) +
      ggplot2::geom_line(data = df[!df$tv & df$year == max(df$year), ], colour = "black", linewidth = 0.8) +
      flacc_scale_grad("colour", option, "Year") +
      ggplot2::facet_wrap(~gear, scales = "free_x") + ggplot2::labs(x = xl, y = "Selectivity") + th
  } else {
    key <- do.call(rbind, lapply(split(df, list(df$gear, df$year), drop = TRUE), function(z) {
      i <- which.max(z$sel); asc <- z[seq_len(i), ]
      data.frame(gear = z$gear[1], year = z$year[1], peak = z$len[i],
                 l50 = if (any(asc$sel >= 0.5)) stats::approx(asc$sel, asc$len, 0.5, ties = "ordered")$y else NA) }))
    p <- ggplot2::ggplot(df, ggplot2::aes(.data$year, .data$len, fill = .data$sel)) + ggplot2::geom_raster() +
      ggplot2::geom_line(data = key, ggplot2::aes(.data$year, .data$peak), inherit.aes = FALSE, colour = "black", linewidth = 0.6) +
      ggplot2::geom_line(data = key, ggplot2::aes(.data$year, .data$l50), inherit.aes = FALSE, colour = "white", linewidth = 0.5, linetype = 2) +
      flacc_scale_grad("fill", option, "Selectivity") +
      ggplot2::facet_wrap(~gear, scales = "free_y") + ggplot2::labs(x = NULL, y = xl,
        caption = paste0("Black: ", tolower(sub(" .*", "", xl)), " at peak selectivity; white dashed: ", tolower(sub(" .*", "", xl)),
                         " at 50% on the ascending limb.")) + th +
      ggplot2::theme(plot.caption = ggplot2::element_text(hjust = 0))
  }
  p
}

# waterfall (pseudo 3-D) of value v over x by year, one panel per `panel`: each year's curve shifted in depth, drawn from
# the back (first year) to the front (last year) as white-filled polygons so that later years hide earlier ones
# option: gradient colours by year (flacc_gradient(); "black" all black lines, "decade" r4ss colours by decade);
# fill: polygon fill ("white", or e.g. "grey95")
waterfall_gg <- function(df, xlab, ylab, depth = 0.6, height = 1.2, label_every = NULL,
                         option = NULL, fill = "white") {
  colours <- flacc_grad_option(option)
  out <- lapply(split(df, df$panel, drop = TRUE), function(z) {
    yy <- sort(unique(z$year)); ny <- length(yy); k <- match(z$year, yy) - 1
    rx <- diff(range(z$x)); dx <- depth * rx / max(ny - 1, 1); dy <- height / max(ny - 1, 1)
    z$xs <- z$x + (ny - 1 - k) * dx; z$base <- (ny - 1 - k) * dy; z$ys <- z$v + z$base; z$ord <- k
    poly <- do.call(rbind, lapply(split(z, z$year), function(w) { w <- w[order(w$x), ]
      data.frame(panel = w$panel[1], year = w$year[1], ord = w$ord[1], x = c(w$xs, rev(w$xs)), y = c(w$ys, rev(w$base))) }))
    le <- label_every %||% max(1, ny %/% 6)
    lab <- z[z$x == min(z$x) & z$year %in% yy[unique(c(seq(1, ny, by = le), ny))], ]
    list(poly = poly, lab = data.frame(panel = lab$panel, x = lab$xs - 0.02 * rx, y = lab$base, year = lab$year))
  })
  poly <- do.call(rbind, lapply(out, `[[`, "poly")); lab <- do.call(rbind, lapply(out, `[[`, "lab"))
  poly <- poly[order(poly$panel, poly$ord), ]; poly$grp <- factor(paste(poly$panel, poly$year), levels = unique(paste(poly$panel, poly$year)))
  pl <- unique(as.character(df$panel)); poly$panel <- factor(poly$panel, levels = pl); lab$panel <- factor(lab$panel, levels = pl)
  ggplot2::ggplot(poly, ggplot2::aes(.data$x, .data$y, group = .data$grp)) +
    (if (colours == "black") ggplot2::geom_polygon(colour = "black", fill = fill, linewidth = 0.3)
     else if (colours == "decade") ggplot2::geom_polygon(ggplot2::aes(colour = factor(10 * (.data$year %/% 10))), fill = fill, linewidth = 0.35)
     else ggplot2::geom_polygon(ggplot2::aes(colour = .data$year), fill = fill, linewidth = 0.35)) +
    ggplot2::geom_text(data = lab, ggplot2::aes(.data$x, .data$y, label = .data$year), inherit.aes = FALSE, hjust = 1, size = 2.4, colour = "grey30") +
    (if (colours == "black") NULL
     else if (colours == "decade") ggplot2::scale_colour_manual(values = flacc_sscol(length(unique(10 * (poly$year %/% 10))), contrast = FALSE), name = "Decade")
     else flacc_scale_grad("colour", colours, "Year")) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0.12, 0.02))) +
    ggplot2::facet_wrap(~panel, scales = "free") +
    ggplot2::labs(x = xlab, y = ylab) + ggplot2::theme_bw() +
    ggplot2::theme(panel.grid = ggplot2::element_blank(), axis.text.y = ggplot2::element_blank(), axis.ticks.y = ggplot2::element_blank())
}

#' Compositions over time as 3-D waterfalls
#'
#' Each year's composition (numbers at length or at age) as a curve, shifted in depth year by year and drawn from the
#' back (first year) to the front (last year), so that later years hide earlier ones and year classes can be followed
#' along the diagonal; colours by year (`option`, see [flacc_gradient()]). Works for any `FLQuant` with length or age as first dimension: observed
#' length frequencies, age compositions, numbers at age.
#' @param x an `FLQuant` or (named) `FLQuants`; units, seasons and areas are summed; iteration 1.
#' @param scale `"panel"` (each panel scaled to its largest value: year-class strength is seen) or `"year"` (each year to
#'   its own maximum: the shape).
#' @param xlab,ylab axis labels.
#' @param ... passed to the internal waterfall: `option` (gradient colours by year, see [flacc_gradient()]; default
#'   `getOption("flacc.gradient", "viridis")`), `fill`, `depth`, `height`, `label_every`.
#' @return a ggplot.
#' @export
plot_waterfall_flq <- function(x, scale = c("panel", "year"), xlab = NULL, ylab = NULL, ...) {
  scale <- match.arg(scale)
  if (inherits(x, "FLQuant")) x <- FLCore::FLQuants(stats::setNames(list(x), FLCore::quant(x)))
  df <- do.call(rbind, lapply(names(x), function(nm) {
    q <- FLCore::areaSums(FLCore::seasonSums(FLCore::unitSums(FLCore::iter(x[[nm]], 1))))
    z <- flq_df(q); z$x <- as.numeric(as.character(z[[1]])); z$year <- as.numeric(as.character(z$year)); z$panel <- nm
    z$data[!is.finite(z$data)] <- 0; z[, c("panel", "year", "x", "data")]
  }))
  df$v <- if (scale == "panel") df$data / stats::ave(df$data, df$panel, FUN = max) else
    df$data / pmax(stats::ave(df$data, df$panel, df$year, FUN = max), 1e-300)
  q1 <- FLCore::quant(x[[1]])
  waterfall_gg(df, xlab %||% (if (q1 == "len") "Length (cm), years shifted in depth" else "Age, years shifted in depth"),
               ylab %||% (if (scale == "panel") "Relative numbers (stacked by year)" else "Proportion of the year's maximum (stacked by year)"), ...)
}

#' Observed lengths and numbers at age of a FLacc fit as 3-D waterfalls
#'
#' [plot_waterfall_flq()] for a fit: observed length frequencies by gear (`"lfd"`), numbers at age (`"N"`), numbers at
#' age vulnerable to the fleets' combined selectivity (`"Nvul"`: N x F at age / max F at age, by year) and mature numbers
#' at age (`"Nmat"`, N x maturity), sexes combined, from [flacc2FLStockR()], and F at age by fleet (`"Fa"`, from
#' [flacc_fa_fleet()], one panel per fleet or group) and the numbers at age vulnerable to each fleet (`"Nfleet"`: N x
#' the fleet's selectivity at age, its F at age / largest F at age). Age compositions can be added as
#' `FLQuants` through [plot_waterfall_flq()] once FLacc fits them.
#' @param fit a `flacc_fit`.
#' @param what any of `"lfd"`, `"N"`, `"Nvul"`, `"Nmat"`, `"Fa"`, `"Nfleet"`.
#' @param gears gears for `"lfd"` or fleets for `"Fa"` (default all).
#' @param groups fleet groups for `"Fa"` (see [flacc_fa_fleet()]).
#' @param ... passed to [plot_waterfall_flq()], e.g. `option = "viridis"` (see [flacc_gradient()]).
#' @param scale see [plot_waterfall_flq()].
#' @return a ggplot (patchwork of the length and age panels when both are asked for and patchwork is installed).
#' @export
plot_waterfall_flacc <- function(fit, what = c("lfd", "N", "Nvul", "Nmat"), gears = NULL, scale = c("panel", "year"), groups = NULL, ...) {
  scale <- match.arg(scale); out <- list()
  if ("lfd" %in% what) { lq <- flacc_obs_flr(fit)$lencomp; lq <- lq[gears %||% names(lq)]
    out$lfd <- plot_waterfall_flq(lq, scale = scale, ...) }
  aw <- intersect(what, c("N", "Nvul", "Nmat"))
  if (length(aw)) {
    stk <- flacc2FLStockR(fit, units = "combined", seasons = FALSE)
    n <- FLCore::stock.n(stk); ha <- FLCore::harvest(stk)@.Data
    sel <- sweep(ha, 2:6, apply(ha, 2:6, max), "/"); sel[!is.finite(sel)] <- 0
    nq <- function(a) { q <- n; q@.Data[] <- a; q }
    aq <- list(N = n, Nvul = nq(n@.Data * sel), Nmat = nq(n@.Data * FLCore::mat(stk)@.Data))
    names(aq) <- c(N = "N at age", Nvul = "Vulnerable N at age", Nmat = "Mature N at age")[names(aq)]
    out$age <- plot_waterfall_flq(FLCore::FLQuants(aq[c(N = "N at age", Nvul = "Vulnerable N at age", Nmat = "Mature N at age")[aw]]), scale = scale, ...)
  }
  if (any(c("Fa", "Nfleet") %in% what)) {
    fa_all <- flacc_fa_fleet(fit, groups = groups); if (!is.null(gears)) fa_all <- fa_all[intersect(gears, names(fa_all))]
  }
  if ("Nfleet" %in% what) {
    n <- FLCore::stock.n(flacc2FLStockR(fit, units = "combined", seasons = FALSE))
    nv <- lapply(fa_all, function(q) { a <- q@.Data; sel <- sweep(a, 2:6, apply(a, 2:6, max), "/"); sel[!is.finite(sel)] <- 0
      z <- n; z@.Data[] <- n@.Data * sel; z })
    out$Nfleet <- plot_waterfall_flq(FLCore::FLQuants(nv), scale = scale, ylab = "Numbers at age vulnerable to the fleet (stacked by year)", ...)
  }
  if ("Fa" %in% what) {
    fa <- fa_all
    out$Fa <- plot_waterfall_flq(fa, scale = scale, ylab = if (scale == "panel") "F at age (stacked by year)" else "F at age / the year's largest", ...)
  }
  if (length(out) == 1) return(out[[1]])
  if (requireNamespace("patchwork", quietly = TRUE)) patchwork::wrap_plots(out, ncol = 1) else out
}

#' Plot empirical weight at age
#'
#' Weight at age by year from [flacc_data()] `wtatage` (SS3 `wtatage.ss`): one panel each for the stock weight
#' (start of the year), the spawning output at age (maturity x fecundity) and the catch weight by fleet, one line
#' per age, coloured by age (gradient, see [flacc_gradient()]).
#' @param x a `flacc_fit` or `flacc_data`.
#' @param ages ages to show (default all from 1).
#' @param option gradient colours (default `getOption("flacc.gradient", "viridis")`).
#' @return a ggplot.
#' @export
plot_wtatage_flacc <- function(x, ages = NULL, option = NULL) {
  d <- if (inherits(x, "flacc_fit")) x$data else x
  w <- d$wtatage; if (is.null(w)) stop("no empirical weight at age in this model (flacc_data(wtatage = ))")
  long <- function(m, panel) {
    if (is.null(m)) return(NULL)
    data.frame(panel = panel, year = rep(as.numeric(rownames(m)), ncol(m)), age = rep(as.numeric(colnames(m)), each = nrow(m)),
               wt = as.vector(m))
  }
  df <- rbind(long(w$stock, "Stock weight"), long(w$spawn, "Spawning output (maturity x fecundity)"),
              do.call(rbind, lapply(names(w$catch), function(f) long(w$catch[[f]], paste("Catch weight:", f)))))
  ages <- ages %||% setdiff(unique(df$age), 0)
  df <- df[df$age %in% ages & df$year %in% d$years, ]
  df$panel <- factor(df$panel, levels = unique(df$panel))
  ggplot2::ggplot(df, ggplot2::aes(.data$year, .data$wt, group = .data$age, colour = .data$age)) +
    ggplot2::geom_line(linewidth = 0.5) + ggplot2::facet_wrap(~panel, scales = "free_y") +
    flacc_scale_grad("colour", option, "Age") +
    ggplot2::labs(x = NULL, y = "Weight (kg)") + ggplot2::theme_bw() +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank())
}
