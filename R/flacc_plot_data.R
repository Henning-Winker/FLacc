# Plots of the observed data (length compositions and indices), in the style of FLicc's
# plot_lfd(), plot_lfdn() and flicc_ridgeplot(), for FLacc data, fits or FLIndices.

flacc_data_of <- function(x) {
  if (!is.null(x$data) && !is.null(x$data$comps)) return(x$data)
  if (!is.null(x$comps)) return(x)
  stop("x must be a flacc_fit or FLacc data (a list with comps)")
}

#' Observed length compositions in long format
#'
#' @param x A `flacc_fit` or FLacc data.
#' @param sexed Logical; for sexed compositions return females and males
#'   separately (`sex` "F", "M", plus "U" for any unsexed part); otherwise
#'   all fish combined (`sex` "all").
#' @return A data.frame with gear, year, len, sex and n (numbers in the
#'   composition, summing to the year's sample size).
#' @export
flacc_obs_lfd <- function(x, sexed = FALSE) {
  d <- flacc_data_of(x); L <- d$Lmid
  out <- list()
  for (g in names(d$comps)) {
    cp <- d$comps[[g]]
    yy <- which(rowSums(cp$obs) > 0)
    for (y in yy) {
      if (sexed && isTRUE(cp$sexed)) {
        nF <- cp$obsF[y, ]; nM <- cp$obsM[y, ]; nU <- if (!is.null(cp$obsU)) cp$obsU[y, ] else 0 * nF
        tot <- sum(nF + nM + nU); sc <- if (tot > 0) cp$n[y] / tot else 0
        out[[length(out) + 1]] <- data.frame(gear = g, year = d$years[y], len = rep(L, 3), sex = rep(c("F", "M", "U"), each = length(L)),
                                             n = sc * c(nF, nM, nU))
      } else {
        out[[length(out) + 1]] <- data.frame(gear = g, year = d$years[y], len = L, sex = "all", n = cp$obs[y, ])
      }
    }
  }
  o <- do.call(rbind, out)
  o[!(o$sex == "U" & o$n == 0), ]
}

#' Observed length compositions as FLQuants (FLicc format)
#'
#' One `FLQuant` (len x year) per gear, with unit "unique", or "F" and "M"
#' for sexed gears when `sexed = TRUE`; usable with FLicc's plot_lfd(),
#' plot_lfdn() and flicc_ridgeplot().
#' @inheritParams flacc_obs_lfd
#' @return `FLQuants`.
#' @export
flacc_lfd <- function(x, sexed = FALSE) {
  if (!requireNamespace("FLCore", quietly = TRUE)) stop("flacc_lfd() needs FLCore")
  o <- flacc_obs_lfd(x, sexed); d <- flacc_data_of(x)
  qs <- lapply(split(o, o$gear), function(z) {
    un <- if (all(z$sex == "all")) "unique" else c("F", "M")
    z <- z[z$sex %in% c(un, "all"), ]; if (identical(un, "unique")) z$sex <- "unique"
    yrs <- sort(unique(z$year)); arr <- array(0, c(length(d$Lmid), length(yrs), length(un), 1, 1, 1),
      dimnames = list(len = d$Lmid, year = yrs, unit = un, season = "all", area = "unique", iter = "1"))
    arr[cbind(match(z$len, d$Lmid), match(z$year, yrs), match(z$sex, un), 1, 1, 1)] <- z$n
    FLCore::FLQuant(arr)
  })
  FLCore::FLQuants(qs[names(d$comps)[names(d$comps) %in% names(qs)]])
}

#' Plot observed length compositions
#'
#' Bars by year (panels) and gear (colours), as FLicc's plot_lfd(). With
#' `sex = TRUE`, sexed gears are drawn as mirror plots: females above and
#' males below the zero line (unsexed part in grey above).
#' @param x A `flacc_fit` or FLacc data.
#' @param type "prop" (proportion within the year), "raw" (numbers) or
#'   "relmax" (scaled to the year's maximum).
#' @param gear Optional gears.
#' @param years Optional years.
#' @param sex Logical; mirror plot by sex for sexed gears.
#' @param ncol Number of panel columns.
#' @return A ggplot.
#' @export
plot_lfd_flacc <- function(x, type = c("prop", "raw", "relmax"), gear = NULL, years = NULL, sex = FALSE, ncol = NULL) {
  type <- match.arg(type)
  o <- flacc_obs_lfd(x, sexed = sex)
  if (!is.null(gear)) o <- o[o$gear %in% gear, ]
  if (!is.null(years)) o <- o[o$year %in% years, ]
  key <- paste(o$gear, o$year)
  o$v <- switch(type, raw = o$n, prop = o$n / ave(o$n, key, FUN = sum), relmax = o$n / ave(o$n, key, FUN = max))
  if (sex) o$v[o$sex == "M"] <- -o$v[o$sex == "M"]
  o$gear <- factor(o$gear, levels = unique(o$gear))
  ylab <- c(prop = "Proportion", raw = "Numbers", relmax = "Relative to maximum")[type]
  if (sex && any(o$sex %in% c("F", "M"))) {
    o$fill <- ifelse(o$sex == "F", "Female", ifelse(o$sex == "M", "Male", ifelse(o$sex == "U", "Unsexed", as.character(o$gear))))
    p <- ggplot2::ggplot(o, ggplot2::aes(len, v, fill = fill)) + ggplot2::geom_col(width = 1, position = "identity", alpha = 0.75) +
      ggplot2::geom_hline(yintercept = 0, linewidth = 0.3) + ggplot2::facet_grid(year ~ gear, scales = "free_x") +
      ggplot2::labs(x = "Length", y = paste(ylab, "(females above, males below)"), fill = NULL)
  } else {
    p <- ggplot2::ggplot(o, ggplot2::aes(len, v, fill = gear)) + ggplot2::geom_col(width = 1, position = "identity", alpha = 0.55) +
      ggplot2::facet_wrap(~year, ncol = ncol) + ggplot2::labs(x = "Length", y = ylab, fill = "Gear")
  }
  p + ggplot2::theme_bw() + ggplot2::theme(legend.position = "bottom", strip.text = ggplot2::element_text(size = 7),
                                           panel.grid.minor = ggplot2::element_blank())
}

#' Plot sample sizes of the length compositions
#'
#' Sample size by year and gear (bars), labelled with the number of non-empty
#' length bins, as FLicc's plot_lfdn().
#' @param x A `flacc_fit` or FLacc data.
#' @param bins Logical; label bars with the number of non-empty bins.
#' @return A ggplot.
#' @export
plot_lfdn_flacc <- function(x, bins = FALSE) {
  o <- flacc_obs_lfd(x)
  t <- do.call(rbind, lapply(split(o, list(o$gear, o$year), drop = TRUE), function(z)
    data.frame(gear = z$gear[1], year = z$year[1], n = sum(z$n), bins = sum(z$n > 0))))
  t$gear <- factor(t$gear, levels = unique(o$gear))
  p <- ggplot2::ggplot(t, ggplot2::aes(year, n)) + ggplot2::geom_col(fill = "steelblue", alpha = 0.8) +
    ggplot2::facet_wrap(~gear, scales = "free_y") + ggplot2::labs(x = NULL, y = "Sample size (input N)") + ggplot2::theme_bw()
  if (bins) p <- p + ggplot2::geom_text(ggplot2::aes(y = n, label = bins), angle = 90, hjust = 1.1, size = 2, colour = "white")
  p
}

#' Ridge plot of observed length compositions with cohort tracks
#'
#' Each year's composition scaled to its maximum, stacked by year, by gear,
#' as FLicc's flicc_ridgeplot(). Cohort tracks follow the growth of a fit
#' (or `growth`) at each gear's sampling time: solid for females (or the
#' single sex), dashed for males.
#' @param x A `flacc_fit` or FLacc data.
#' @param gear Optional gears.
#' @param growth Optional list(linf, k, t0) with one value per sex; default
#'   from the fit's report.
#' @param ages Ages to draw cohort tracks for.
#' @param cohort_by Draw every `cohort_by`-th cohort.
#' @param scale Ridge height relative to one year.
#' @param ncol Number of panel columns.
#' @return A ggplot.
#' @export
plot_ridges_flacc <- function(x, gear = NULL, growth = NULL, ages = 0:4, cohort_by = 2, scale = 0.9, ncol = NULL) {
  d <- flacc_data_of(x)
  o <- flacc_obs_lfd(x)
  if (!is.null(gear)) o <- o[o$gear %in% gear, ]
  key <- paste(o$gear, o$year); o$h <- o$n / ave(o$n, key, FUN = max)
  o$ymin <- o$year; o$ymax <- o$year + scale * o$h
  o$gear <- factor(o$gear, levels = unique(o$gear))
  if (is.null(growth) && !is.null(x$report$linf)) growth <- list(linf = x$report$linf, k = x$report$k, t0 = x$report$t0)
  p <- ggplot2::ggplot(o) +
    ggplot2::geom_ribbon(ggplot2::aes(x = len, ymin = ymin, ymax = ymax, group = interaction(gear, year)), fill = "steelblue", alpha = 0.45, colour = "grey30", linewidth = 0.15) +
    ggplot2::facet_wrap(~gear, ncol = ncol, scales = "free_x") + ggplot2::labs(x = "Length", y = "Year") + ggplot2::theme_bw()
  if (!is.null(growth)) {
    yrs <- sort(unique(o$year)); tr <- list()
    for (g in levels(o$gear)) {
      tau <- d$comps[[g]]$timing$tau %||% 0.5; tau <- mean(tau)
      gy <- sort(unique(o$year[o$gear == g]))
      for (s in seq_along(growth$linf)) for (c0 in seq(max(gy), min(gy) - max(ages), by = -cohort_by)) {
        a <- gy - c0 + tau; ok <- a >= min(ages) & a <= max(ages) + 1; yrs <- gy
        if (sum(ok) < 2) next
        Lc <- growth$linf[s] * (1 - exp(-growth$k[s] * (a[ok] - growth$t0[s])))
        tr[[length(tr) + 1]] <- data.frame(gear = g, cohort = c0, sex = c("Female", "Male")[min(s, 2)], len = pmax(Lc, 0), year = yrs[ok] + scale / 2)
      }
    }
    tr <- do.call(rbind, tr); tr$gear <- factor(tr$gear, levels = levels(o$gear))
    p <- p + ggplot2::geom_path(data = tr, ggplot2::aes(len, year, group = interaction(cohort, sex), linetype = sex), colour = "#C2185B", linewidth = 0.35, alpha = 0.8) +
      ggplot2::scale_linetype_manual(values = c(Female = "solid", Male = "dashed"), name = "Cohorts") + ggplot2::theme(legend.position = "bottom")
  }
  p
}

#' Plot observed indices
#'
#' Each index with its 95% interval (lognormal, from the SE of the log index),
#' and all indices scaled to their mean on one panel, for an FLacc fit or data,
#' or an `FLIndices` object (index and index.var = SE of the log index).
#' @param x A `flacc_fit`, FLacc data, or `FLIndices`.
#' @param standardised Logical; add a panel with all indices scaled to their mean.
#' @param fit Logical; for a fit, add the predicted index.
#' @return A ggplot (or a patchwork-free list of two ggplots when
#'   `standardised = TRUE`: `$indices` and `$standardised`).
#' @export
plot_indices_flacc <- function(x, standardised = TRUE, fit = TRUE) {
  if (methods::is(x, "FLIndices")) {
    o <- do.call(rbind, lapply(names(x), function(n) {
      ix <- x[[n]]; v <- methods::slot(ix, "index"); se <- methods::slot(ix, "index.var")
      yr <- as.numeric(dimnames(v)$year); ov <- as.vector(apply(v@.Data, 2, sum, na.rm = TRUE))
      sv <- as.vector(apply(se@.Data, 2, mean, na.rm = TRUE))
      data.frame(index = n, year = yr, obs = ifelse(ov > 0, ov, NA), se = sv, pred = NA)
    }))
  } else {
    d <- flacc_data_of(x); r <- x$report
    o <- do.call(rbind, lapply(seq_along(d$indices), function(i) {
      ix <- d$indices[[i]]
      data.frame(index = ix$name, year = d$years, obs = ix$obs, se = ix$se,
                 pred = if (fit && !is.null(r$Ilog)) exp(as.numeric(if (is.list(r$Ilog)) r$Ilog[[i]] else r$Ilog[, i])) else NA)
    }))
  }
  o <- o[!is.na(o$obs) | !is.na(o$pred), ]
  o$lo <- o$obs * exp(-1.96 * o$se); o$hi <- o$obs * exp(1.96 * o$se)
  p1 <- ggplot2::ggplot(o, ggplot2::aes(year)) +
    ggplot2::geom_linerange(ggplot2::aes(ymin = lo, ymax = hi), colour = "grey50", na.rm = TRUE) +
    ggplot2::geom_point(ggplot2::aes(y = obs), size = 1.6, na.rm = TRUE) +
    ggplot2::facet_wrap(~index, scales = "free_y") + ggplot2::labs(x = NULL, y = "Index (95% CI)") + ggplot2::theme_bw()
  if (any(!is.na(o$pred))) p1 <- p1 + ggplot2::geom_line(ggplot2::aes(y = pred), colour = "dodgerblue", linewidth = 0.7, na.rm = TRUE)
  if (!standardised) return(p1)
  o$sobs <- o$obs / ave(o$obs, o$index, FUN = function(v) mean(v, na.rm = TRUE))
  p2 <- ggplot2::ggplot(o[!is.na(o$obs), ], ggplot2::aes(year, sobs, colour = index)) + ggplot2::geom_hline(yintercept = 1, linetype = 3) +
    ggplot2::geom_line() + ggplot2::geom_point(size = 1.4) + ggplot2::labs(x = NULL, y = "Index / mean", colour = NULL) + ggplot2::theme_bw() +
    ggplot2::theme(legend.position = "bottom")
  list(indices = p1, standardised = p2)
}
