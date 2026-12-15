#' Observed and predicted sex ratio at length
#'
#' For sex-structured fits, plots the proportion of females at length in the
#' sexed length compositions (points, sized by the number of sexed fish; lines:
#' 95% binomial intervals) against the prediction (line), by gear. As FLicc's
#' `plot_sexratio()`. Several fits can be compared on one plot.
#'
#' Observed counts are the sexed proportions times the year's sexed sample size
#' (`ess_s`). With `by_year = FALSE` (default) years are pooled: observed counts
#' are summed and predicted proportions weighted by each year's sexed sample size.
#'
#' **Unsexed fish split 50:50.** Small fish that could not be sexed are often
#' split equally between the sexes before the data reach the model. Such bins
#' carry no information on the sex ratio. The function reports the share of
#' year-length cells with exactly equal female and male counts by 5 cm class;
#' use `min_len` to drop lengths below which this happens.
#'
#' **Reading the plot.** The predicted ratio follows from growth and natural
#' mortality by sex and the sex ratio at recruitment. A rising share of females
#' at large lengths is the usual sign of females growing larger; a male surplus
#' at intermediate lengths is the sign of males levelling off (they stay longer
#' in that length range). Systematic misfit over a range of lengths points to
#' male Linf or k, M by sex, or the sex ratio at recruitment.
#'
#' @param fit A sex-structured `flacc_fit`, or a named list of them (compared).
#' @param gear Optional gears with sexed compositions (default: all).
#' @param by_year Logical; one panel per year and gear.
#' @param years Optional years.
#' @param min_n Minimum number of sexed fish in a length class to show the
#'   observed proportion.
#' @param min_len Lengths below this are dropped (e.g. unsexed fish split 50:50).
#' @param bin Width of the length classes (in units of the length bins'
#'   midpoints, e.g. cm); `NULL` keeps the model bins.
#' @return A `ggplot` object; the data are in attribute `"data"`, the check for
#'   equal splits in attribute `"split_check"`.
#' @export
plot_sexratio_flacc <- function(fit, gear = NULL, by_year = FALSE, years = NULL, min_n = 5,
                                min_len = NULL, bin = NULL) {
  fits <- if (inherits(fit, "flacc_fit") || !is.null(fit$report)) list(Model = fit) else fit
  if (is.null(names(fits))) names(fits) <- paste("Model", seq_along(fits))
  one <- function(f, mname) {
    d <- f$data; r <- f$report; L <- d$Lmid
    cps <- Filter(function(x) isTRUE(x$sexed), d$comps)
    if (!length(cps)) stop("plot_sexratio_flacc() needs sexed length compositions.")
    gs <- if (is.null(gear)) names(cps) else intersect(as.character(gear), names(cps))
    out <- list()
    for (g in gs) {
      cp <- d$comps[[g]]; k <- match(g, names(d$comps))
      pF <- r$LpredF[[k]]; pM <- r$LpredM[[k]]
      if (is.null(pF) || is.null(pM)) stop("No sexed predictions for ", g)
      yy <- which(rowSums(cp$obsF + cp$obsM) > 0)
      if (!is.null(years)) yy <- yy[d$years[yy] %in% years]
      for (y in yy) {
        n <- cp$ess_s[y]; if (!is.finite(n) || n <= 0) next
        o <- cp$obsF[y, ] + cp$obsM[y, ]; p <- pF[y, ] + pM[y, ]
        out[[length(out) + 1]] <- data.frame(model = mname, gear = g, year = d$years[y], len = L,
          oF = n * cp$obsF[y, ] / sum(o), oM = n * cp$obsM[y, ] / sum(o),
          wF = n * pF[y, ] / sum(p), wM = n * pM[y, ] / sum(p))
      }
    }
    do.call(rbind, out)
  }
  d <- do.call(rbind, Map(one, fits, names(fits)))
  # equal-split check (first model's data)
  d1 <- d[d$model == names(fits)[1] & (d$oF + d$oM) > 1e-6, ]
  cls <- cut(d1$len, unique(c(seq(0, max(d1$len) + 5, 5))), right = FALSE)
  eq <- tapply(abs(d1$oF - d1$oM) / (d1$oF + d1$oM) < 1e-4, list(d1$gear, cls), mean)
  if (any(eq > 0.3, na.rm = TRUE))
    message("Some length classes have exactly equal female and male counts in many years ",
            "(unsexed fish split 50:50?); see attr(, 'split_check') and use min_len.")
  if (!is.null(min_len)) d <- d[d$len >= min_len, ]
  if (!is.null(bin)) d$len <- floor(d$len / bin) * bin + bin / 2
  grp <- c("model", "gear", if (by_year) "year", "len")
  a <- stats::aggregate(d[, c("oF", "oM", "wF", "wM")], d[grp], sum)
  a$nobs <- a$oF + a$oM
  a$obs <- ifelse(a$nobs >= min_n, a$oF / pmax(a$nobs, 1e-12), NA)
  a$pred <- a$wF / (a$wF + a$wM)
  # show predictions only over the observed length range of each gear (the last bin is often a plus group)
  lmax <- stats::aggregate(len ~ gear, a[a$nobs > 0, ], max); a <- a[a$len <= lmax$len[match(a$gear, lmax$gear)], ]
  ci <- t(mapply(function(x, n) if (n >= min_n) stats::binom.test(round(x), max(1, round(n)))$conf.int else c(NA, NA),
                 a$oF, a$nobs))
  a$lo <- ci[, 1]; a$hi <- ci[, 2]
  a$model <- factor(a$model, levels = names(fits))
  ob <- a[a$model == names(fits)[1], ]
  p <- ggplot2::ggplot(a, ggplot2::aes(len)) +
    ggplot2::geom_hline(yintercept = 0.5, linetype = "dotted", colour = "grey50") +
    ggplot2::geom_linerange(data = ob, ggplot2::aes(ymin = lo, ymax = hi), colour = "grey60", na.rm = TRUE) +
    ggplot2::geom_point(data = ob, ggplot2::aes(y = obs, size = nobs), colour = "#C2185B", alpha = 0.7, na.rm = TRUE) +
    ggplot2::geom_line(ggplot2::aes(y = pred, colour = model), linewidth = 0.8, na.rm = TRUE) +
    ggplot2::scale_size_area(max_size = 3, name = "Sexed fish") +
    ggplot2::coord_cartesian(ylim = c(0, 1)) +
    ggplot2::labs(x = "Length", y = "Proportion female", colour = NULL,
                  title = "Sex ratio at length: observed (points, 95% CI) and predicted (lines)",
                  subtitle = paste0(if (by_year) "By year" else "Years pooled",
                                    if (!is.null(min_len)) paste0("; lengths below ", min_len, " dropped"))) +
    ggplot2::theme_bw() + ggplot2::theme(legend.position = "bottom")
  if (length(fits) == 1) p <- p + ggplot2::scale_colour_manual(values = "grey15", guide = "none")
  p <- p + if (by_year) ggplot2::facet_grid(year ~ gear) else ggplot2::facet_wrap(~gear)
  attr(p, "data") <- a; attr(p, "split_check") <- round(eq, 2)
  p
}
