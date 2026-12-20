# Cohort check: do cohorts fade in a survey as the model expects?

#' Cohort check against a survey index with length compositions
#'
#' Follows cohorts through a survey from age a in year y to age a+1 in year y+1 and compares the observed decline
#' with the decline the fitted model expects for the same survey, as a check on mortality at age (M + F) that is
#' independent of how the model weighs the data. Positive differences mean that cohorts fade faster in the survey
#' than in the model (missing mortality at that age, or survey selectivity falling with age); negative, that they
#' persist longer.
#'
#' Observed numbers at length are the survey index (biomass indices converted to numbers with the length-weight
#' relationship of the first sex) times the observed length composition, split into ages with the model's own age
#' composition at each length at the survey's timing (sexes combined). Expected numbers at age are the model's
#' survey numbers at age (numbers at the survey's timing x selectivity at length, by year where selectivity varies).
#' Age assignment from the model's growth is reliable while cohorts are separated in length; read older ages with
#' care.
#' @param fit a `flacc_fit` with a survey index that has length compositions (gear of the same name).
#' @param index name or number of the index (default: the first index with length compositions of the same name).
#' @param ages first ages of the steps a -> a+1.
#' @param periods breaks (years) for period summaries, e.g. `c(2005, 2015)`; `NULL`: none.
#' @return list: `cohort` (one row per year and age: observed and expected decline `Zobs`, `Zexp`, their difference
#'   `D`, model Z and M at age, period, SSB), `summary` (mean and SE of `D` by age, and by period), `index`, `numbers`
#'   (observed and expected survey numbers at age by year).
#' @export
flacc_cohort <- function(fit, index = NULL, ages = 1:4, periods = NULL) {
  if (!length(fit$data$indices)) stop("the cohort check needs a survey index with length compositions; this fit has no index")
  r <- fit$report; s <- fit$setup; d <- fit$data
  yrs <- d$years; ny <- length(yrs); na <- s$na; a0 <- 0:(na - 1)
  inames <- vapply(d$indices, `[[`, "", "name")
  if (is.null(index)) {
    index <- which(inames %in% names(d$comps))[1]
    if (is.na(index)) stop("the cohort check needs a survey index with length compositions of the same name; none in this fit")
  }
  k <- if (is.character(index)) match(index, inames) else index
  ix <- d$indices[[k]]; nm <- ix$name; tau <- ix$tau %||% 0
  cm <- d$comps[[nm]]; if (is.null(cm)) stop("index '", nm, "' has no length compositions of the same name")
  j <- match(ix$sel %||% nm, d$gears)
  s2 <- flacc_setup(d, fit$settings)
  g <- lapply(seq_len(s$ns), function(i) c(linf = r$linf[i], k = r$k[i], t0 = r$t0[i], cv = r$cvl[i], cv2 = r$cvl2[i]))
  P <- pla_sex(d$LB, a0, s2$gtgs, g, tau, s2$cvp)                       # rows (sex, gtg, age) x length at the survey's timing
  ra <- s$row_age
  Eal <- lapply(seq_len(ny), function(y) {                             # expected survey numbers, age x length
    Nt <- r$Nall[[y]] * exp(-tau * r$Zall[[y]]); rowsum(sweep(P * Nt, 2, sel_at(r, j, y), "*"), ra) })
  b <- d$biol; bs <- b$bs %||% list(U = b); wl <- bs[[1]]$a * d$Lmid^bs[[1]]$b
  pob <- cm$obs; pob <- pob / pmax(rowSums(pob), 1e-300)
  oy <- which(cm$n > 0 & is.finite(ix$obs) & ix$obs > 0)
  bio <- identical(ix$units, "biomass")
  NaO <- NaE <- matrix(NA_real_, ny, na, dimnames = list(yrs, a0))
  for (y in oy) {
    Nl <- if (bio) ix$obs[y] / sum(pob[y, ] * wl) * pob[y, ] else ix$obs[y] * pob[y, ]
    E <- Eal[[y]]; qal <- sweep(E, 2, pmax(colSums(E), 1e-300), "/")
    NaO[y, ] <- qal %*% Nl; NaE[y, ] <- rowSums(E)
  }
  Zm <- t(vapply(seq_len(ny), function(y) tapply(r$Nall[[y]] * r$Zall[[y]], ra, sum) / tapply(r$Nall[[y]], ra, sum), numeric(na)))
  Mv <- r$M_v %||% s$M_v
  Mm <- t(vapply(seq_len(ny), function(y) tapply(r$Nall[[y]] * Mv, ra, sum) / tapply(r$Nall[[y]], ra, sum), numeric(na)))
  co <- do.call(rbind, lapply(oy[(oy + 1) %in% oy], function(y) do.call(rbind, lapply(ages[ages + 1 < na], function(a)
    data.frame(year = yrs[y], cohort = yrs[y] - a, age = a, Zobs = log(NaO[y, a + 1] / NaO[y + 1, a + 2]),
               Zexp = log(NaE[y, a + 1] / NaE[y + 1, a + 2]), Zmod = Zm[y, a + 1], Mmod = Mm[y, a + 1], SSB = r$SSB[y])))))
  co$D <- co$Zobs - co$Zexp
  co$period <- if (is.null(periods)) "all" else {
    br <- c(-Inf, sort(periods), Inf); lab <- vapply(seq_len(length(br) - 1), function(i)
      paste0(max(min(co$year), br[i]), "-", min(max(co$year), br[i + 1] - 1)), ""); as.character(cut(co$year, br, labels = lab, right = FALSE)) }
  sm <- function(x) data.frame(n = length(x), D = mean(x), se = stats::sd(x) / sqrt(length(x)))
  summ <- do.call(rbind, lapply(split(co, list(co$age, co$period), drop = TRUE), function(z)
    cbind(data.frame(age = z$age[1], period = z$period[1]), sm(z$D), Zobs = mean(z$Zobs), Zexp = mean(z$Zexp), Zmod = mean(z$Zmod), Mmod = mean(z$Mmod))))
  all <- do.call(rbind, lapply(split(co, co$age), function(z)
    cbind(data.frame(age = z$age[1], period = "all"), sm(z$D), Zobs = mean(z$Zobs), Zexp = mean(z$Zexp), Zmod = mean(z$Zmod), Mmod = mean(z$Mmod))))
  summ <- unique(rbind(all, summ)); summ <- summ[order(summ$period != "all", summ$period, summ$age), ]; rownames(summ) <- NULL
  structure(list(cohort = co, summary = summ, index = nm, numbers = list(observed = NaO, expected = NaE)), class = "flacc_cohort")
}

#' @rdname flacc_cohort
#' @param x output of `flacc_cohort()`, or a named list of them (models).
#' @export
plot_cohort_flacc <- function(x) {
  one <- inherits(x, "flacc_cohort"); if (one) x <- list(x)
  if (is.null(names(x))) names(x) <- paste("model", seq_along(x))
  co <- do.call(rbind, lapply(names(x), function(m) cbind(model = m, x[[m]]$cohort)))
  sm <- do.call(rbind, lapply(names(x), function(m) cbind(model = m, x[[m]]$summary)))
  co$step <- factor(paste0(co$age, "→", co$age + 1)); sm$step <- factor(paste0(sm$age, "→", sm$age + 1), levels = levels(co$step))
  per <- length(unique(co$period)) > 1
  grp <- if (one && per) "period" else "model"
  if (grp == "period") sm <- sm[sm$period != "all", ] else sm <- sm[sm$period == "all", ]
  co$grp <- co[[grp]]; sm$grp <- sm[[grp]]
  pd <- ggplot2::position_dodge(0.6)
  ggplot2::ggplot(co, ggplot2::aes(step, D, colour = grp)) + ggplot2::geom_hline(yintercept = 0) +
    ggplot2::geom_point(position = ggplot2::position_jitterdodge(jitter.width = 0.15, dodge.width = 0.6), alpha = 0.45, size = 1.3) +
    ggplot2::geom_pointrange(data = sm, ggplot2::aes(ymin = D - 1.96 * se, ymax = D + 1.96 * se), position = pd, size = 0.4) +
    ggplot2::labs(x = "Ages followed (year y to y+1)", y = "Observed − expected cohort decline", colour = NULL,
                  title = paste0("Cohort check: ", x[[1]]$index),
                  subtitle = "Positive: cohorts fade faster in the survey than in the model; bars: mean ± 1.96 SE") +
    ggplot2::theme_bw() + ggplot2::theme(legend.position = "bottom")
}
