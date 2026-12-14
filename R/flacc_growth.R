# Growth-type groups, within-year timing nodes and probability of length at age.

#' Growth-type groups
#'
#' Persistent growth groups with asymptotic lengths Linf_g = Linf (1 + cv_between z_g) and normal
#' weights, as FLOSS `gtg_settings()` / `gtg_setup()`: the total CV of length is split into a
#' between-group part and a within-group part, cv_between = sqrt(cv^2 - cv_res^2), default
#' cv_res = cv / sqrt(n) (after M. Taylor's FLR platoon code). With `n = 1` there is one group and
#' all length variability is within it (a standard age-structured model).
#'
#' @param n number of groups.
#' @param maxsd range of the groups in SDs of Linf.
#' @param cv total CV of length at age.
#' @param cv_res within-group CV; default `cv / sqrt(n)` (`cv` when `n = 1`).
#' @return list with `n`, `z`, `w`, `cv`, `cv_res`, `cv_between`.
#' @export
flacc_gtg <- function(n = 13, maxsd = 2, cv = 0.1, cv_res = NULL) {
  n <- as.integer(n)
  if (n == 1L) return(list(n = 1L, z = 0, w = 1, cv = cv, cv_res = cv, cv_between = 0))
  cv_res <- cv_res %||% (cv / sqrt(n))
  if (cv_res >= cv) stop("cv_res must be smaller than cv")
  z <- seq(-maxsd, maxsd, length.out = n)
  w <- stats::dnorm(z); w <- w / sum(w)
  z <- z / sqrt(sum(w * z^2))
  list(n = n, z = z, w = w, cv = cv, cv_res = cv_res, cv_between = sqrt(cv^2 - cv_res^2), maxsd = maxsd)
}

#' Within-year timing nodes of a data source
#'
#' @param timing `"continuous"` (sampled through the year and pooled: `nodes` equally spaced
#'   mid-points), a number in [0, 1) (point sample at that fraction of the year), or a numeric
#'   vector of within-year weights of length `nodes` (`"weighted"`: e.g. monthly catch shares or
#'   sample sizes).
#' @param nodes number of nodes for continuous or weighted timing (default 12, monthly, as FLOSS
#'   `nsub`).
#' @return list with `tau` (fractions of the year) and `w` (weights summing to 1).
#' @export
flacc_timing <- function(timing = "continuous", nodes = 12) {
  mid <- (seq_len(nodes) - 0.5) / nodes
  if (is.character(timing)) {
    if (timing != "continuous") stop("timing must be 'continuous', a number in [0, 1) or a weight vector")
    return(list(tau = mid, w = rep(1 / nodes, nodes), type = "continuous"))
  }
  if (length(timing) == 1) {
    if (timing < 0 || timing >= 1) stop("point timing must be in [0, 1)")
    return(list(tau = timing, w = 1, type = "point"))
  }
  if (length(timing) != nodes || any(timing < 0) || sum(timing) <= 0)
    stop("weighted timing needs ", nodes, " non-negative weights")
  list(tau = mid, w = timing / sum(timing), type = "weighted")
}

# CV of length at age (SS3 CV young / CV old): cv1 at age A1, cv2 at age A2, linear in between and constant
# outside; pattern "length" interpolates in mean length at age (SS3 CV_Growth_Pattern 0), "age" in age
# (pattern 1). `aa` = age at the time of the sample (age + tau). Smooth clamp, so it works for AD growth.
# cvp = list(A = c(A1, A2), pattern); NULL or cv1 == cv2: constant CV.
cv_at_age <- function(aa, linf, k, t0, cv1, cv2, cvp) {
  if (is.null(cvp)) return(cv1 + 0 * aa)
  x <- function(a) if (identical(cvp$pattern, "age")) a + 0 * linf else linf * (1 - exp(-k * (a - t0)))
  w <- (x(aa) - x(cvp$A[1])) / (x(cvp$A[2]) - x(cvp$A[1]))
  sab <- function(v) sqrt(v * v + 1e-10)
  w <- 0.5 * (w + sab(w)); w <- 1 - 0.5 * ((1 - w) + sab(1 - w))
  cv1 + w * (cv2 - cv1)
}

# Probability of length (bins with lower bounds LB; first open below, last open above) at age
# a + tau for each growth group: matrix [(age, group), length], ages fastest. With cv2 and cvp, the CV
# changes with age (cv_at_age()); the growth-group split (between / within) keeps its proportions.
pla_matrix <- function(LB, ages, gtg, linf, k, t0, tau, cv2 = NULL, cvp = NULL) {
  na <- length(ages); nl <- length(LB)
  out <- matrix(0, na * gtg$n, nl)
  ub <- c(LB[-1], Inf); lb <- c(-Inf, LB[-1])
  f <- if (is.null(cvp) || is.null(cv2)) rep(1, na) else cv_at_age(ages + tau, linf, k, t0, gtg$cv, cv2, cvp) / gtg$cv
  for (g in seq_len(gtg$n)) {
    linf_g <- linf * (1 + gtg$cv_between * f * gtg$z[g])
    mu <- pmax(linf_g * (1 - exp(-k * (ages + tau - t0))), 1e-3)
    sd <- gtg$cv_res * f * mu
    rows <- (g - 1) * na + seq_len(na)
    out[rows, ] <- stats::pnorm(outer(mu * 0, ub, "+"), mu, sd) - stats::pnorm(outer(mu * 0, lb, "+"), mu, sd)
  }
  out
}

# Probability of length at age for all sexes: rows (age, group, sex), ages fastest, then groups, then sexes.
# `growth` is a list by sex of c(linf, k, t0, cv[, cv2]); `gtgs` the growth groups of each sex (flacc_gtg()).
pla_sex <- function(LB, ages, gtgs, growth, tau, cvp = NULL) {
  do.call(rbind, lapply(seq_along(growth), function(s) {
    g <- growth[[s]]
    pla_matrix(LB, ages, gtgs[[s]], g[["linf"]], g[["k"]], g[["t0"]], tau,
               cv2 = if ("cv2" %in% names(g)) g[["cv2"]] else NULL, cvp = cvp)
  }))
}

# AD version of pla_sex() for estimated growth: Linf, k, t0, CV (young) and CV old by sex are (AD) vectors
# of length ns; z are the standardised group positions, rho = cv_res / cv (within-group share, fixed).
# Infinite bin limits are replaced by large finite ones (pnorm at Inf has an undefined AD derivative).
pla_ad <- function(LB, ages, z, rho, linf, k, t0, cv, tau, cv2 = cv, cvp = NULL) {
  "c" <- RTMB::ADoverload("c")
  na <- length(ages); ng <- length(z); nl <- length(LB)
  ub <- c(LB[-1], 1e6); lb <- c(-1e6, LB[-1])
  mu <- sd <- NULL
  for (s in seq_along(linf)) {
    cva <- rep(cv_at_age(ages + tau, linf[s], k[s], t0[s], cv[s], cv2[s], cvp), ng)
    cvb <- cva * sqrt(max(1 - rho^2, 0))
    linf_g <- linf[s] * (1 + cvb * rep(z, each = na))
    m <- linf_g * (1 - exp(-k[s] * (rep(ages, ng) + tau - t0[s])))
    m <- softfloor(m)                           # smooth floor at ~1e-3
    mu <- if (is.null(mu)) m else c(mu, m)
    sdv <- rho * cva * m
    sd <- if (is.null(sd)) sdv else c(sd, sdv)
  }
  nr <- length(mu)
  RTMB::matrix(RTMB::pnorm(rep(ub, each = nr), rep(mu, nl), rep(sd, nl)) -
         RTMB::pnorm(rep(lb, each = nr), rep(mu, nl), rep(sd, nl)), nr, nl)
}
