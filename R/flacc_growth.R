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
#' @param grid `"equal"` (default): `n` equally spaced z over +-`maxsd` with normal weights, rescaled to unit
#'   variance; `"gh"`: Gauss-Hermite nodes and weights of the standard normal (the optimal quadrature for few groups;
#'   `maxsd` is not used).
#' @return list with `n`, `z`, `w`, `cv`, `cv_res`, `cv_between`.
#' @export
flacc_gtg <- function(n = 13, maxsd = 2, cv = 0.1, cv_res = NULL, grid = c("equal", "gh")) {
  grid <- match.arg(grid); n <- as.integer(n)
  if (n == 1L) return(list(n = 1L, z = 0, w = 1, cv = cv, cv_res = cv, cv_between = 0))
  cv_res <- cv_res %||% (cv / sqrt(n))
  if (cv_res >= cv) stop("cv_res must be smaller than cv")
  if (grid == "gh") {
    e <- gh_normal(n); z <- e$z; w <- e$w
  } else {
    z <- seq(-maxsd, maxsd, length.out = n)
    w <- stats::dnorm(z); w <- w / sum(w)
  }
  z <- z / sqrt(sum(w * z^2))
  list(n = n, z = z, w = w, cv = cv, cv_res = cv_res, cv_between = sqrt(cv^2 - cv_res^2), maxsd = maxsd, grid = grid)
}

# Gauss-Hermite nodes and weights for the standard normal (probabilists' Hermite, Golub-Welsch): eigenvalues of the
# symmetric tridiagonal Jacobi matrix with off-diagonal sqrt(1:(n-1)); weights = squared first eigenvector components.
gh_normal <- function(n) {
  if (n == 1L) return(list(z = 0, w = 1))
  J <- matrix(0, n, n); od <- sqrt(seq_len(n - 1)); J[cbind(1:(n - 1), 2:n)] <- od; J[cbind(2:n, 1:(n - 1))] <- od
  e <- eigen(J, symmetric = TRUE); o <- order(e$values)
  list(z = e$values[o], w = (e$vectors[1, o])^2)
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
cv_at_age <- function(aa, linf, k, t0, cv1, cv2, cvp, k2 = NULL, a2 = Inf, linf2 = linf, p = NULL, ps = 1) {
  if (is.null(cvp)) return(cv1 + 0 * aa)
  x <- function(a) if (identical(cvp$pattern, "age")) a + 0 * linf else vb_mu(a, linf, k, t0, k2, a2, linf2, p, ps)
  w <- (x(aa) - x(cvp$A[1])) / (x(cvp$A[2]) - x(cvp$A[1]))
  sab <- function(v) sqrt(v * v + 1e-10)
  w <- 0.5 * (w + sab(w)); w <- 1 - 0.5 * ((1 - w) + sab(1 - w))
  cv1 + w * (cv2 - cv1)
}

# Mean length at age: von Bertalanffy, with an optional change of the growth rate at age a2 (two-phase
# growth, as SS3's age-specific K): from a2 on L(a) = Linf2 + (L(a2) - Linf2) exp(-k2 (a - a2)), with Linf2 = Linf
# unless a second asymptote is given (biphasic growth, e.g. slower growth after maturity); continuous in length. `a` and `a2` are constants (ages), the parameters may be AD.
vb_mu <- function(a, linf, k, t0, k2 = NULL, a2 = Inf, linf2 = linf, p = NULL, ps = 1) {
  # Richards (Schnute) shape: L = Linf (1 - ps exp(-k (a - t0)))^p; p = 1 von Bertalanffy, p > 1 sigmoid; Schnute's
  # negative b (p = 1/b < 0) needs ps = -1: L = Linf (1 + exp(-k (a - t0)))^p
  vb <- function(x) { b <- 1 - ps * exp(-k * (x - t0)); if (is.null(p)) b else (0.5 * (b + sqrt(b * b + 1e-8)))^p }
  L <- linf * vb(a)
  if (is.null(k2) || !any(is.finite(a2))) return(L)
  w <- as.numeric(a >= a2)                      # 0 where a2 is Inf (no change)
  a2f <- ifelse(is.finite(a2), a2, 0)           # finite stand-in where w = 0
  Ls <- linf * vb(a2f)
  L * (1 - w) + (linf2 + (Ls - linf2) * exp(-k2 * pmax(a - a2f, 0))) * w
}

# Probability of length (bins with lower bounds LB; first open below, last open above) at age
# a + tau for each growth group: matrix [(age, group), length], ages fastest. With cv2 and cvp, the CV
# changes with age (cv_at_age()); the growth-group split (between / within) keeps its proportions.
pla_matrix <- function(LB, ages, gtg, linf, k, t0, tau, cv2 = NULL, cvp = NULL, k2 = NULL, a2 = Inf, l2m = 1, p = NULL, ps = 1,
                       laa = NULL) {
  na <- length(ages); nl <- length(LB)
  out <- matrix(0, na * gtg$n, nl)
  ub <- c(LB[-1], Inf); lb <- c(-Inf, LB[-1])
  dtg <- gtg$dt %||% rep(0, gtg$n)
  if (!is.null(laa)) {
    # empirical growth (e.g. SS3's mean length and SD at age at the start and middle of the year): linear in time
    # through (a, beg[a]), (a + 0.5, mid[a]), (a + 1, beg[a + 1]); one growth group. Settlement groups (gtg$set): their
    # own length at age (laa$by_set, e.g. SS3's growth by settlement morph), else this one at their real age
    if (length(unique(gtg$z)) > 1) stop("growth given as length at age (laa) needs one growth group (ngtg = 1)")
    if (gtg$n > 1 && (!is.null(gtg$set) && length(unique(gtg$set)) > 1)) {
      rows <- lapply(seq_len(gtg$n), function(g) {
        lg <- if (!is.null(laa$by_set)) laa$by_set[[gtg$set[g]]] else laa
        if (!is.null(laa$by_set)) attr(lg, "nodt") <- TRUE
        one <- list(n = 1L, z = 0, w = 1, cv = gtg$cv, cv_res = gtg$cv_res, dt = if (!is.null(laa$by_set)) 0 else dtg[g])
        pla_matrix(LB, ages, one, linf, k, t0, tau, cv2, cvp, k2, a2, l2m, p, ps, laa = lg) })
      return(do.call(rbind, rows))
    }
    x0 <- tau - dtg[1]; shift <- 0
    while (x0 < 0) { x0 <- x0 + 1; shift <- shift + 1 }                  # before the group's birthday: one age younger
    nx <- function(v) c(v[-1], v[na] + (v[na] - v[max(na - 1, 1)]))      # start of the next age (plus group: extrapolated)
    lin <- function(b, m, n1) if (x0 <= 0.5) b + (m - b) * x0 / 0.5 else m + (n1 - m) * (x0 - 0.5) / 0.5
    sh <- function(v) if (shift == 0) v else c(rep(v[1], shift), v)[seq_len(na)]
    mu <- pmax(sh(lin(laa$beg, laa$mid, pmin(nx(laa$beg), pmax(laa$mid, nx(laa$beg))))), 1e-3)
    sd <- pmax(sh(lin(laa$sd_beg, laa$sd_mid, nx(laa$sd_beg))), 1e-4)
    if (shift > 0) { mu[seq_len(shift)] <- 1e-3; sd[seq_len(shift)] <- 1e-4 }
    if (!is.null(laa$ss3)) {
      # SS3 growth option 1 at the exact time (von Bertalanffy from L1 at A1, linear from Lmin at age 0 below A1) and
      # its CV (CV=f(LAA): linear in mean length between L1 and L2; CV=f(A): linear in age between A1 and A2); the plus
      # group keeps SS3's interpolated values (its mean length is a mixture over older ages)
      g3 <- laa$ss3; x <- pmax(ages + tau - dtg[1], 0); pg <- length(ages)
      m3 <- ifelse(x >= g3$A1, g3$Linf + (g3$L1 - g3$Linf) * exp(-g3$K * (x - g3$A1)), g3$Lmin + (g3$L1 - g3$Lmin) * x / g3$A1)
      cv3 <- if (identical(g3$cvtype, "age")) g3$CVmin + (g3$CVmax - g3$CVmin) * pmin(pmax((x - g3$A1) / (g3$A2 - g3$A1), 0), 1)
             else g3$CVmin + (g3$CVmax - g3$CVmin) * pmin(pmax((m3 - g3$L1) / (g3$L2 - g3$L1), 0), 1)
      mu[-pg] <- pmax(m3[-pg], 1e-3); sd[-pg] <- pmax(cv3[-pg] * m3[-pg], 1e-4)
    }
    P1 <- stats::pnorm(outer(mu * 0, ub, "+"), mu, sd) - stats::pnorm(outer(mu * 0, lb, "+"), mu, sd)
    out[] <- do.call(rbind, rep(list(P1), gtg$n))          # identical groups (areas)
    return(out)
  }
  f <- if (is.null(cvp) || is.null(cv2)) rep(1, na) else cv_at_age(ages + tau, linf, k, t0, gtg$cv, cv2, cvp, k2, a2, linf * l2m, p, ps) / gtg$cv
  for (g in seq_len(gtg$n)) {
    linf_g <- linf * (1 + gtg$cv_between * f * gtg$z[g])
    mu <- pmax(vb_mu(ages + tau - dtg[g], linf_g, k, t0, k2, a2, linf_g * l2m, p, ps), 1e-3)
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
               cv2 = if ("cv2" %in% names(g)) g[["cv2"]] else NULL, cvp = cvp,
               k2 = if ("k2" %in% names(g)) g[["k2"]] else NULL, a2 = if ("a2" %in% names(g)) g[["a2"]] else Inf,
               l2m = if ("l2m" %in% names(g)) g[["l2m"]] else 1, p = if ("p" %in% names(g)) g[["p"]] else NULL, ps = if ("ps" %in% names(g)) g[["ps"]] else 1,
               laa = attr(g, "laa"))
  }))
}

# AD version of pla_sex() for estimated growth: Linf, k, t0, CV (young) and CV old by sex are (AD) vectors
# of length ns; z are the standardised group positions, rho = cv_res / cv (within-group share, fixed).
# Infinite bin limits are replaced by large finite ones (pnorm at Inf has an undefined AD derivative).
pla_ad <- function(LB, ages, z, rho, linf, k, t0, cv, tau, cv2 = cv, cvp = NULL, k2 = NULL, a2 = rep(Inf, length(linf)),
                   l2m = NULL, p = NULL, ps = rep(1, length(linf)), dt = NULL) {
  "c" <- RTMB::ADoverload("c")
  na <- length(ages); ng <- length(z); nl <- length(LB)
  xg <- rep(ages, ng) + tau - (if (is.null(dt)) 0 else rep(dt, each = na))   # real age: settlement groups' offsets
  ub <- c(LB[-1], 1e6); lb <- c(-1e6, LB[-1])
  mu <- sd <- NULL
  for (s in seq_along(linf)) {
    k2s <- if (is.finite(a2[s])) k2[s] else NULL
    l2s <- if (is.null(l2m)) linf[s] else linf[s] * l2m[s]; pp <- if (is.null(p)) NULL else p[s]
    cva <- cv_at_age(xg, linf[s], k[s], t0[s], cv[s], cv2[s], cvp, k2s, a2[s], l2s, pp, ps[s])
    cvb <- cva * sqrt(max(1 - rho^2, 0))
    linf_g <- linf[s] * (1 + cvb * rep(z, each = na))
    m <- vb_mu(xg, linf_g, k[s], t0[s], k2s, a2[s], if (is.null(l2m)) linf_g else linf_g * l2m[s], pp, ps[s])
    m <- softfloor(m)                           # smooth floor at ~1e-3
    mu <- if (is.null(mu)) m else c(mu, m)
    sdv <- rho * cva * m
    sd <- if (is.null(sd)) sdv else c(sd, sdv)
  }
  nr <- length(mu)
  RTMB::matrix(RTMB::pnorm(rep(ub, each = nr), rep(mu, nl), rep(sd, nl)) -
         RTMB::pnorm(rep(lb, each = nr), rep(mu, nl), rep(sd, nl)), nr, nl)
}

#' Convert between the t0 and L1 forms of the von Bertalanffy growth function
#'
#' FLacc and FLicc use L(a) = Linf (1 - exp(-k (a - t0))); Stock Synthesis uses the length L1 at a
#' reference age A1 (`Growth_Age_for_L1`): L(a) = Linf + (L1 - Linf) exp(-k (a - A1)). The two are the
#' same curve when L1 = L(A1), i.e. t0 = A1 + log(1 - L1 / Linf) / k. Vectorised (e.g. by sex).
#' (SS3's linear growth below A1 is not reproduced: FLacc uses the curve at all ages.)
#' @param linf asymptotic length.
#' @param k growth rate (per year).
#' @param t0 age at length zero.
#' @param L1 length at age `A1`.
#' @param A1 reference age of L1.
#' @return `vb_t0_to_L1()`: L1; `vb_L1_to_t0()`: t0.
#' @examples
#' L1 <- vb_t0_to_L1(linf = 78.2, k = 0.12, t0 = 0.29, A1 = 0.5)
#' vb_L1_to_t0(78.2, 0.12, L1, A1 = 0.5)   # 0.29
#' # a shared L1 gives males their own t0:
#' vb_L1_to_t0(linf = c(78.2, 56.5), k = c(0.12, 0.147), L1 = L1, A1 = 0.5)
#' @export
vb_t0_to_L1 <- function(linf, k, t0, A1) linf * (1 - exp(-k * (A1 - t0)))

#' @rdname vb_t0_to_L1
#' @export
vb_L1_to_t0 <- function(linf, k, L1, A1) {
  if (any(L1 >= linf)) stop("L1 must be below Linf")
  A1 + log(1 - L1 / linf) / k
}

#' Growth values on the FLacc parameter scale
#'
#' Turns Linf, k and t0 by sex into FLacc's growth parameters for given settings: log Linf and log k,
#' as male offsets from the females' when `sex_offset` is on (male = female x exp(offset)), and log L1
#' at `A1` (for `growth_param = "L1"`). Used for start values and priors, and to start a model with a
#' different growth form from another fit's estimates (`fit$report$linf`, `$k`, `$t0`).
#' @param linf,k,t0 values (one per sex).
#' @param x a [flacc_settings()] list or FLacc setup (supplies `sex_offset` and A1), optional.
#' @param sex_offset male parameters as log offsets from the females'.
#' @param A1 reference age of L1 (default: `x$A1`, else `x$growth_A1`, else `x$cvl_ages[1]`, else 1).
#' @param L1_shared one L1 for both sexes (the females').
#' @return list with `log_linf`, `log_k`, `t0`, `log_L1`.
#' @export
flacc_growth_pars <- function(linf, k, t0, x = NULL, sex_offset = isTRUE(x$sex_offset), A1 = NULL,
                              L1_shared = isTRUE(x$L1_shared %||% TRUE)) {
  A1 <- A1 %||% x$A1 %||% x$growth_A1 %||% x$cvl_ages[1] %||% 1
  so <- isTRUE(sex_offset) && length(linf) == 2
  ll <- log(linf); lk <- log(k)
  if (so) { ll <- c(ll[1], ll[2] - ll[1]); lk <- c(lk[1], lk[2] - lk[1]) }
  lL1 <- log(vb_t0_to_L1(linf, k, t0, A1)); if (L1_shared) lL1[] <- lL1[1]
  list(log_linf = ll, log_k = lk, t0 = t0, log_L1 = lL1)
}


#' Convert SS3 Richards (Schnute) growth to FLacc's form
#'
#' SS3's growth model 2: L(a) = (L1^b + (L2^b - L1^b) (1 - exp(-K (a - A1))) / (1 - exp(-K (A2 - A1))))^(1/b), with L1
#' and L2 the lengths at ages A1 and A2 (`Growth_Age_for_L1`, `Growth_Age_for_L2`) and b the Richards coefficient.
#' The same curve in FLacc: L(a) = Linf (1 - s exp(-K (a - t0)))^p with p = 1/b and s = sign(b), i.e. settings
#' `rp = p` (negative for b < 0) and life-history `linf`, `k`, `t0`. Vectorised (e.g. by sex).
#' @param L1,L2 lengths at the reference ages A1 and A2.
#' @param A1,A2 reference ages.
#' @param K growth coefficient.
#' @param b Richards coefficient (1 = von Bertalanffy).
#' @return a data.frame with `linf`, `k`, `t0` and `rp`.
#' @export
ss3_richards_to_flacc <- function(L1, L2, A1, A2, K, b) {
  B <- (L2^b - L1^b) / (1 - exp(-K * (A2 - A1)))
  Lb <- L1^b + B                                            # Linf^b
  data.frame(linf = Lb^(1 / b), k = K, t0 = A1 + log(abs(B) / Lb) / K, rp = 1 / b)
}
