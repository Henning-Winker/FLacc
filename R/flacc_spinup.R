# Spin-up period before the first data year (settings$spinup)
#
# The first data year starts from the dynamics of a spin-up period instead of an equilibrium: the model begins
# `n` years earlier, in equilibrium (unfished, or at an estimated initial F), and runs through the spin-up years
# with a random walk on log F (one total F, split across fleets by their catch shares in the first data years)
# and recruitment deviations, without catch or other data. From the first data year on, F is as set (hybrid or
# parameters). The spin-up F is linked to the first data year's total F by the same random walk, so the first
# year's age and length structure comes from a smooth F history plus recruitment variation.
#
# settings$spinup: list(years = "auto" or a number, min = 5, max = 20, start = "unfished" or "F",
#   sigmaF = 0.2, dep_prior = NULL or c(median, sd) of SSB/SSB0 at the start of the spin-up (lognormal),
#   share_years = 3, F_prior = NULL)
# F_prior: F by fleet in the last spin-up year (e.g. FLicc's apical F by gear in the first length year), as a vector
#   (named by fleet) or list(F =, sd = 0.3): lognormal prior on the total, and the fleet shares of the spin-up F.
# "auto": min(max, max(min, min(plus group, round(log(20) / M)))), M the mean natural mortality over ages >= 1,
# All model structures: annual or seasonal (F by season from season_F or the season catch shares), sexes, areas
# (the F of an area model as in data years), empirical weight at age (first data year repeated).
# i.e. about the time for 95% of a cohort to die from natural mortality.

#' Number of spin-up years (settings$spinup$years = "auto")
#' @param data flacc_data
#' @param sp spin-up settings list (default: `years = "auto"`)
#' @export
flacc_spinup_n <- function(data, sp = list(years = "auto")) {
  if (isTRUE(sp)) sp <- list(years = "auto")
  if (is.numeric(sp$years)) return(as.integer(sp$years))
  b <- data$biol; M <- b$M_a %||% b$M
  Mm <- mean(M[b$ages >= 1])
  as.integer(min(sp$max %||% 20, max(sp$min %||% 5, min(max(b$ages), round(log(20) / Mm)))))
}

# prepend n years without data to a flacc_data object: every element indexed by year gets n leading years with no
# data (zero catch, empty compositions, missing index values); empirical weight at age repeats the first data year
flacc_extend_years <- function(data, n) {
  if (n <= 0) return(data)
  ny <- length(data$years); y0 <- min(data$years); add <- seq(y0 - n, y0 - 1); yrs <- c(add, data$years)
  pre <- function(m, fill = 0) {
    if (is.matrix(m) && nrow(m) == ny) {
      z <- if (is.na(fill)) m[rep(1, n), , drop = FALSE] else matrix(fill, n, ncol(m))
      out <- rbind(z, m); rownames(out) <- yrs; return(out)
    }
    if (is.numeric(m) && is.null(dim(m)) && length(m) == ny) { out <- c(rep(fill, n), m); if (!is.null(names(m))) names(out) <- yrs; return(out) }
    m
  }
  data$C <- pre(data$C)
  if (!is.null(data$C_season)) {           # years x seasons x fleets
    cs <- data$C_season; z <- array(0, c(n, dim(cs)[2], dim(cs)[3])); out <- array(0, c(ny + n, dim(cs)[2], dim(cs)[3]))
    out[seq_len(n), , ] <- z; out[n + seq_len(ny), , ] <- cs; data$C_season <- out
  }
  for (g in names(data$comps)) data$comps[[g]] <- lapply(data$comps[[g]], pre)
  for (i in names(data$indices)) for (k in c("obs", "se")) data$indices[[i]][[k]] <- pre(data$indices[[i]][[k]], NA_real_)
  if (!is.null(data$wtatage)) data$wtatage <- lapply(data$wtatage, function(m) if (is.list(m) && !is.matrix(m)) lapply(m, pre, fill = NA) else pre(m, fill = NA))
  if (length(data$alks)) data$alks <- lapply(data$alks, function(a) { a$y <- a$y + n; a })
  if (length(data$caas)) data$caas <- lapply(data$caas, function(a) { a$y <- a$y + n; a })
  data$years <- yrs
  data$spin_n <- n
  data
}

# set up a spin-up: extend the data, and the settings it needs
flacc_spinup_setup <- function(data, settings) {
  sp <- settings$spinup
  if (is.null(sp) || isFALSE(sp) || !is.null(data$spin_n)) return(list(data = data, settings = settings))
  if (isTRUE(sp)) sp <- list()
  n <- flacc_spinup_n(data, sp)
  ny <- length(data$years); k <- seq_len(min(sp$share_years %||% 3, ny))
  cs <- colSums(data$C[k, , drop = FALSE]); if (sum(cs) <= 0) cs <- colSums(data$C)
  if (sum(cs) <= 0) cs <- rep(1, length(data$fleets))     # no catch (catch_free): equal shares
  data <- flacc_extend_years(data, n)
  sp$n <- n; sp$share <- as.numeric(cs / sum(cs)); sp$sigmaF <- sp$sigmaF %||% 0.2
  if (!is.null(sp$F_prior)) {              # F by fleet (e.g. from FLicc) for the last spin-up year: total F prior, fleet shares
    fp <- sp$F_prior; if (is.numeric(fp)) fp <- list(F = fp, sd = 0.3)
    fF <- as.numeric(fp$F)
    if (length(fF) == length(data$fleets)) {
      if (!is.null(names(fp$F))) fF <- as.numeric(fp$F[data$fleets])
      if (all(is.finite(fF)) && sum(fF) > 0) sp$share <- fF / sum(fF)
    }
    sp$F_prior <- list(F = fF, sd = fp$sd %||% 0.3)
  }
  if (!is.null(data$C_season)) {           # catch by season given: season shares of each fleet's F from the first data years
    cq <- apply(data$C_season[sp$n + k, , , drop = FALSE], c(2, 3), sum)
    cq[, colSums(cq) <= 0] <- 1; sp$season_share <- sweep(cq, 2, colSums(cq), "/")
  }
  sp$start <- match.arg(sp$start %||% "unfished", c("unfished", "F"))
  settings$init <- sp$start
  if (!is.null(settings$rec_years)) settings$rec_years[1] <- min(data$years)
  settings$spinup <- sp
  list(data = data, settings = settings)
}

# drop the spin-up years from a fit's yearly results (for comparisons with the data years)
#' Spin-up years of a fit (none without a spin-up)
#' @param fit a flacc fit
#' @export
flacc_spinup_years <- function(fit) {
  n <- fit$data$spin_n %||% 0
  fit$data$years[seq_len(n)]
}

#' Index of the data years of a fit (without spin-up years)
#' @param fit a flacc fit
#' @export
flacc_data_years <- function(fit) {
  n <- fit$data$spin_n %||% 0
  if (n == 0) seq_along(fit$data$years) else seq(n + 1, length(fit$data$years))
}

#' Keep the years from `first` (to `last`) of a flacc_data object, and the settings that refer to years
#'
#' For tests of short series: drops the earlier years of catch, compositions, indices, age samples, empirical
#' weight at age and discards. With `settings`, year ranges that start before `first` (recruitment deviation years,
#' main period, selectivity deviation years, recruitment regimes) start at `first`.
#' @param data flacc_data
#' @param first,last first and last year to keep
#' @param settings optional settings list to adjust
#' @return the data, or `list(data, settings)` when settings are given
#' @export
flacc_cut_years <- function(data, first, last = max(data$years), settings = NULL) {
  ny <- length(data$years); keep <- data$years >= first & data$years <= last; ki <- which(keep)
  cut <- function(m) {
    if (is.matrix(m) && nrow(m) == ny) return(m[keep, , drop = FALSE])
    if (is.numeric(m) && is.null(dim(m)) && length(m) == ny) return(m[keep])
    m
  }
  data$C <- cut(data$C)
  if (!is.null(data$C_season)) data$C_season <- data$C_season[keep, , , drop = FALSE]
  for (g in names(data$comps)) data$comps[[g]] <- lapply(data$comps[[g]], cut)
  for (i in names(data$indices)) for (k in c("obs", "se")) data$indices[[i]][[k]] <- cut(data$indices[[i]][[k]])
  if (!is.null(data$wtatage)) data$wtatage <- lapply(data$wtatage, function(m) if (is.list(m) && !is.matrix(m)) lapply(m, cut) else cut(m))
  sub_y <- function(L) { L <- Filter(function(a) all(a$y %in% ki), L); lapply(L, function(a) { a$y <- match(a$y, ki); a }) }
  if (length(data$alks)) data$alks <- sub_y(data$alks)
  if (length(data$caas)) data$caas <- sub_y(data$caas)
  if (!is.null(data$discards)) data$discards <- data$discards[data$discards$year >= first & data$discards$year <= last, ]
  data$years <- data$years[keep]
  if (is.null(settings)) return(data)
  clamp <- function(r) if (is.null(r)) r else c(max(r[1], first), min(r[2], last))
  settings$rec_years <- clamp(settings$rec_years); settings$rec_main <- clamp(settings$rec_main)
  if (!is.null(settings$rec_regimes)) settings$rec_regimes <- settings$rec_regimes[settings$rec_regimes > first]
  for (g in names(settings$sel_tv)) {
    tv <- settings$sel_tv[[g]]
    fix1 <- function(x) { if (!is.null(x$years)) x$years <- clamp(x$years); x }
    settings$sel_tv[[g]] <- if (!is.null(tv$par)) fix1(tv) else lapply(tv, fix1)
  }
  list(data = data, settings = settings)
}
