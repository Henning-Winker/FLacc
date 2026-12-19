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
#   share_years = 3)
# "auto": min(max, max(min, min(plus group, round(log(20) / M)))), M the mean natural mortality over ages >= 1,
# i.e. about the time for 95% of a cohort to die from natural mortality.

flacc_spinup_n <- function(data, sp) {
  if (is.numeric(sp$years)) return(as.integer(sp$years))
  b <- data$biol; M <- b$M_a %||% b$M
  Mm <- mean(M[b$ages >= 1])
  as.integer(min(sp$max %||% 20, max(sp$min %||% 5, min(max(b$ages), round(log(20) / Mm)))))
}

# prepend n years without data to a flacc_data object
flacc_extend_years <- function(data, n) {
  if (n <= 0) return(data)
  if (!is.null(data$C_season)) stop("spinup: annual models only for now (catch by season given)")
  if (!is.null(data$wtatage)) stop("spinup: empirical weight at age not supported yet")
  y0 <- min(data$years); add <- seq(y0 - n, y0 - 1); yrs <- c(add, data$years)
  pre <- function(m, fill = 0) {
    if (is.null(m)) return(m)
    if (is.matrix(m)) { z <- matrix(fill, n, ncol(m), dimnames = list(add, colnames(m))); out <- rbind(z, m); rownames(out) <- yrs; return(out) }
    out <- c(rep(fill, n), m); if (!is.null(names(m))) names(out) <- yrs; out
  }
  data$C <- pre(data$C)
  for (g in names(data$comps)) {
    cp <- data$comps[[g]]
    for (k in c("obs", "obsF", "obsM", "obsU")) cp[[k]] <- pre(cp[[k]])
    for (k in c("n", "ess", "ess_s", "ess_u")) cp[[k]] <- pre(cp[[k]])
    data$comps[[g]] <- cp
  }
  for (i in names(data$indices)) {
    data$indices[[i]]$obs <- pre(data$indices[[i]]$obs, NA_real_)
    data$indices[[i]]$se <- pre(data$indices[[i]]$se, NA_real_)
  }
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
  sp$start <- match.arg(sp$start %||% "unfished", c("unfished", "F"))
  settings$init <- sp$start
  if (!is.null(settings$rec_years)) settings$rec_years[1] <- min(data$years)
  settings$spinup <- sp
  list(data = data, settings = settings)
}

# drop the spin-up years from a fit's yearly results (for comparisons with the data years)
flacc_data_years <- function(fit) {
  n <- fit$data$spin_n %||% 0
  if (n == 0) seq_along(fit$data$years) else seq(n + 1, length(fit$data$years))
}
