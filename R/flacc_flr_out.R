# ---------------------------------------------------------------------------------------------------------------
# FLR objects of what the plots show: F at age by fleet, vulnerable biomass by fleet, expected and observed indices,
# catchabilities. Each plot that draws these quantities uses the same computation.
# ---------------------------------------------------------------------------------------------------------------

#' F at age by fleet
#'
#' Short name for [flacc_fa_fleet()]: partial F at age of each fleet (or fleet group) as `FLQuants`, adding up to the
#' `harvest` of [flacc2FLStockR()]. The values behind [plot_fapic_flacc()] (`type = "age"`) and the fleet panels of
#' [plot_waterfall_flacc()]. Annual models.
#' @inheritParams flacc_fa_fleet
#' @return `FLQuants` of F at age (age x year x unit), one per fleet or group.
#' @examples
#' \dontrun{
#' fa <- flacc_fa(fit)
#' FLCore::quantSums(Reduce(`+`, fa))     # check: total F at age
#' fapic <- FLCore::FLQuants(lapply(fa, function(f) apply(f, 2:6, max)))   # apical F by fleet
#' }
#' @export
flacc_fa <- function(fit, r = NULL, units = c("combined", "sex"), groups = NULL) {
  flacc_fa_fleet(fit, r = r, units = units, groups = groups)
}

#' Vulnerable biomass by fleet
#'
#' Biomass vulnerable to each fleet by year as `FLQuants`, the values drawn by [plot_vb_flacc()]. For a fleet with an
#' index: the model's expected index divided by its q ([flacc_q()]), i.e. exactly what the index measures (sampling
#' time, area, weights or numbers, as fitted). For the other fleets: numbers at mid-year in the fleet's area, times
#' the fleet's selectivity in that year (at length through the length key, or at age), times catch weight.
#' @param fit a `flacc_fit`.
#' @param gears fleets (default: the fleets and the index gears; in seasonal models with retention, not the
#'   composition data sets).
#' @return `FLQuants` (age `"all"` x year), one per fleet; units `"t"` (biomass) or `"numbers"` (an index in numbers).
#' @examples
#' \dontrun{
#' vb <- flacc_vb(fit)
#' as.data.frame(vb)                      # qname = fleet
#' ggplotFL::plot(vb)
#' }
#' @export
flacc_vb <- function(fit, gears = NULL) {
  if (!requireNamespace("FLCore", quietly = TRUE)) stop("flacc_vb() needs FLCore")
  v <- flacc_vb_df(fit, gears); attr(v, "report") <- NULL
  g <- unique(v$gear)
  FLCore::FLQuants(stats::setNames(lapply(g, function(k) { z <- v[v$gear == k, ]
    FLCore::FLQuant(z$vb, dimnames = list(age = "all", year = z$year), units = if (z$units[1] == "numbers") "numbers" else "t")
  }), g))
}

#' Expected or observed indices
#'
#' The indices of a fit as `FLIndices` (one `FLIndexBiomass` per index), the values drawn by [plot_index_flacc()].
#' @param fit a `flacc_fit`.
#' @param type `"exp"`: the model's expected index in every model year, `index.var` the total SD of the log index
#'   (input SE and any estimated additional SD, as the plot's intervals); `"obs"`: the observed index over its years
#'   (missing years NA), `index.var` the SE of the log index used in the fit.
#' @return `FLIndices`; each with `index.q` (the catchability, constant over years), `range` `startf`/`endf` = the
#'   sampling time in the year, and `name` and `desc` set.
#' @examples
#' \dontrun{
#' ie <- flacc_index(fit, "exp"); io <- flacc_index(fit, "obs")
#' FLCore::index(io[[1]]) / FLCore::index(ie[[1]])[, dimnames(FLCore::index(io[[1]]))$year]   # ratio obs / exp
#' }
#' @export
flacc_index <- function(fit, type = c("exp", "obs")) {
  type <- match.arg(type)
  if (!requireNamespace("FLCore", quietly = TRUE)) stop("flacc_index() needs FLCore")
  s <- fit$setup; d <- fit$data; yrs <- d$years
  if (!s$ni) stop("the fit has no indices")
  tb <- index_df_flacc(fit); q <- flacc_q_vals(fit)
  out <- lapply(seq_len(s$ni), function(i) {
    ix <- s$idx[[i]]; z <- tb[tb$index == ix$name, ]
    if (type == "obs") {
      ok <- which(is.finite(z$obs)); j <- min(ok):max(ok)
      val <- z$obs[j]; vv <- (ix$se_use %||% ix$se)[j]; vv[!is.finite(val)] <- NA
    } else { j <- seq_along(yrs); val <- z$hat; vv <- z$sd }
    dn <- list(age = "all", year = yrs[j])
    u <- if (identical(ix$units, "numbers")) "numbers" else "biomass"
    fi <- FLCore::FLIndexBiomass(index = FLCore::FLQuant(val, dimnames = dn, units = u))   # other slots set below
    fi@index.var <- FLCore::FLQuant(vv, dimnames = dn)
    fi@index.q <- FLCore::FLQuant(q[[ix$name]], dimnames = dn)
    fi@name <- ix$name
    fi@desc <- paste0(if (type == "exp") "FLacc expected index" else "observed index", ", fleet ", ix$sel)
    fi@range[c("startf", "endf")] <- ix$tau %||% 0.5
    fi
  })
  FLCore::FLIndices(stats::setNames(out, vapply(s$idx, `[[`, "", "name")))
}

#' Catchabilities
#'
#' The catchability (q) of each index as an `FLPar`: the expected index is q times the vulnerable biomass of the
#' index's fleet at its sampling time ([flacc_vb()]).
#' @param fit a `flacc_fit`.
#' @return `FLPar` with one parameter per index.
#' @export
flacc_q <- function(fit) {
  if (!requireNamespace("FLCore", quietly = TRUE)) stop("flacc_q() needs FLCore")
  q <- flacc_q_vals(fit)
  FLCore::FLPar(array(q, dim = c(length(q), 1), dimnames = list(params = names(q), iter = 1)), units = "NA")
}

# q by index name (internal)
flacc_q_vals <- function(fit) {
  s <- fit$setup; r <- flacc_full_report(fit)            # recomputed (older reports of seasonal fits with an equilibrium catch had q overwritten)
  stats::setNames(vapply(seq_len(s$ni), function(i) as.numeric(r$q[s$sets.q[i]]), 0), vapply(s$idx, `[[`, "", "name"))
}

#' Expected or observed length compositions
#'
#' Length compositions by fleet as `FLQuants` (len x year x unit), the values drawn by [plot_comps_flacc()] and
#' [plot_len_flacc()]: proportions at length in each year, by the lower bound of each length bin. Sexed samples are in
#' units `"F"` and `"M"` (proportions of the year's sexed sample, as fitted), samples with sexes combined in unit
#' `"U"`; a fleet with both has all three. In a single-sex model the unit is `"unique"`. One element per length data set (fleet, or fleet x season x partition
#' in seasonal models with retention).
#' @param fit a `flacc_fit`.
#' @param type `"exp"`: the model's expected composition in every model year; `"obs"`: the observed composition in
#'   the sampled years (other years NA).
#' @param numbers return numbers instead of proportions: the observed numbers, or the expected proportions times the
#'   year's sample size (NA in years without a sample).
#' @return `FLQuants`, one per fleet with length data.
#' @examples
#' \dontrun{
#' le <- flacc_len(fit, "exp"); lo <- flacc_len(fit, "obs")
#' as.data.frame(lo[[1]])        # len, year, unit, data
#' }
#' @export
flacc_len <- function(fit, type = c("exp", "obs"), numbers = FALSE) {
  type <- match.arg(type)
  if (!requireNamespace("FLCore", quietly = TRUE)) stop("flacc_len() needs FLCore")
  r <- flacc_full_report(fit); d <- fit$data; yrs <- d$years; ny <- length(yrs); LB <- d$LB[seq_along(d$Lmid)]
  nb <- length(LB); two <- identical(as.integer(d$biol$nsex), 2L)
  gl <- which(vapply(d$comps, function(cp) sum(cp$obs) > 0, TRUE))
  out <- lapply(gl, function(j) {
    cp <- d$comps[[j]]; sx <- isTRUE(cp$sexed)
    hasS <- sx && sum(cp$obsF + cp$obsM) > 0; hasU <- if (sx) sum(cp$obsU) > 0 else TRUE
    u0 <- if (two) "U" else "unique"                  # single-sex model: "unique"; sex-structured: "F", "M", "U"
    un <- c(if (hasS) c("F", "M"), if (hasU) u0)
    A <- array(NA_real_, c(nb, ny, length(un), 1, 1, 1),
               dimnames = list(len = LB, year = yrs, unit = un, season = "all", area = "unique", iter = "1"))
    for (y in seq_len(ny)) {
      if (hasU) {                                   # sexes combined: all samples of an unsexed gear, or the unsexed ones
        o <- if (sx) cp$obsU[y, ] else cp$obs[y, ]; n <- sum(o)
        A[, y, u0, 1, 1, 1] <- if (type == "obs") { if (n > 0) (if (numbers) o else o / n) else NA }
                                     else r$Lpred[[j]][y, ] * (if (numbers) (if (n > 0) n else NA) else 1)
      }
      if (hasS) {                                   # sexed samples: F and M as proportions of the year's sexed sample
        tot <- sum(cp$obsF[y, ] + cp$obsM[y, ])
        if (type == "obs") { if (tot > 0) { A[, y, "F", 1, 1, 1] <- cp$obsF[y, ] / if (numbers) 1 else tot
                                             A[, y, "M", 1, 1, 1] <- cp$obsM[y, ] / if (numbers) 1 else tot } }
        else { k <- if (numbers) (if (tot > 0) tot else NA) else 1
               A[, y, "F", 1, 1, 1] <- r$LpredF[[j]][y, ] * k; A[, y, "M", 1, 1, 1] <- r$LpredM[[j]][y, ] * k }
      }
    }
    FLCore::FLQuant(A, units = if (numbers) "numbers" else "proportion")
  })
  FLCore::FLQuants(stats::setNames(out, names(d$comps)[gl] %||% vapply(d$comps[gl], `[[`, "", "gear")))
}

#' Expected or observed age compositions
#'
#' Marginal age compositions by fleet as `FLQuants` (age x year x unit), as SS3's age compositions: proportions at
#' (read) age in each sampled year, with ageing error applied to the expected values. Sexed samples have units `"F"`
#' and `"M"` (proportions of the sexed sample), unsexed `"U"`; `"unique"` in a single-sex model. Conditional age at length (ALKs) is returned by
#' [flacc_alk()].
#' @param fit a `flacc_fit`.
#' @param type `"exp"` or `"obs"`; years without an age sample are NA in both.
#' @param numbers return numbers: the observed numbers, or the expected proportions times the sample size.
#' @return `FLQuants`, one per fleet with age compositions (NULL if the fit has none).
#' @export
flacc_age <- function(fit, type = c("exp", "obs"), numbers = FALSE) {
  type <- match.arg(type)
  if (!requireNamespace("FLCore", quietly = TRUE)) stop("flacc_age() needs FLCore")
  d <- fit$data; if (!length(d$caas)) return(NULL)
  r <- flacc_full_report(fit); yrs <- d$years; ny <- length(yrs)
  ab <- d$age_bins %||% d$biol$ages; na <- length(ab)
  gears <- unique(vapply(d$caas, `[[`, "", "gear"))
  out <- lapply(gears, function(g) {
    k <- which(vapply(d$caas, function(ca) identical(ca$gear, g), TRUE))
    sexed <- any(vapply(d$caas[k], function(ca) sum(ca$obs[, c("F", "M")]) > 0, TRUE))
    codes <- if (sexed) c("F", "M") else "U"
    un <- if (sexed) codes else if (identical(as.integer(d$biol$nsex), 2L)) "U" else "unique"
    O <- E <- array(0, c(na, ny, length(un))); W <- matrix(0, ny, 1)
    for (i in k) {
      ca <- d$caas[[i]]; ea <- r$Ecaa[[i]]; y <- ca$y; n <- sum(ca$obs[, codes]); if (n <= 0 || is.null(ea)) next
      et <- sum(unlist(ea[codes]))
      for (u in seq_along(codes)) {
        O[, y, u] <- O[, y, u] + ca$obs[, codes[u]]
        E[, y, u] <- E[, y, u] + n * ea[[codes[u]]] / et        # sample-weighted (several ageing-error sets per year)
      }
      W[y, 1] <- W[y, 1] + n
    }
    A <- if (type == "obs") O else E
    for (y in seq_len(ny)) A[, y, ] <- if (W[y, 1] > 0) { if (numbers) A[, y, ] else A[, y, ] / W[y, 1] } else NA
    FLCore::FLQuant(array(A, c(na, ny, length(un), 1, 1, 1)),
                    dimnames = list(age = ab, year = yrs, unit = un, season = "all", area = "unique", iter = "1"),
                    units = if (numbers) "numbers" else "proportion")
  })
  FLCore::FLQuants(stats::setNames(out, gears))
}

#' Expected and observed conditional age at length
#'
#' The age-length keys of a fit as a table (an `FLQuant` has no second size dimension): proportions at (read) age
#' within each sampled length class, observed and expected, by fleet, year and sex.
#' @param fit a `flacc_fit`.
#' @return a data frame `gear, year, sex, len` (lower bound of the length bin), `age, n` (aged fish in the length
#'   class), `obs, exp`; NULL if the fit has no ALKs.
#' @export
flacc_alk <- function(fit) {
  s <- fit$setup; d <- fit$data; if (!length(s$alk)) return(NULL)
  r <- flacc_full_report(fit); ab <- d$age_bins %||% d$biol$ages
  do.call(rbind, lapply(seq_along(s$alk), function(k) {
    al <- s$alk[[k]]; E <- r$Ealk[[k]]; if (is.null(E)) return(NULL)
    do.call(rbind, lapply(seq_along(al$lc), function(c) {
      o <- al$N[, c]; if (sum(o) <= 0) return(NULL)
      data.frame(gear = al$gear, year = d$years[al$y], sex = al$sex, len = d$LB[al$lc[c]], age = ab, n = sum(o),
                 obs = o / sum(o), exp = E[, c] / sum(E[, c]))
    }))
  }))
}

#' All FLR objects of a fit
#'
#' One call for the FLR objects of a fit, as a list: the stock ([flacc2FLStockR()]) and the extractors [flacc_fa()],
#' [flacc_vb()], [flacc_index()], [flacc_q()], [flacc_len()], [flacc_age()], [flacc_alk()] and [flacc_sr()]. Use those functions for
#' their options (fleet groups, numbers instead of proportions, selected gears); this function uses their defaults.
#' Elements that do not apply to the fit are left out (`fa` in seasonal models, `indices` and `q` without indices,
#' `age` without age compositions, `alk` without age-length keys, `sr` with a stock-recruitment other than
#' Beverton-Holt or hockey stick).
#' @param fit a `flacc_fit`.
#' @param what elements to return, any of `"stock"`, `"fa"`, `"vb"`, `"indices"`, `"q"`, `"len"`, `"age"`, `"alk"`,
#'   `"sr"` (default all).
#' @param nsim iterations of the stock and the FLSR (1: the MLE; more: parameter draws, see [flacc2FLStockR()]).
#' @return a named list: `stock` (FLStockR), `fa` and `vb` (FLQuants by fleet), `indices` (list of FLIndices `exp`
#'   and `obs`), `q` (FLPar), `len` and `age` (lists of FLQuants `exp` and `obs`), `alk` (data frame), `sr` (FLSR).
#' @examples
#' \dontrun{
#' flr <- flacc_flr(fit)
#' flr$indices$exp; flr$len$obs; flr$q
#' flacc_flr(fit, what = c("stock", "vb"), nsim = 200)
#' }
#' @export
flacc_flr <- function(fit, what = c("stock", "fa", "vb", "indices", "q", "len", "age", "alk", "sr"), nsim = 1) {
  what <- match.arg(what, several.ok = TRUE)
  if (!requireNamespace("FLCore", quietly = TRUE)) stop("flacc_flr() needs FLCore")
  s <- fit$setup; d <- fit$data
  if (any(c("vb", "len", "age", "alk") %in% what)) fit$report <- flacc_full_report(fit)   # the model report once
  out <- list()
  if ("stock" %in% what) out$stock <- flacc2FLStockR(fit, nsim = nsim)
  if ("fa" %in% what && (s$nse %||% 1) == 1) out$fa <- flacc_fa(fit)
  if ("vb" %in% what) out$vb <- flacc_vb(fit)
  if ("indices" %in% what && s$ni > 0) out$indices <- list(exp = flacc_index(fit, "exp"), obs = flacc_index(fit, "obs"))
  if ("q" %in% what && s$ni > 0) out$q <- flacc_q(fit)
  if ("len" %in% what && any(vapply(d$comps, function(cp) sum(cp$obs) > 0, TRUE)))
    out$len <- list(exp = flacc_len(fit, "exp"), obs = flacc_len(fit, "obs"))
  if ("age" %in% what && length(d$caas)) out$age <- list(exp = flacc_age(fit, "exp"), obs = flacc_age(fit, "obs"))
  if ("alk" %in% what && length(s$alk)) out$alk <- flacc_alk(fit)
  if ("sr" %in% what && (fit$settings$sr %||% "bevholt") %in% c("bevholt", "hockey", "ricker", "rickerSV")) out$sr <- flacc_sr(fit, nsim = nsim)
  out
}
