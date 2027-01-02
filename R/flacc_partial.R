# Partial F at age by fleet, apical F by fleet, and the partial impact of fleets on SSB (Wang et al. 2009).

#' F at age by fleet
#'
#' Partial F at age of each fleet as FLR objects, the counterpart of SS3's `fatage` (ss3om / FLRef `getFa()`). The
#' fleets' F at age add up to the `harvest` of [flacc2FLStockR()]: each age's (catch-consistent) F is split by the
#' fleets' catch numbers at that age, so `harvest * catch.n_f / catch.n` (exact for the model's catch by fleet).
#' Annual models.
#' @param fit a `flacc_fit`.
#' @param r its report (default: the fit's, rebuilt if needed).
#' @param units `"combined"` or `"sex"`.
#' @param groups optional named list of fleet groups to sum (e.g. `list(Trawl = c("OTB", "OTd", "OTS"))`); fleets not in
#'   a group keep their own name.
#' @return `FLQuants` of F at age (age x year x unit), one per fleet or group.
#' @export
flacc_fa_fleet <- function(fit, r = NULL, units = c("combined", "sex"), groups = NULL) {
  units <- match.arg(units); r <- r %||% flacc_full_report(fit); s <- fit$setup; d <- fit$data
  if ((s$nse %||% 1) > 1) stop("flacc_fa_fleet(): annual models only")
  k <- flacc_flr_keys(s, units); ny <- s$ny; nf <- s$nf
  M <- as.numeric(r$M_v %||% s$M_v); wt <- as.numeric(r$wt_v); mat <- as.numeric(r$mat_v); cwt <- as.numeric(r$cwt_v)
  Fm <- fleet_F(fit); if (!is.null(r$Fyear)) Fm <- r$Fyear
  A <- array(0, c(s$na, ny, k$nu, nf))
  for (y in seq_len(ny)) {
    N <- as.numeric(r$Nall[[y]]); Z <- as.numeric(r$Zall[[y]]); dz <- (1 - exp(-Z)) / Z * N
    CN <- (Z - M) * dz
    g <- flacc_flr_agg(N, N * exp(-Z), CN, CN * cwt, M, wt, mat, k)
    for (f in seq_len(nf)) {
      cf <- flacc_flr_sum(Fm[y, f] * as.numeric(vz_at(r, f, y)) * dz, k)
      A[, y, , f] <- array(ifelse(g$catch.n > 0, g$harvest * cf / g$catch.n, 0), c(s$na, k$nu))
    }
  }
  dn <- list(age = d$biol$ages, year = d$years, unit = k$unames)
  out <- stats::setNames(lapply(seq_len(nf), function(f) FLCore::FLQuant(array(A[, , , f], c(s$na, ny, k$nu, 1, 1, 1)), dimnames = dn, units = "f")),
                         d$fleets)
  if (!is.null(groups)) {
    gl <- c(groups, stats::setNames(as.list(setdiff(d$fleets, unlist(groups))), setdiff(d$fleets, unlist(groups))))
    out <- lapply(gl, function(g) Reduce(`+`, out[g]))
  }
  FLCore::FLQuants(out)
}

#' Apical F by fleet
#'
#' Partial (apical) F of each fleet or group over the years, as GFCM's partial-F plot: the largest F at age of the
#' fleet (`type = "age"`, from [flacc_fa_fleet()], sexes combined, the SS3 / ss3om definition), or FLacc's own apical F
#' at length (`type = "length"`: selectivity at length scaled to a maximum of 1; for a group, the sum).
#' @param fit a `flacc_fit`.
#' @param groups optional named list of fleet groups.
#' @param type `"age"` or `"length"`.
#' @param spinup show the spin-up years before the first data year (default `FALSE`).
#' @return a ggplot (data as attribute `"fapic"`).
#' @export
plot_fapic_flacc <- function(fit, groups = NULL, type = c("age", "length"), spinup = FALSE) {
  type <- match.arg(type); d <- fit$data
  if (type == "age") {
    fa <- flacc_fa_fleet(fit, groups = groups)
    df <- do.call(rbind, lapply(names(fa), function(g) data.frame(fleet = g, year = d$years, F = apply(fa[[g]]@.Data[, , 1, 1, 1, 1, drop = FALSE], 2, max))))
  } else {
    Fm <- fleet_F(fit); if (!is.null(fit$report$Fyear)) Fm <- fit$report$Fyear; colnames(Fm) <- d$fleets
    gl <- if (is.null(groups)) stats::setNames(as.list(d$fleets), d$fleets) else
      c(groups, stats::setNames(as.list(setdiff(d$fleets, unlist(groups))), setdiff(d$fleets, unlist(groups))))
    df <- do.call(rbind, lapply(names(gl), function(g) data.frame(fleet = g, year = d$years, F = rowSums(Fm[, gl[[g]], drop = FALSE]))))
  }
  if (!spinup) df <- df[!df$year %in% flacc_spinup_years(fit), ]
  df$fleet <- factor(df$fleet, levels = unique(df$fleet))
  cols <- stats::setNames(flacc_sscol(nlevels(df$fleet)), levels(df$fleet))
  p <- ggplot2::ggplot(df, ggplot2::aes(.data$year, .data$F, colour = .data$fleet)) + ggplot2::geom_line(linewidth = 0.9) +
    ggplot2::scale_colour_manual(values = cols) +
    ggplot2::labs(x = NULL, y = if (type == "age") expression(F[apic] ~ "(largest F at age)") else expression(F[apic] ~ "(at length)"), colour = NULL) +
    ggplot2::theme_bw() + ggplot2::theme(panel.grid.minor = ggplot2::element_blank(), legend.position = "right")
  attr(p, "fapic") <- df
  p
}

# replay of the model's annual dynamics with the fleets' F multiplied by fmult (vector by fleet), same initial numbers,
# stock-recruitment, recruitment deviations and regimes as the fit; returns SSB, recruitment and catch by year
flacc_replay <- function(fit, r, pl, fmult, Fel = NULL) {
  s <- fit$setup; st <- fit$settings; ny <- s$ny; nf <- s$nf
  if ((s$nse %||% 1) > 1) stop("partial impact: annual models only")
  M <- as.numeric(r$M_v %||% s$M_v); wt <- as.numeric(r$wt_v); mat <- as.numeric(r$mat_v); cwt <- as.numeric(r$cwt_v)
  Fm <- if (!is.null(r$Fyear)) r$Fyear else fleet_F(fit)
  R0 <- r$R0; S0 <- r$SSB0; h <- r$h %||% fit$data$biol$h; sigR <- r$sigR %||% s$sigR
  rtype <- st$rec_regime_type %||% "R0"; sr <- st$sr %||% "bevholt"
  srf <- function(S, R0, S0) {
    if (sr == "bevholt") return(4 * h * R0 * S / (S0 * (1 - h) + S * (5 * h - 1)))
    if (sr == "survival") return(sr_survival(S, R0, S0, st$sr.zfrac, st$sr.beta))
    if (sr != "hockey") return(sr_curve(S, R0, S0, sr, h, list(c = st$sr.c, gamma = st$sr.gamma)))
    bp <- r$bp %||% (0.2 / h); Sb <- bp * S0; gm2 <- ((st$hs.gamma %||% 0.1) * Sb)^2 / 4
    g <- function(x) x + sqrt(Sb^2 + gm2) - sqrt((x - Sb)^2 + gm2); R0 * g(S) / g(S0)
  }
  rdev <- as.numeric(pl$rdev); badj <- rep_len(s$badj %||% 1, ny)
  N <- as.numeric(r$Nall[[1]]); SSB <- R <- C <- numeric(ny)
  for (y in seq_len(ny)) {
    if (y > 1) {
      Sy <- sum(N * wt * mat); mR <- if (!is.null(r$rmult_y)) r$rmult_y[y] else 1
      Ry <- (if (rtype == "R0") srf(Sy, R0 * mR, S0 * mR) else mR * srf(Sy, R0, S0)) *
        (if (s$rec_on[y]) exp(rdev[y] - 0.5 * badj[y] * sigR^2) else 1)
      N[s$age0] <- Ry * s$wb
    }
    SSB[y] <- sum(N * wt * mat); R[y] <- sum(N[s$age0])
    Fv <- 0; for (f in which(fmult != 0)) Fv <- Fv + fmult[f] * (if (is.null(Fel)) Fm[y, f] * as.numeric(vz_at(r, f, y)) else Fel[[y]][[f]])
    Z <- M + Fv; C[y] <- sum(Fv / Z * N * (1 - exp(-Z)) * cwt)
    sv <- N * exp(-Z); nx <- sv[s$src]; nx[s$plus_pos] <- nx[s$plus_pos] + sv[s$plus_pos]; N <- sc_apply(nx, s$sc)
  }
  list(SSB = SSB, R = R, C = C)
}

#' Partial impact of fleets on SSB
#'
#' The impact of each fleet (or group) on the spawning biomass, after Wang et al. (2009): the model's dynamics are
#' replayed without fishing, then adding the fleets one at a time with their estimated F, with the same initial
#' numbers, stock-recruitment curve and recruitment deviations; the SSB lost at each step is the impact of the fleet
#' added. With all fleets the replay is the fitted model (checked: `max_rel_diff`). The order matters where fleets
#' interact through the stock; the default adds the fleet with the largest total catch first (as GFCM's plots).
#' @param fit a `flacc_fit` (annual).
#' @param groups optional named list of fleet groups (added as a unit).
#' @param order names of fleets or groups in the order they are added (default by decreasing catch).
#' @return list: `ssb` (data frame year, set, SSB: "Unfished", then cumulative sets, the last being all fleets),
#'   `impact` (year, fleet, SSB lost), `order`, `max_rel_diff` (all-fleet replay against the fit).
#' @references Wang, S.-P., Maunder, M.N., Aires-da-Silva, A. and Bayliff, W.H. (2009). Evaluating fishery impacts:
#'   application to bigeye tuna (Thunnus obesus) in the eastern Pacific Ocean. Fisheries Research 99: 106-111.
#' @export
flacc_partial_impact <- function(fit, groups = NULL, order = NULL) {
  r <- flacc_full_report(fit); d <- fit$data
  pl <- (flacc_obj(fit))$obj$env$parList(fit$opt$par)
  gl <- if (is.null(groups)) stats::setNames(as.list(d$fleets), d$fleets) else
    c(groups, stats::setNames(as.list(setdiff(d$fleets, unlist(groups))), setdiff(d$fleets, unlist(groups))))
  cg <- vapply(gl, function(g) sum(d$C[, g]), 0)
  order <- order %||% names(sort(cg, decreasing = TRUE))
  sets <- c(list(Unfished = character(0)), stats::setNames(lapply(seq_along(order), function(i) unlist(gl[order[seq_len(i)]])),
                                                            vapply(seq_along(order), function(i) paste(order[seq_len(i)], collapse = " + "), "")))
  Fm <- if (!is.null(r$Fyear)) r$Fyear else fleet_F(fit)
  Fel <- lapply(seq_len(fit$setup$ny), function(y) lapply(seq_along(d$fleets), function(f) Fm[y, f] * as.numeric(vz_at(r, f, y))))
  ssb <- lapply(names(sets), function(nm) data.frame(year = d$years, set = nm,
                                                    SSB = flacc_replay(fit, r, pl, as.numeric(d$fleets %in% sets[[nm]]), Fel)$SSB))
  ssb <- do.call(rbind, ssb)
  imp <- do.call(rbind, lapply(seq_along(order), function(i) {
    a <- ssb$SSB[ssb$set == names(sets)[i]]; b <- ssb$SSB[ssb$set == names(sets)[i + 1]]
    data.frame(year = d$years, fleet = order[i], impact = pmax(a - b, 0))
  }))
  list(ssb = ssb, impact = imp, order = order, current = ssb$SSB[ssb$set == names(sets)[length(sets)]], spin_years = flacc_spinup_years(fit),
       max_rel_diff = max(abs(ssb$SSB[ssb$set == names(sets)[length(sets)]] / r$SSB - 1)))
}

#' Plot the partial impact of fleets on SSB
#'
#' Stacked areas, as GFCM's partial impact plot: the current SSB (white, outlined) and on top of it the SSB lost to each
#' fleet, so the upper edge is the SSB without fishing; dashed lines for reference points.
#' @param x output of [flacc_partial_impact()].
#' @param refpts optional named vector of SSB reference points (e.g. `c(Btgt = , Bpa = , Blim = )`), drawn green,
#'   orange, red.
#' @param spinup show the spin-up years before the first data year (default `FALSE`).
#' @return a ggplot.
#' @export
plot_partial_impact <- function(x, refpts = NULL, spinup = FALSE) {
  if (!spinup && length(x$spin_years)) {
    k <- !x$ssb$year[x$ssb$set == x$ssb$set[1]] %in% x$spin_years
    x$current <- x$current[k]; x$ssb <- x$ssb[!x$ssb$year %in% x$spin_years, ]; x$impact <- x$impact[!x$impact$year %in% x$spin_years, ]
  }
  cur <- data.frame(year = unique(x$ssb$year), fleet = "current", impact = x$current)
  df <- rbind(cur, x$impact); lv <- c(rev(x$order), "current")
  df$fleet <- factor(df$fleet, levels = lv)
  cols <- c(stats::setNames(flacc_sscol(length(x$order)), x$order), current = "white")
  p <- ggplot2::ggplot(df, ggplot2::aes(.data$year, .data$impact, fill = .data$fleet)) +
    ggplot2::geom_area(colour = NA) +
    ggplot2::geom_line(data = cur, ggplot2::aes(.data$year, .data$impact), inherit.aes = FALSE, linewidth = 0.6) +
    ggplot2::scale_fill_manual(values = cols, breaks = c(x$order, "current"), labels = c(x$order, "current (with all fleets)")) +
    ggplot2::labs(x = NULL, y = "SSB", fill = NULL) + ggplot2::theme_bw() +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank(), legend.position = "right")
  if (!is.null(refpts)) {
    rl <- data.frame(v = as.numeric(refpts), nm = names(refpts), col = c("darkgreen", "orange", "red", "grey40")[seq_along(refpts)])
    p <- p + ggplot2::geom_hline(yintercept = rl$v, colour = rl$col, linetype = 2, linewidth = 0.7) +
      ggplot2::annotate("text", x = min(df$year), y = rl$v, label = rl$nm, colour = rl$col, hjust = 0, vjust = -0.3, size = 3)
  }
  p
}

#' Equilibrium curves and conservative SSB proxies
#'
#' Equilibrium yield, SSB and recruitment over F for the current selectivity and fleet mix (mean of the last `nyears`),
#' as ss3diags' `SSplot_eqcurves()`, to choose a biomass target that is more conservative than SSBmsy (risky with high
#' steepness): the largest SSB/SSB0 at which the equilibrium yield is still `pmsy` (default 95%) of MSY, and the yield
#' and F of SSB/SSB0 proxies (e.g. 30, 35, 40%).
#' @param fit a `flacc_fit`.
#' @param pmsy share of MSY for the conservative bound.
#' @param bref SSB/SSB0 proxies.
#' @param nyears years of selectivity and fleet mix.
#' @return list: `curve` (F apical, Fbar, SSB, SSB/SSB0, yield, yield/MSY, recruitment), `refs` (table of MSY, the
#'   `pmsy` bound and the proxies: SSB/SSB0, SSB, Fbar, F apical, yield, yield/MSY), and `btgt`: the Btgt proxy chosen
#'   from `select`.
#' @param select candidate SSB/SSB0 proxies for Btgt, most conservative first: the first whose equilibrium yield is at
#'   least `pmsy` of MSY is chosen, otherwise the last (default SSB35, else SSB30; never below SSB30).
#' @export
flacc_eqcurves <- function(fit, pmsy = 0.95, bref = c(0.3, 0.35, 0.4), nyears = 3, select = c(0.35, 0.3)) {
  r <- flacc_full_report(fit); yrs <- fit$data$years
  d <- fwd_draw(fit, r, utils::tail(yrs, nyears), yrs, NULL, (flacc_obj(fit))$obj$env$parList(fit$opt$par)$rdev)
  eq <- function(F) { e <- fwd_eq(F, d); R <- eq_recruit(e[["SBPR"]], d$sr, d$R0e, d$S0e, d$h, d$bp, d$gamma, d$zfrac, d$sbeta, d$srpars)
    c(F = F, SSB = R * e[["SBPR"]], Y = R * e[["YPR"]], R = R) }
  Fmax <- 0.05; while (Fmax < 20 && eq(Fmax)[["SSB"]] > 0.005 * d$S0e) Fmax <- Fmax * 1.5
  cv <- as.data.frame(t(vapply(seq(0, Fmax, length.out = 400), eq, numeric(4))))
  cv <- cv[cv$SSB > 0, ]
  fb_ratio <- flacc_eq_fbar_flr(fit, d, d$rp[["Fmsy"]]) / d$rp[["Fmsy"]]
  cv$Fbar <- vapply(cv$F, function(F) if (F == 0) 0 else flacc_eq_fbar_flr(fit, d, F), 0)
  MSY <- d$rp[["MSY"]]; cv$dep <- cv$SSB / d$S0e; cv$Yrel <- cv$Y / MSY
  at_dep <- function(b) { F <- stats::uniroot(function(F) eq(F)[["SSB"]] / d$S0e - b, c(0, Fmax))$root; e <- eq(F)
    c(dep = b, SSB = e[["SSB"]], Fbar = flacc_eq_fbar_flr(fit, d, F), F = F, Y = e[["Y"]], Yrel = e[["Y"]] / MSY) }
  # conservative side: F below Fmsy where yield = pmsy MSY
  Fl <- stats::uniroot(function(F) eq(F)[["Y"]] - pmsy * MSY, c(0, d$rp[["Fmsy"]]))$root
  bl <- eq(Fl)[["SSB"]] / d$S0e
  refs <- rbind(MSY = at_dep(d$rp[["SSBmsy"]] / d$S0e), at_dep(bl), do.call(rbind, lapply(bref, at_dep)))
  rownames(refs) <- c("MSY", sprintf("%g%% MSY (upper SSB)", 100 * pmsy), sprintf("SSB%g", 100 * bref))
  refs <- as.data.frame(refs)
  # Btgt proxy: the first of `select` (most conservative first) that still gives pmsy of MSY, never below the last
  cand <- vapply(select, function(b) at_dep(b)[["Yrel"]], 0)
  ok <- which(cand >= pmsy - 1e-9)
  btgt <- if (length(ok)) select[ok[1]] else utils::tail(select, 1)
  list(curve = cv, refs = refs, pmsy = pmsy, MSY = MSY, SSB0 = d$S0e, h = d$h,
       btgt = c(btgt = btgt, at_dep(btgt)), select = select)
}

#' Plot equilibrium curves with the 95% MSY line
#'
#' Yield / MSY against SSB/SSB0 and against Fbar (ss3diags `SSplot_eqcurves()`): MSY (green), the `pmsy` line, the
#' largest SSB/SSB0 still giving `pmsy` of MSY (dashed blue) and the SSB/SSB0 proxies (grey, labelled with their yield).
#' @param x a `flacc_fit` or the output of [flacc_eqcurves()].
#' @param ... passed to [flacc_eqcurves()].
#' @return a ggplot (patchwork of two panels if patchwork is installed).
#' @export
plot_eqcurves_flacc <- function(x, ...) {
  e <- if (inherits(x, "flacc_fit") || !is.null(x$setup)) flacc_eqcurves(x, ...) else x
  rf <- e$refs; rf$what <- rownames(rf); px <- rf[grepl("^SSB", rf$what), ]
  th <- ggplot2::theme_bw() + ggplot2::theme(panel.grid.minor = ggplot2::element_blank())
  base <- function(xv, xl, xr) {
    ggplot2::ggplot(e$curve, ggplot2::aes(.data[[xv]], .data$Yrel)) + ggplot2::geom_line(linewidth = 0.9) +
      ggplot2::geom_hline(yintercept = c(1, e$pmsy), linetype = c(1, 2), colour = c("darkgreen", "grey40")) +
      ggplot2::geom_vline(xintercept = rf[1, xr], colour = "darkgreen") +
      ggplot2::geom_vline(xintercept = rf[2, xr], colour = "#2166AC", linetype = 2) +
      ggplot2::geom_vline(xintercept = px[[xr]], colour = "grey50", linetype = 3) +
      (if (!is.null(e$btgt)) ggplot2::geom_vline(xintercept = e$btgt[[xr]], colour = "#E31A1C", linewidth = 0.8)) +
      (if (!is.null(e$btgt)) ggplot2::annotate("text", x = e$btgt[[xr]], y = 0.45, label = sprintf("Btgt = SSB%g", 100 * e$btgt[["btgt"]]), colour = "#E31A1C", size = 3, hjust = -0.05)) +
      ggplot2::annotate("text", x = px[[xr]], y = 0.06 + 0.1 * (seq_len(nrow(px)) - 1), label = sprintf("%s: %.1f%%", px$what, 100 * px$Yrel),
                        size = 2.6, hjust = -0.05) +
      ggplot2::annotate("text", x = rf[1, xr], y = 1.03, label = "MSY", colour = "darkgreen", size = 3, hjust = -0.1) +
      ggplot2::annotate("text", x = rf[2, xr], y = e$pmsy - 0.05, label = sprintf("%g%% MSY", 100 * e$pmsy), colour = "#2166AC", size = 3, hjust = -0.1) +
      ggplot2::coord_cartesian(ylim = c(0, 1.08)) + ggplot2::labs(x = xl, y = "Equilibrium yield / MSY") + th
  }
  p1 <- base("dep", "SSB / SSB0", "dep") + ggplot2::coord_cartesian(xlim = c(0, 1), ylim = c(0, 1.08))
  p2 <- base("Fbar", "Fbar", "Fbar") + ggplot2::coord_cartesian(xlim = c(0, min(max(e$curve$Fbar), 3 * e$refs$Fbar[1])), ylim = c(0, 1.08))
  if (requireNamespace("patchwork", quietly = TRUE)) patchwork::wrap_plots(p1, p2) +
    patchwork::plot_annotation(caption = sprintf("h = %.2f. Green: MSY; blue dashed: largest SSB/SSB0 with %g%% of MSY; grey: SSB/SSB0 proxies with their equilibrium yield%s.", e$h, 100 * e$pmsy,
                                                if (is.null(e$btgt)) "" else sprintf("; red: chosen Btgt = SSB%g", 100 * e$btgt[["btgt"]])))
  else p1
}
