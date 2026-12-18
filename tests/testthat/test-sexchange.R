# sex change: the equilibrium numbers per recruit equal a long projection of the model's own dynamics,
# annual (change on ageing) and seasonal (change at the start of every season)
test_that("sex change equilibrium equals a long projection", {
  na <- 21; ages <- 0:20; sexes <- c("F", "M")
  sc_set <- list(from = "M", a50 = 6, sd = 1.5, asym = 0.9)
  Z <- c(0.2 + 0.4 * plogis(ages - 4), 0.25 + 0.3 * plogis(ages - 5))      # sex-specific Z
  src <- c(1, 1:(na - 1)); src <- c(src, src + na); age0 <- c(1, na + 1); plus_pos <- c(na, 2 * na)
  wb <- c(0.5, 0.5)
  for (nse in c(1, 4)) {
    sc <- FLacc:::flacc_sexchange_setup(c(sc_set, timing = if (nse > 1) "season" else "age"), sexes, ages, 1, nse)
    neq <- FLacc:::eq_npr_num(Z, na, 2, wb, sc)
    N <- 0 * Z
    for (i in 1:500) {
      N[age0] <- wb
      for (q in seq_len(nse)) { N <- N * exp(-Z / nse); if (q < nse) N <- FLacc:::sc_apply(N, sc) }
      nx <- N[src]; nx[plus_pos] <- nx[plus_pos] + N[plus_pos]; nx[age0] <- 0; N <- FLacc:::sc_apply(nx, sc)
    }
    N[age0] <- wb
    expect_lt(max(abs(neq - N)) / max(N), 1e-10)
  }
})
