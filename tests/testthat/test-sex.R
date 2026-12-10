test_that("ageing error matrix: rows sum to one, sd 0 is exact", {
  ae <- ageing_error(0:10, sd = 0.6)
  expect_equal(unname(rowSums(ae)), rep(1, 11))
  expect_equal(unname(ageing_error(0:5, sd = 0)), diag(6))
})

test_that("length keys by sex stack the sexes", {
  LB <- seq(0, 100, by = 2); ages <- 0:15
  g1 <- flacc_gtg(1, cv = 0.1); g2 <- flacc_gtg(1, cv = 0.12)
  gr <- list(c(linf = 90, k = 0.15, t0 = -0.5), c(linf = 70, k = 0.2, t0 = -0.4))
  P <- FLacc:::pla_sex(LB, ages, list(g1, g2), gr, 0.5)
  expect_equal(dim(P), c(2 * length(ages), length(LB)))
  expect_equal(P[seq_along(ages), ], FLacc:::pla_matrix(LB, ages, g1, 90, 0.15, -0.5, 0.5))
  expect_equal(unname(rowSums(P)), rep(1, nrow(P)), tolerance = 1e-10)
})

test_that("AD length keys equal the precomputed keys", {
  LB <- seq(0, 100, by = 2); ages <- 0:15
  g <- flacc_gtg(5, maxsd = 2, cv = 0.1)
  P0 <- FLacc:::pla_matrix(LB, ages, g, 90, 0.15, -0.5, 0.3)
  P1 <- FLacc:::pla_ad(LB, ages, g$z, g$cv_res / g$cv, 90, 0.15, -0.5, 0.1, 0.3)
  expect_equal(unname(P1), unname(P0), tolerance = 1e-5)
})

test_that("sexed length frequencies are read from the unit dimension", {
  skip_if_not_installed("FLCore")
  q <- FLCore::FLQuant(1, dimnames = list(len = c(10, 12), year = 2000:2001, unit = c("F", "M")))
  z <- FLacc:::flq_sex(q)
  expect_equal(sum(z$F), 4); expect_equal(sum(z$M), 4); expect_null(z$U)
  u <- FLacc:::flq_sex(FLCore::FLQuant(2, dimnames = list(len = c(10, 12), year = 2000)))
  expect_equal(sum(u$U), 4)
})

test_that("life history by sex", {
  lh <- list(F = list(linf = 100, k = 0.12, t0 = -0.5, M = 0.25, a = 1e-5, b = 3, L50 = 45, s = 0.7),
             M = list(linf = 70, k = 0.18, t0 = -0.5, M = 0.3, a = 1e-5, b = 3, L50 = 35))
  b <- flacc_biol(lh, sex_ratio = 0.5)
  expect_equal(b$nsex, 2); expect_equal(b$sexes, c("F", "M"))
  expect_equal(b$bs$M$linf, 70); expect_equal(b$h, 0.7)
  expect_equal(flacc_biol(lh$F)$nsex, 1)
})

test_that("Stock Synthesis example converts to FLacc data", {
  skip_if_not_installed("r4ss"); skip_if_not_installed("FLCore")
  d <- system.file("extdata", "simple_3.30.13", package = "r4ss")
  skip_if(!nzchar(d))
  cv <- ss3_to_flacc(d, verbose = FALSE)
  expect_s3_class(cv$data, "flacc_data")
  expect_equal(cv$data$biol$nsex, 2)
  expect_equal(range(cv$data$years), c(1971, 2001))
  expect_true(length(cv$data$caas) > 0)
  expect_equal(cv$data$indices$SURVEY2$sel, "R")
})
