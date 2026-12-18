# seasons of unequal length, hybrid F over a season, retention setup

test_that("season durations and season of a time", {
  expect_equal(FLacc:::flacc_season_dur(NULL, 4), rep(0.25, 4))
  expect_equal(FLacc:::flacc_season_dur(c(3, 3, 6), 3), c(0.25, 0.25, 0.5))
  expect_error(FLacc:::flacc_season_dur(c(1, 2), 3))
  st <- c(0, 0.25, 0.5)
  expect_equal(FLacc:::flacc_season_of(c(0, 0.1, 0.25, 0.49, 0.5, 0.99, 1), st), c(1, 1, 2, 2, 3, 3, 3))
})

test_that("hybrid F takes the catch over a season of length dt", {
  na <- 10; N <- 1000 * exp(-0.3 * (0:(na - 1))); M <- rep(0.3, na)
  vz <- list(plogis(0:(na - 1) - 2), plogis(0:(na - 1) - 4)); cw <- seq(0.1, 1, length.out = na)
  C <- c(30, 20); dt <- 0.25
  Fq <- FLacc:::hybrid_F(c(0.1, 0.1), N, M, vz, cw, C, c(TRUE, TRUE), niter = 20, dt = dt)
  Z <- M + Fq[1] * vz[[1]] + Fq[2] * vz[[2]]
  Cp <- vapply(1:2, function(f) sum(Fq[f] * vz[[f]] / Z * N * (1 - exp(-Z * dt)) * cw), 0)
  expect_equal(Cp, C, tolerance = 1e-6)
  # with a retained-catch vector: the retained catch is taken
  yv <- list(vz[[1]] * cw * 0.5, NULL)
  Fr <- FLacc:::hybrid_F(c(0.1, 0.1), N, M, vz, cw, C, c(TRUE, TRUE), niter = 20, dt = dt, yv = yv)
  Z <- M + Fr[1] * vz[[1]] + Fr[2] * vz[[2]]
  expect_equal(sum(Fr[1] * yv[[1]] / Z * N * (1 - exp(-Z * dt))), C[1], tolerance = 1e-6)
})

test_that("retention setup checks fleets, parameters and linked samples", {
  d <- list(fleets = c("A", "B"), gears = c("A", "B", "S", "Ad"), sel_fun = list("logistic", "logistic", "logistic", "logistic"))
  r <- FLacc:::flacc_retention_setup(list(retention = list(B = list(infl = 20, width = 2, dmort = 0.5, est = c(TRUE, FALSE))),
                                          comp_fleet = list(Ad = "A"), comp_part = list(Ad = "discard")), d)
  expect_equal(r$f, 2); expect_equal(unname(r$dmort), 0.5); expect_equal(as.vector(r$est), c(TRUE, FALSE))
  expect_equal(r$link, c(NA, NA, NA, 1)); expect_equal(r$part[4], "discard")
  expect_error(FLacc:::flacc_retention_setup(list(retention = list(Z = list(infl = 1, width = 1))), d))
  expect_error(FLacc:::flacc_retention_setup(list(retention = list(A = list(infl = 1))), d))
  expect_null(FLacc:::flacc_retention_setup(list(), d))
})

test_that("area setup assigns fleets, gears and indices", {
  d <- list(fleets = c("A", "B"), gears = c("A", "B", "S"), indices = list(I1 = list(sel = "S"), I2 = list(sel = "A")),
            years = 2000:2010)
  a <- FLacc:::flacc_area_setup(list(names = c("N", "S"), fleets = c(A = "N", B = "S"), gears = c(S = "S"),
                                     rec_frac = c(3, 1), dev = list(years = c(2005, 2010), sd = 0.2)), d)
  expect_equal(a$n, 2); expect_equal(a$frac0, c(0.75, 0.25))
  expect_equal(a$fleet, c(1L, 2L)); expect_equal(a$gear, c(1L, 2L, 2L)); expect_equal(a$index, c(2L, 1L))
  expect_equal(a$dev$yi, 6:11); expect_equal(a$dev$type, "rw")
  expect_null(FLacc:::flacc_area_setup(NULL, d))
  expect_error(FLacc:::flacc_area_setup(list(names = c("N", "S"), fleets = c(Z = "N")), d))
  expect_error(FLacc:::flacc_area_setup(list(names = c("N", "S"), fleets = c(A = "X")), d))
})
