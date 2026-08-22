library(testthat)
library(eiIT)

# Datos mínimos para los tests
votes1 <- data.frame(
  P1 = c(16, 4, 13, 6, 1, 16, 6, 17, 48, 14),
  P2 = c( 8, 3,  0, 5, 1,  4, 7,  6, 28,  8),
  P3 = c(38,11, 11, 3,13, 39,14, 34,280, 84)
)
votes2 <- data.frame(
  C1 = c( 2, 1, 2, 2, 0,  4, 0,  4, 19, 14),
  C2 = c( 7, 3, 1, 7, 2,  5, 3, 10, 21,  6),
  C3 = c(78, 7,28,42,28, 84,49, 85,260,100)
)

# Datos para el escenario simultaneous (totales por fila deben coincidir)
votes1s <- data.frame(
  P1 = c(10, 5, 8, 12),
  P2 = c( 5,10, 7,  8)
)
votes2s <- data.frame(
  C1 = rowSums(votes1s) - c(7, 9, 6, 11),
  C2 = c(7, 9, 6, 11)
)

test_that("ei_it returns eiit object", {
  fit <- ei_it(votes1, votes2)
  expect_s3_class(fit, "eiit")
})

test_that("VTM rows sum to 1", {
  fit <- ei_it(votes1, votes2)
  expect_true(all(abs(rowSums(fit$VTM) - 1) < 0.01))
})

test_that("VTM entries are non-negative", {
  fit <- ei_it(votes1, votes2)
  expect_true(all(fit$VTM >= 0))
})

test_that("VTM.first rows sum to 1", {
  fit <- ei_it(votes1, votes2)
  expect_true(all(abs(rowSums(fit$VTM.first) - 1) < 0.01))
})

test_that("VTM.gme rows sum to 1", {
  fit <- ei_it(votes1, votes2)
  expect_true(all(abs(rowSums(fit$VTM.gme) - 1) < 0.01))
})

test_that("dimensions are correct", {
  fit <- ei_it(votes1, votes2)
  expect_equal(nrow(fit$VTM), ncol(votes1))
  expect_equal(ncol(fit$VTM), ncol(votes2))
})

test_that("VTM.units has correct dimensions", {
  fit <- ei_it(votes1, votes2)
  expect_equal(dim(fit$VTM.units),
               c(ncol(votes1), ncol(votes2), nrow(votes1)))
})

test_that("confidence intervals are within [0, 1]", {
  fit <- ei_it(votes1, votes2, confidence = 0.95)
  expect_true(all(fit$VTM.lower >= 0))
  expect_true(all(fit$VTM.upper <= 1))
  expect_true(all(fit$VTM.lower <= fit$VTM.upper))
})

test_that("simultaneous scenario gives valid result", {
  fit <- ei_it(votes1s, votes2s, census.changes = "simultaneous")
  expect_s3_class(fit, "eiit")
  expect_true(all(abs(rowSums(fit$VTM) - 1) < 0.01))
})

test_that("init = random gives valid result", {
  fit <- ei_it(votes1, votes2, init = "random")
  expect_s3_class(fit, "eiit")
  expect_true(all(abs(rowSums(fit$VTM) - 1) < 0.01))
})

test_that("ipf = FALSE gives valid result", {
  fit <- ei_it(votes1, votes2, ipf = FALSE)
  expect_s3_class(fit, "eiit")
  expect_true(all(fit$VTM >= 0))
})
