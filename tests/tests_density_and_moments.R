library(testthat)
library(here)

source(here("scripts", "phase-type-density-and-moments.R"))

test_that("tmrca_density is a valid probability density (non-negative, integrates to 1)", {
  # Example: 3-state hypoexponential (Kingman coalescent for n = 3: rates 3 and 1)
  Q <- matrix(c(
    -3,  3, 0,
    0, -1, 1,
    0,  0, 0
  ), nrow = 3, byrow = TRUE)
  
  f <- tmrca_density(Q)
  
  # 1. Vectorization and support: 0 for x < 0, >= 0 for x >= 0
  expect_equal(f(c(-5, -0.01)), c(0, 0))
  grid <- seq(0, 20, length.out = 200)
  vals <- f(grid)
  expect_length(vals, length(grid))
  expect_true(all(vals >= 0))
  
  # 2. Integrates to 1 over [0, Inf)
  total_mass <- integrate(f, lower = 0, upper = Inf)$value
  expect_equal(total_mass, 1, tolerance = 1e-6)
})

test_that("tmrca_density matches closed-form Exponential and Hypoexponential densities", {
  # Case 1: 2x2 matrix (tests drop = FALSE edge case) -> Exp(rate = 2.5)
  lambda <- 2.5
  Q_exp <- matrix(c(-lambda, lambda, 0, 0), nrow = 2, byrow = TRUE)
  f_exp <- tmrca_density(Q_exp)
  x <- c(0, 0.2, 1, 3.5)
  expect_equal(f_exp(x), dexp(x, rate = lambda), tolerance = 1e-10)
  
  # Case 2: Sum of Exp(3) + Exp(1) -> f(x) = (3/2) * (exp(-x) - exp(-3x))
  Q_hypo <- matrix(c(
    -3,  3, 0,
    0, -1, 1,
    0,  0, 0
  ), nrow = 3, byrow = TRUE)
  f_hypo <- tmrca_density(Q_hypo)
  expected <- 1.5 * (exp(-x) - exp(-3 * x))
  expect_equal(f_hypo(x), expected, tolerance = 1e-10)
})

test_that("tmrca_moments matches numerical integration of tmrca_density", {
  Q <- matrix(c(
    -3,  3, 0,
    0, -1, 1,
    0,  0, 0
  ), nrow = 3, byrow = TRUE)
  
  f <- tmrca_density(Q)
  m <- tmrca_moments(Q)
  
  # 0th, 1st, 2nd, and 3rd moments
  expect_equal(m(0), 1)
  expect_equal(m(1), integrate(function(x) x * f(x), 0, Inf)$value, tolerance = 1e-5)
  expect_equal(m(2), integrate(function(x) x^2 * f(x), 0, Inf)$value, tolerance = 1e-5)
  expect_equal(m(3), integrate(function(x) x^3 * f(x), 0, Inf)$value, tolerance = 1e-4)
  
  # Exact check for Exp(3) + Exp(1): E[T] = 1/3 + 1 = 4/3, Var(T) = 1/9 + 1 = 10/9
  expect_equal(m(1), 4 / 3, tolerance = 1e-12)
  expect_equal(m(2) - m(1)^2, 10 / 9, tolerance = 1e-12)
})