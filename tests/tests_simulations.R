library(testthat)
library(here)

source(here("scripts", "simulations.R"))

# ==============================================================================
# 1. Tests for simulate_two_islands()
# ==============================================================================

test_that("simulate_two_islands returns a valid trajectory to absorption", {
  set.seed(123)
  df <- simulate_two_islands(n = 4, m = 3, g1 = 1.2, g2 = 0.8, m12 = 0.5, m21 = 0.4)
  
  expect_s3_class(df, "data.frame")
  expect_named(df, c("time", "a", "b", "total", "event"))
  
  # Boundary states
  expect_equal(df$time[1], 0)
  expect_equal(df$a[1], 4L)
  expect_equal(df$b[1], 3L)
  expect_equal(df$event[1], "start")
  expect_equal(df$total[nrow(df)], 1L)
  
  # Invariants across all steps
  expect_true(all(df$a >= 0L & df$b >= 0L))
  expect_equal(df$total, df$a + df$b)
  expect_true(all(diff(df$time) >= 0))
  expect_true(all(diff(df$total) %in% c(-1L, 0L)))
  
  # Every jump matches its event label
  da <- diff(df$a)
  db <- diff(df$b)
  ev <- df$event[-1]
  expect_true(all(
    (ev == "coal_1"   & da == -1L & db ==  0L) |
      (ev == "coal_2"   & da ==  0L & db == -1L) |
      (ev == "mig_1to2" & da == -1L & db ==  1L) |
      (ev == "mig_2to1" & da ==  1L & db == -1L)
  ))
})

test_that("simulate_two_islands handles edge cases cleanly", {
  # Already absorbed at start: (1, 0) and (0, 1)
  df_10 <- simulate_two_islands(n = 1, m = 0)
  expect_equal(nrow(df_10), 1L)
  expect_equal(df_10$time, 0)
  expect_equal(df_10$total, 1L)
  
  df_01 <- simulate_two_islands(n = 0, m = 1)
  expect_equal(nrow(df_01), 1L)
  expect_equal(df_01$total, 1L)
  
  # Zero migration with lineages in both islands: stops at (1, 1) without infinite loop
  set.seed(42)
  df_nomig <- simulate_two_islands(n = 3, m = 2, g1 = 1, g2 = 1, m12 = 0, m21 = 0)
  expect_false(any(df_nomig$event %in% c("mig_1to2", "mig_2to1")))
  expect_equal(c(df_nomig$a[nrow(df_nomig)], df_nomig$b[nrow(df_nomig)]), c(1L, 1L))
})

test_that("simulate_two_islands validates inputs", {
  expect_error(simulate_two_islands(n = 0, m = 0))
  expect_error(simulate_two_islands(n = -1, m = 2))
  expect_error(simulate_two_islands(n = 1.5, m = 1))
  expect_error(simulate_two_islands(n = 2, m = 1, g1 = -1))
  expect_error(simulate_two_islands(n = 2, m = 1, m12 = NA))
})

test_that("simulate_two_islands empirical mean TMRCA matches exact 2-lineage theory", {
  # Symmetric 2-island theory: E[TMRCA | (1, 1)] = 2 / gamma + 1 / (2 * mu)
  gamma <- 1.5
  mu <- 0.5
  expected_mean <- 2 / gamma + 1 / (2 * mu)
  
  set.seed(2026)
  n_rep <- 3000L
  tmrcas <- replicate(n_rep, {
    df <- simulate_two_islands(n = 1, m = 1, g1 = gamma, g2 = gamma, m12 = mu, m21 = mu)
    df$time[nrow(df)]
  })
  
  se <- stats::sd(tmrcas) / sqrt(n_rep)
  expect_lt(abs(mean(tmrcas) - expected_mean), 4 * se)
})

# ==============================================================================
# 2. Tests for simulate_nested_kingman()
# ==============================================================================

test_that("simulate_nested_kingman returns exact step structure and invariants", {
  set.seed(123)
  n <- 3L
  s <- 4L
  df <- simulate_nested_kingman(n = n, s = s, c_rate = 1.5, g_rate = 0.8)
  
  expect_s3_class(df, "data.frame")
  expect_named(df, c("time", "S", "N", "event"))
  
  # Exact deterministic jump count: (s - 1) species mergers + (n * s - 1) gene coalescences
  expect_equal(nrow(df), s + n * s - 1L)
  expect_equal(sum(df$event == "species_merger"), s - 1L)
  expect_equal(sum(df$event == "gene_coalescence"), n * s - 1L)
  
  # Boundary states
  expect_equal(df$time[1], 0)
  expect_equal(c(df$S[1], df$N[1]), c(s, n * s))
  expect_equal(df$event[1], "start")
  expect_equal(c(df$S[nrow(df)], df$N[nrow(df)]), c(1L, 1L))
  
  # Monotonicity and state-space invariants
  expect_true(all(diff(df$time) >= 0))
  expect_true(all(df$S >= 1L & df$S <= df$N))
  
  dS <- diff(df$S)
  dN <- diff(df$N)
  ev <- df$event[-1]
  expect_true(all(
    (ev == "species_merger"   & dS == -1L & dN ==  0L) |
      (ev == "gene_coalescence" & dS ==  0L & dN == -1L)
  ))
})

test_that("simulate_nested_kingman handles edge cases cleanly", {
  # Single species, single gene: already absorbed
  df_11 <- simulate_nested_kingman(n = 1, s = 1)
  expect_equal(nrow(df_11), 1L)
  expect_equal(df_11$time, 0)
  expect_equal(c(df_11$S, df_11$N), c(1L, 1L))
  
  # Single gene per species: first jump MUST be a species merger
  set.seed(7)
  df_14 <- simulate_nested_kingman(n = 1, s = 4)
  expect_equal(df_14$event[2], "species_merger")
  expect_equal(nrow(df_14), 4L + 4L - 1L)
})

test_that("simulate_nested_kingman validates inputs", {
  expect_error(simulate_nested_kingman(n = 0, s = 2))
  expect_error(simulate_nested_kingman(n = 2, s = 0))
  expect_error(simulate_nested_kingman(n = 1.5, s = 2))
  expect_error(simulate_nested_kingman(n = 2, s = 2, c_rate = 0))
  expect_error(simulate_nested_kingman(n = 2, s = 2, g_rate = -1))
})

test_that("simulate_nested_kingman empirical mean TMRCA matches exact theory", {
  # For n = 1, s = 2, c_rate = 1, g_rate = 2:
  # Species merge in Exp(1), then the 2 genes coalesce in Exp(2) -> E[TMRCA] = 1 + 0.5 = 1.5
  set.seed(2026)
  n_rep <- 3000L
  tmrcas <- replicate(n_rep, {
    df <- simulate_nested_kingman(n = 1, s = 2, c_rate = 1, g_rate = 2)
    df$time[nrow(df)]
  })
  
  se <- stats::sd(tmrcas) / sqrt(n_rep)
  expect_lt(abs(mean(tmrcas) - 1.5), 4 * se)
})