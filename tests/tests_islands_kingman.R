library(testthat)
library(here)

source(here("scripts", "structured-coalescent-state-space-rate-matrix.R"))

# Helper to turn a 2-column state matrix into "a,b" lookup keys
state_keys <- function(mat) {
  paste(mat[, 1], mat[, 2], sep = ",")
}

test_that("all_integer_pair_partitions returns valid pairs for k = 0, 1, 3, 5", {
  for (k in c(0, 1, 3, 5)) {
    all_pair_partitions <- all_integer_pair_partitions(k)
    expect_true(is.matrix(all_pair_partitions))
    expect_equal(dim(all_pair_partitions), c(k + 1, 2))
    expect_true(all(all_pair_partitions >= 0))
    expect_true(all(all_pair_partitions == floor(all_pair_partitions)))
    expect_true(all(rowSums(all_pair_partitions) == k))
    expect_equal(nrow(unique(all_pair_partitions)), k + 1)
  }
})

test_that("all_integer_pair_partitions matches exact pairs for edge and example cases", {
  # Edge case k = 0: must stay a 1x2 matrix (catches drop = TRUE bugs)
  expect_equal(unname(all_integer_pair_partitions(0)), matrix(c(0, 0), nrow = 1, ncol = 2))
  
  pair_partitions <- all_integer_pair_partitions(3)
  expected_pair_partitions <- matrix(c(
    0, 3,
    1, 2,
    2, 1,
    3, 0
  ), nrow = 4, ncol = 2, byrow = TRUE)
  
  #Check that all expected partitions are present (order may vary)
  expect_equal(nrow(pair_partitions), nrow(expected_pair_partitions))
  setequal(
    lapply(seq_len(nrow(pair_partitions)), function(i) pair_partitions[i, ]),
    lapply(seq_len(nrow(expected_pair_partitions)), function(i) expected_pair_partitions[i, ])
  )
})

test_that("two_islands_state_space contains exact states for total lineages 1..(n+m)", {
  test_cases <- list(c(1, 1), c(2, 1), c(2, 0), c(3, 2))
  
  for (tests_case in test_cases) {
    n <- tests_case[1]
    m <- tests_case[2]
    total_initial_sample <- n + m
    states <- two_islands_state_space(n, m)
    
    # Number of pairs (a, b) with 1 <= a + b <= total is sum_{k=1}^total (k + 1)
    expected_nrow <- total_initial_sample * (total_initial_sample + 3) / 2
    
    expect_true(is.matrix(states))
    expect_equal(ncol(states), 2)
    expect_equal(nrow(states), expected_nrow)
    expect_equal(nrow(unique(states)), expected_nrow)
    
    # Must exclude (0, 0) and any state exceeding n + m lineages
    totals <- rowSums(states)
    expect_true(all(states >= 0))
    expect_true(all(totals >= 1 & totals <= total_initial_sample))
    
    # Must contain initial state (n, m) and absorbing states (1, 0), (0, 1)
    keys <- state_keys(states)
    expect_true(paste(n, m, sep = ",") %in% keys)
    expect_true("1,0" %in% keys)
    expect_true("0,1" %in% keys)
  }
})

test_that("two_islands_state_space follows phase-type ordering conventions", {
  # Isolate ordering conventions: initial state first, non-increasing lineage
  # counts, and absorbing states {(1,0), (0,1)} at the bottom.
  states <- two_islands_state_space(2, 1)
  
  expect_equal(unname(states[1, ]), c(2, 1))
  expect_true(all(diff(rowSums(states)) <= 0))
  
  last_two <- state_keys(states[(nrow(states) - 1):nrow(states), , drop = FALSE])
  expect_setequal(last_two, c("1,0", "0,1"))
})

# ==============================================================================
# 3. Tests for two_islands_rate_matrix()
# ==============================================================================

test_that("two_islands_rate_matrix satisfies CTMC generator invariants", {
  states <- two_islands_state_space(2, 2)
  Q <- two_islands_rate_matrix(
    n = 2, m = 2,
    mergingRateFirstIsland = 1.5,
    mergingRateSecondIsland = 2.5,
    migrationRateFirstToSecond = 0.4,
    migrationRateSecondToFirst = 0.8
  )
  
  expect_true(is.matrix(Q))
  expect_equal(dim(Q), c(nrow(states), nrow(states)))
  
  # Row sums must be 0
  expect_true(all(abs(rowSums(Q)) < 1e-10))
  
  # Off-diagonals >= 0, diagonals <= 0
  expect_true(all(Q[row(Q) != col(Q)] >= 0))
  expect_true(all(diag(Q) <= 0))
  
  # Absorbing states (1, 0) and (0, 1) must have identically zero rows
  abs_rows <- which(rowSums(states) == 1)
  expect_equal(length(abs_rows), 2)
  expect_true(all(Q[abs_rows, ] == 0))
})

test_that("two_islands_rate_matrix matches hand-calculated 5x5 matrix (n=1, m=1)", {
  states <- two_islands_state_space(1, 1)
  Q <- two_islands_rate_matrix(
    n = 1, m = 1,
    mergingRateFirstIsland = 2,
    mergingRateSecondIsland = 5,
    migrationRateFirstToSecond = 0.3,
    migrationRateSecondToFirst = 0.7
  )
  
  # Reference matrix in canonical order: (2,0), (1,1), (0,2), (1,0), (0,1)
  canonical_keys <- c("2,0", "1,1", "0,2", "1,0", "0,1")
  Q_canonical <- matrix(c(
    -2.6,  0.6,  0.0, 2.0, 0.0,  # (2,0): coal1=2*1, mig12=0.3*2
    0.7, -1.0,  0.3, 0.0, 0.0,  # (1,1): mig21=0.7*1, mig12=0.3*1
    0.0,  1.4, -6.4, 0.0, 5.0,  # (0,2): mig21=0.7*2, coal2=5*1
    0.0,  0.0,  0.0, 0.0, 0.0,  # (1,0): absorbing
    0.0,  0.0,  0.0, 0.0, 0.0   # (0,1): absorbing
  ), nrow = 5, byrow = TRUE)
  
  idx <- match(state_keys(states), canonical_keys)
  expect_false(any(is.na(idx)))
  
  Q_expected <- Q_canonical[idx, idx]
  expect_equal(unname(Q), Q_expected, tolerance = 1e-12)
})

test_that("two_islands_rate_matrix handles choose(a, 2) > 1 and asymmetric rates (n=2, m=1)", {
  # n + m = 3 includes states (3,0) and (0,3), testing choose(3, 2) = 3
  g1 <- 2.0
  g2 <- 5.0
  m12 <- 0.3
  m21 <- 0.7
  
  states <- two_islands_state_space(2, 1)
  Q <- two_islands_rate_matrix(2, 1, g1, g2, m12, m21)
  
  keys <- state_keys(states)
  n_states <- nrow(states)
  Q_expected <- matrix(0, nrow = n_states, ncol = n_states)
  
  for (r in seq_len(n_states)) {
    a <- states[r, 1]
    b <- states[r, 2]
    if (a + b <= 1) next
    
    # Coalescence in island 1: (a, b) -> (a - 1, b)
    if (a >= 2) {
      c_idx <- match(paste(a - 1, b, sep = ","), keys)
      Q_expected[r, c_idx] <- g1 * choose(a, 2)
    }
    # Coalescence in island 2: (a, b) -> (a, b - 1)
    if (b >= 2) {
      c_idx <- match(paste(a, b - 1, sep = ","), keys)
      Q_expected[r, c_idx] <- g2 * choose(b, 2)
    }
    # Migration island 1 -> 2: (a, b) -> (a - 1, b + 1)
    if (a >= 1) {
      c_idx <- match(paste(a - 1, b + 1, sep = ","), keys)
      Q_expected[r, c_idx] <- m12 * a
    }
    # Migration island 2 -> 1: (a, b) -> (a + 1, b - 1)
    if (b >= 1) {
      c_idx <- match(paste(a + 1, b - 1, sep = ","), keys)
      Q_expected[r, c_idx] <- m21 * b
    }
  }
  diag(Q_expected) <- -rowSums(Q_expected)
  
  expect_equal(unname(Q), Q_expected, tolerance = 1e-12)
})

test_that("two_islands_rate_matrix behaves correctly under zero-rate edge cases", {
  states <- two_islands_state_space(2, 1)
  totals <- rowSums(states)
  
  # Zero migration: off-diagonal transitions must strictly reduce total lineages by 1
  Q_nomig <- two_islands_rate_matrix(2, 1, 1, 1, 0, 0)
  nz <- which(Q_nomig > 0, arr.ind = TRUE)
  expect_true(all(totals[nz[, 1]] - totals[nz[, 2]] == 1))
  
  # Zero coalescence: off-diagonal transitions must preserve total lineages
  Q_nocoal <- two_islands_rate_matrix(2, 1, 0, 0, 1, 1)
  nz_mig <- which(Q_nocoal > 0, arr.ind = TRUE)
  expect_true(all(totals[nz_mig[, 1]] == totals[nz_mig[, 2]]))
})

test_that("two_islands_rate_matrix satisfies island-swap symmetry", {
  s1 <- two_islands_state_space(2, 1)
  Q1 <- two_islands_rate_matrix(2, 1, 1.3, 2.7, 0.4, 0.9)
  
  s2 <- two_islands_state_space(1, 2)
  Q2 <- two_islands_rate_matrix(1, 2, 2.7, 1.3, 0.9, 0.4)
  
  # Map each state (a, b) in s1 to mirrored state (b, a) in s2
  mirrored_keys <- paste(s1[, 2], s1[, 1], sep = ",")
  idx <- match(mirrored_keys, state_keys(s2))
  
  expect_equal(unname(Q1), unname(Q2[idx, idx]), tolerance = 1e-12)
})

# ==============================================================================
# 4. End-to-End Phase-Type TMRCA Analytical Checks
# ==============================================================================

test_that("Phase-type expected TMRCA matches exact 2-lineage structured coalescent theory", {
  # For symmetric two-island model (g1 = g2 = gamma, m12 = m21 = mu > 0):
  #   E[TMRCA | (2,0)] = E[TMRCA | (0,2)] = 2 / gamma  (independent of mu)
  #   E[TMRCA | (1,1)] = 2 / gamma + 1 / (2 * mu)
  gamma <- 1.5
  states <- two_islands_state_space(1, 1)
  trans_idx <- which(rowSums(states) >= 2)
  trans_keys <- state_keys(states[trans_idx, , drop = FALSE])
  
  for (mu in c(0.5, 2.0)) {
    Q <- two_islands_rate_matrix(1, 1, gamma, gamma, mu, mu)
    S <- Q[trans_idx, trans_idx, drop = FALSE]
    
    # Expected absorption time vector: E[T] = (-S)^{-1} e
    e_tmrca <- solve(-S, rep(1, nrow(S)))
    
    expect_equal(e_tmrca[match("2,0", trans_keys)], 2 / gamma, tolerance = 1e-10)
    expect_equal(e_tmrca[match("0,2", trans_keys)], 2 / gamma, tolerance = 1e-10)
    expect_equal(e_tmrca[match("1,1", trans_keys)], 2 / gamma + 1 / (2 * mu), tolerance = 1e-10)
  }
})

test_that("Phase-type expected TMRCA converges to panmictic limit under fast migration", {
  # With gamma1 = gamma2 = 1 and mu -> Inf, effective coalescence rate is 1/2,
  # so E[TMRCA] -> 4 * (1 - 1 / (n + m)) = 8/3 for n + m = 3.
  states <- two_islands_state_space(2, 1)
  Q <- two_islands_rate_matrix(2, 1, 1, 1, 1000, 1000)
  
  trans_idx <- which(rowSums(states) >= 2)
  S <- Q[trans_idx, trans_idx, drop = FALSE]
  e_tmrca <- solve(-S, rep(1, nrow(S)))
  
  idx_21 <- match("2,1", state_keys(states[trans_idx, , drop = FALSE]))
  expect_equal(e_tmrca[idx_21], 4 * (1 - 1 / 3), tolerance = 1e-2)
})