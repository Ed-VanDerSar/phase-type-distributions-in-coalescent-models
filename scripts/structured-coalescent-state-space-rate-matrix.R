#' Given a non-negative integer k, return a matrix whose rows are all ordered
#' pairs of non-negative integers that sum to k.
#'
#' @param k A non-negative integer.
#' @return A `(k + 1) x 2` integer matrix where each row `(a, b)` satisfies
#'   `a + b == k`.
all_integer_pair_partitions <- function(k) {
  stopifnot(
    is.numeric(k), length(k) == 1L, is.finite(k),
    k >= 0, k == floor(k)
  )
  k <- as.integer(k)
  cbind(0L:k, k:0L, deparse.level = 0L)
}

#' Given integers n and m, return a matrix encoding all possible states for a
#' coalescent with migration model structured in two islands starting with n
#' and m lineages respectively.
#'
#' Each row represents a configuration `(a, b)` where `a` is the number of
#' lineages in the first island and `b` is the number of lineages in the second.
#' Row 1 is the initial state `(n, m)` and the last two rows are the absorbing
#' states `(1, 0)` and `(0, 1)`.
#'
#' @param n Non-negative integer; initial sample size in the first island.
#' @param m Non-negative integer; initial sample size in the second island.
#' @return A two-column integer matrix of all states with `1 <= a + b <= n + m`.
two_islands_state_space <- function(n, m) {
  stopifnot(
    is.numeric(n), length(n) == 1L, is.finite(n), n >= 0, n == floor(n),
    is.numeric(m), length(m) == 1L, is.finite(m), m >= 0, m == floor(m),
    n + m >= 1
  )
  n <- as.integer(n)
  m <- as.integer(m)
  total_initial_sample <- n + m
  
  # Top layer (a + b == n + m), placing initial state (n, m) in row 1
  top_states_layer <- all_integer_pair_partitions(total_initial_sample)
  top_states_layer <- top_states_layer[rev(seq_len(nrow(top_states_layer))), , drop = FALSE]
  initial_state_index <- which(top_states_layer[, 1] == n)
  top_states_layer <- rbind(top_states_layer[initial_state_index, , drop = FALSE], top_states_layer[-initial_state_index, , drop = FALSE])
  
  if (total_initial_sample == 1L) {
    return(top_states_layer)
  }
  
  # Lower layers from (n + m - 1) down to 1, ending with (1, 0) and (0, 1)
  lower <- lapply(seq.int(total_initial_sample - 1L, 1L, by = -1L), function(k) {
    low_states_layers <- all_integer_pair_partitions(k)
    low_states_layers[rev(seq_len(nrow(low_states_layers))), , drop = FALSE]
  })
  
  do.call(rbind, c(list(top_states_layer), lower))
}

#' Return the transition rate matrix for a two-island structured
#' coalescent with constant per-lineage migration rates and Kingman coalescence
#' within each island. We collapses `(1, 0)` and `(0, 1)` into
#' a single final absorbing MRCA state.
#'
#' @param n Initial sample size in the first island.
#' @param m Initial sample size in the second island.
#' @param mergingRateFirstIsland Pairwise coalescence rate in island 1.
#' @param mergingRateSecondIsland Pairwise coalescence rate in island 2.
#' @param migrationRateFirstToSecond Per-lineage migration rate from island 1 to 2.
#' @param migrationRateSecondToFirst Per-lineage migration rate from island 2 to 1.
#' @return A square numeric generator matrix whose rows sum to 0.
two_islands_rate_matrix <- function(n, m,
                                    mergingRateFirstIsland,
                                    mergingRateSecondIsland,
                                    migrationRateFirstToSecond,
                                    migrationRateSecondToFirst) {
  rate_args <- list(
    mergingRateFirstIsland,
    mergingRateSecondIsland,
    migrationRateFirstToSecond,
    migrationRateSecondToFirst
  )
  stopifnot(
    all(vapply(
      rate_args,
      function(x) is.numeric(x) && length(x) == 1L && is.finite(x) && x >= 0,
      logical(1L)))
  )
  
  states <- two_islands_state_space(n, m)
  total_number_of_states <- nrow(states)
  total_initial_sample <- as.integer(n + m)
  lineages_first_island <- states[, 1]
  lineages_second_island <- states[, 2]
  
  # O(1) lookup table: idx_mat[a + 1, b + 1] = row index of state (a, b)
  index_states_matrix <- matrix(NA_integer_, nrow = total_initial_sample + 1L, ncol = total_initial_sample + 1L)
  index_states_matrix[cbind(lineages_first_island + 1L, lineages_second_island + 1L)] <- seq_len(total_number_of_states)
  
  Q <- matrix(0, nrow = total_number_of_states, ncol = total_number_of_states)
  is_transient <- (lineages_first_island + lineages_second_island) >= 2L
  
  # 1. Coalescence in island 1: (a, b) -> (a - 1, b)
  src <- which(is_transient & lineages_first_island >= 2L)
  if (length(src) > 0L) {
    dst <- index_states_matrix[cbind(lineages_first_island[src], lineages_second_island[src] + 1L)]
    Q[cbind(src, dst)] <- choose(lineages_first_island[src], 2) * mergingRateFirstIsland
  }
  
  # 2. Coalescence in island 2: (a, b) -> (a, b - 1)
  src <- which(is_transient & lineages_second_island >= 2L)
  if (length(src) > 0L) {
    dst <- index_states_matrix[cbind(lineages_first_island[src] + 1L, lineages_second_island[src])]
    Q[cbind(src, dst)] <- choose(lineages_second_island[src], 2) * mergingRateSecondIsland
  }
  
  # 3. Migration island 1 -> 2: (a, b) -> (a - 1, b + 1)
  src <- which(is_transient & lineages_first_island >= 1L)
  if (length(src) > 0L) {
    dst <- index_states_matrix[cbind(lineages_first_island[src], lineages_second_island[src] + 2L)]
    Q[cbind(src, dst)] <- lineages_first_island[src] * migrationRateFirstToSecond
  }
  
  # 4. Migration island 2 -> 1: (a, b) -> (a + 1, b - 1)
  src <- which(is_transient & lineages_second_island >= 1L)
  if (length(src) > 0L) {
    dst <- index_states_matrix[cbind(lineages_first_island[src] + 2L, lineages_second_island[src])]
    Q[cbind(src, dst)] <- lineages_second_island[src] * migrationRateSecondToFirst
  }
  
  diag(Q) <- -rowSums(Q)
  abs_idx <- which(lineages_first_island + lineages_second_island == 1L)
  Q[, abs_idx[1]] <- Q[, abs_idx[1]] + Q[, abs_idx[2]]
  Q <- Q[-abs_idx[2], -abs_idx[2], drop = FALSE]
  
  Q
}