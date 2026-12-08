library(here)

source(here::here("scripts", "nested-coalescent-state-space-rate-matrix.R"))

#' Compute the CTMC rate matrix for a Beta-coalescent model.
#'
#' Given an initial sample size `n` and Beta-coalescent parameter `alpha`,
#' constructs the block-counting state space of integer partitions of `n`
#' (following Algorithm 3.4) and populates the corresponding continuous-time
#' Markov chain transition rate matrix.
#'
#' Each state is represented as an `n`-dimensional vector `(a_1, ..., a_n)`,
#' where `a_k` denotes the number of blocks of size `k`.
#'
#' @param n Positive integer; number of linked sequences (lineages) at time 0.
#' @param alpha Numeric scalar in `(0, 2)`; parameter of the Beta-coalescent.
#' @return A square numeric generator matrix whose rows sum to 0.
beta_coalescent_rate_matrix <- function(n, alpha) {
  stopifnot(
    is.numeric(n), length(n) == 1L, is.finite(n), n >= 1, n == floor(n),
    is.numeric(alpha), length(alpha) == 1L, is.finite(alpha),
    alpha > 0, alpha < 2
  )
  n <- as.integer(n)
  
  # State space: all integer partitions of n as (a_1, ..., a_n)
  states <- all_possible_integer_partitions(n)
  n_states <- nrow(states)
  rate <- matrix(0, nrow = n_states, ncol = n_states)
  
  if (n_states == 1L) {
    return(rate)
  }
  
  block_sizes <- seq_len(n)
  beta_denom <- beta(alpha, 2 - alpha)
  
  # Populate off-diagonal transition rates (Algorithm 3.4)
  for (i in 2:n_states) {
    for (j in seq_len(i - 1L)) {
      state_diff <- states[i, ] - states[j, ]
      
      # mass_diff == 0: total size of new blocks equals size of disappearing blocks
      mass_diff <- sum(state_diff * block_sizes)
      # created_blocks == 1: exactly one new block is formed
      created_blocks <- sum(state_diff[state_diff > 0])
      
      if (mass_diff == 0 && created_blocks == 1) {
        disappearing_blocks <- ifelse(state_diff < 0, -state_diff, 0)
        n_merged <- sum(disappearing_blocks)
        n_active <- sum(states[j, ])
        
        merger_rate <- beta(n_merged - alpha, n_active - n_merged + alpha) / beta_denom
        rate[j, i] <- merger_rate * prod(choose(states[j, ], disappearing_blocks))
      }
    }
  }
  
  diag(rate) <- -rowSums(rate)
  rate
}