#' Given a non-negative k, returns a matrix whose rows are all the possible pairs of non-negative
#' integers that sum to the given integer k.
#'
#' @param k A non-negative integer k.
#'
#' @return A matrix with whose rows are pairs of non-negative integers whose sum is k.  
all_integer_pair_partitions <- function(k) {
  stopifnot(is.numeric(k), k >= 0, length(k) == 1)
  matrix(c(0:k, k:0), ncol = 2)
}

#' Given integers n and m, return a matrix encoding
#' all possible states for a coalescent with migration model structured in two
#' independent islands starting with n and m lineages respectively.
#' Each row of the output matrix represents represents a sample
#' where the first coordinate registers the number of lineages in the first
#' island and the second the number of lineages in the second one.
#'
#' The states (1,0) and (0,1) represents the final state of the system where
#' only one lineage remains.
#'
#' @param n the size of the initial gene sample in first island.
#' @param m the size of the initial gene sample in second island.
#' @return the state space.
two_islands_state_space <- function(n, m) {
  valid_states <- list()
  for (i in 1:(n + m - 1)) {
    states <- all_integer_pair_partitions(i)
    valid_states <- append(valid_states, split(states, row(states)))
  }
  ## Reorder to choose the first state as (n,m)
  initial_states <- all_integer_pair_partitions((n + m))
  # Find the index of the row where the first column is n
  start_index <- which(initial_states[, 1] == n)
  # Reorder the matrix
  initial_states <- rbind(
                          initial_states[-start_index, ],
                          initial_states[start_index, ])
  valid_states <- append(
                         valid_states,
                         split(
                               initial_states,
                               row(initial_states)))
  valid_states <- matrix(
                         unlist(valid_states),
                         nrow = length(valid_states),
                         byrow = TRUE)
  # reorder rows to star with (n,m) and end in the absorbing state
  ordered_valid_states <-  valid_states[rev(seq_len(nrow(valid_states))), ]
  return(ordered_valid_states)
}

#' Provided migration rate and merging rates for each island, return the rate 
#' matrix for a coalescent model with migration structured in two
#' independent islands starting with n and m lineages respectively.
#'
#' The states (1,0) and (0,1) represents the final state of the system where
#' only one lineage remains.
#'
#' @param n the size of the initial gene sample in first island.
#' @param m the size of the initial gene sample in second island.
#' @param mergingRateFirstIsland 
#' @param mergingRateSecondIsland
#' @param migrationRateFirstToSecond
#' @param migrationRateSecondToFirst
#' @return the corresponding rate matrix.
two_islands_rate_matrix <- function(n, m, 
                                    mergingRateFirstIsland, 
                                    mergingRateSecondIsland,
                                    migrationRateFirstToSecond, 
                                    migrationRateSecondToFirst) {
  states <- two_islands_state_space(n, m)
  total_number_of_states <- NROW(states)
  rate <- matrix(0, ncol = total_number_of_states, nrow = total_number_of_states)
  for (i in 1:total_number_of_states) {
    for (j in 1:total_number_of_states) {
      ## establishing differences between two states
      states_difference <- states[i, ] - states[j, ]
      ## Identifying if the two states are compatible
      blocks_transformed <- states_difference[1] + states_difference[2]
      # blocks_transformed==0 means that we have a potential migration event
      # blocks_transformed==-1 means that we have a merging event

      ##Fulfilling the rate matrix
      if (blocks_transformed == 0) {
        if (states_difference[1] == -1) {
          rate[j, i] <-  (states[j, 1] * migrationRateFirstToSecond)
        } else if (states_difference[1] == 1) {
          rate[j, i] <-  (states[j, 2] * migrationRateSecondToFirst)
        }
      } else if (blocks_transformed == -1) {
        if (states_difference[1] == -1) {
          rate[j, i] <-  (choose(states[j, 1], 2) * mergingRateFirstIsland)
        } else if (states_difference[2] == -1) {
          rate[j, i] <-  (choose(states[j, 2], 2) * mergingRateSecondIsland)
        }
      }
    }
  }
  ## Diagonal part of the matrix
  for (i in 1:total_number_of_states) {
    rate[i, i] <- -sum(rate[i, ])
  }
  # Obtain a single rate to the absorbing state
  rate[, ncol(rate) - 1] <- rate[, ncol(rate) - 1] + rate[, ncol(rate)]
  rate <- rate[, -ncol(rate)]
  rate <- rate[-nrow(rate), ]
  return(rate)
}