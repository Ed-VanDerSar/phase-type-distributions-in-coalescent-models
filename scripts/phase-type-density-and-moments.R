library("expm")

#' Probability density of the time to absorption associated with a rate matrix.
#'
#' Assumes the underlying Markov chain starts in state 1 and is absorbed in
#' the last state.
#'
#' @param rate_matrix A square CTMC generator matrix with a single absorbing
#'   state in the last row/column.
#' @return A vectorized density function `f(x)` returning a numeric vector.
tmrca_density <- function(rate_matrix) {
  p <- ncol(rate_matrix) - 1L
  sub_rate <- rate_matrix[seq_len(p), seq_len(p), drop = FALSE]
  exit_rate <- -rowSums(sub_rate)
  
  function(x) {
    vapply(x, function(t) {
      if (t < 0) return(0)
      # expAtv computes exp(sub_rate * t) %*% exit_rate directly without
      # forming the full matrix exponential (faster for larger state spaces)
      as.numeric(expm::expAtv(sub_rate, v = exit_rate, t = t)$eAtv[1L])
    }, numeric(1L))
  }
}

#' Higher-order moments of the time to absorption associated with a rate matrix.
#'
#' Assumes the underlying Markov chain starts in state 1 and is absorbed in
#' the last state.
#'
#' @param rate_matrix A square CTMC generator matrix with a single absorbing
#'   state in the last row/column.
#' @return A function `m(power)` computing the `power`-th raw moment.
tmrca_moments <- function(rate_matrix) {
  p <- ncol(rate_matrix) - 1L
  inv_rate <- solve(-rate_matrix[seq_len(p), seq_len(p), drop = FALSE])
  
  function(power) {
    stopifnot(is.numeric(power), length(power) == 1L, power >= 0, power == floor(power))
    if (power == 0) return(1)
    
    v <- rep(1, p)
    for (k in seq_len(power)) {
      v <- as.vector(inv_rate %*% v)
    }
    factorial(power) * v[1L]
  }
}