#' Simulate a Two-Island Structured Coalescent Process
#'
#' Simulates a single sample path of the continuous-time Markov chain for a
#' two-island structured coalescent with Kingman coalescence within each island
#' and constant per-lineage migration between islands, using the Gillespie
#' algorithm.
#'
#' From state `(a, b)`, four independent exponential clocks compete:
#' \itemize{
#'   \item Coalescence in island 1 at rate `g1 * choose(a, 2)`.
#'   \item Coalescence in island 2 at rate `g2 * choose(b, 2)`.
#'   \item Migration from island 1 to 2 at rate `m12 * a`.
#'   \item Migration from island 2 to 1 at rate `m21 * b`.
#' }
#' The simulation stops when a single lineage remains (`a + b == 1`) or when no
#' further transitions have positive rate (e.g., unreachable MRCA under zero
#' migration).
#'
#' @param n Non-negative integer; initial number of lineages in island 1.
#' @param m Non-negative integer; initial number of lineages in island 2.
#'   Must satisfy `n + m >= 1`.
#' @param g1 Non-negative numeric scalar; pairwise coalescence rate in island 1.
#'   Defaults to `1`.
#' @param g2 Non-negative numeric scalar; pairwise coalescence rate in island 2.
#'   Defaults to `1`.
#' @param m12 Non-negative numeric scalar; per-lineage migration rate from
#'   island 1 to island 2. Defaults to `0.5`.
#' @param m21 Non-negative numeric scalar; per-lineage migration rate from
#'   island 2 to island 1. Defaults to `0.5`.
#'
#' @return A `data.frame` with one row per state visited and columns:
#' \describe{
#'   \item{time}{Numeric jump times starting at `0`.}
#'   \item{a}{Integer lineage count in island 1.}
#'   \item{b}{Integer lineage count in island 2.}
#'   \item{total}{Integer total lineage count (`a + b`).}
#'   \item{event}{Character label of the event leading to each row (`"start"`,
#'     `"coal_1"`, `"coal_2"`, `"mig_1to2"`, or `"mig_2to1"`).}
#' }
#'
#' @importFrom stats rexp runif
#' @export
#'
#' @examples
#' set.seed(42)
#' sim <- simulate_two_islands(n = 3, m = 2, g1 = 1, g2 = 1, m12 = 0.5, m21 = 0.5)
#' tail(sim, 1)
simulate_two_islands <- function(n, m,
                                 g1 = 1, g2 = 1,
                                 m12 = 0.5, m21 = 0.5) {
  stopifnot(
    is.numeric(n), length(n) == 1L, is.finite(n), n >= 0, n == floor(n),
    is.numeric(m), length(m) == 1L, is.finite(m), m >= 0, m == floor(m),
    n + m >= 1,
    is.numeric(g1), length(g1) == 1L, is.finite(g1), g1 >= 0,
    is.numeric(g2), length(g2) == 1L, is.finite(g2), g2 >= 0,
    is.numeric(m12), length(m12) == 1L, is.finite(m12), m12 >= 0,
    is.numeric(m21), length(m21) == 1L, is.finite(m21), m21 >= 0
  )
  
  a <- as.integer(n)
  b <- as.integer(m)
  t <- 0
  
  # Pre-allocate with capacity doubling (migration makes step count random)
  cap <- max(64L, 4L * (a + b))
  time_vec  <- numeric(cap)
  a_vec     <- integer(cap)
  b_vec     <- integer(cap)
  event_vec <- character(cap)
  
  k <- 1L
  time_vec[1L]  <- 0
  a_vec[1L]     <- a
  b_vec[1L]     <- b
  event_vec[1L] <- "start"
  
  while (a + b > 1L) {
    r_coal1 <- if (a >= 2L) g1 * a * (a - 1) / 2 else 0
    r_coal2 <- if (b >= 2L) g2 * b * (b - 1) / 2 else 0
    r_mig12 <- m12 * a
    r_mig21 <- m21 * b
    r_tot   <- r_coal1 + r_coal2 + r_mig12 + r_mig21
    
    if (r_tot == 0) {
      break
    }
    
    t <- t + stats::rexp(1L, rate = r_tot)
    u <- stats::runif(1L) * r_tot
    
    if (u < r_coal1) {
      a <- a - 1L
      ev <- "coal_1"
    } else if (u < r_coal1 + r_coal2) {
      b <- b - 1L
      ev <- "coal_2"
    } else if (u < r_coal1 + r_coal2 + r_mig12) {
      a <- a - 1L
      b <- b + 1L
      ev <- "mig_1to2"
    } else {
      a <- a + 1L
      b <- b - 1L
      ev <- "mig_2to1"
    }
    
    k <- k + 1L
    if (k > cap) {
      cap <- cap * 2L
      length(time_vec)  <- cap
      length(a_vec)     <- cap
      length(b_vec)     <- cap
      length(event_vec) <- cap
    }
    
    time_vec[k]  <- t
    a_vec[k]     <- a
    b_vec[k]     <- b
    event_vec[k] <- ev
  }
  
  idx <- seq_len(k)
  data.frame(
    time  = time_vec[idx],
    a     = a_vec[idx],
    b     = b_vec[idx],
    total = a_vec[idx] + b_vec[idx],
    event = event_vec[idx],
    stringsAsFactors = FALSE
  )
}

#' Simulate a Nested Kingman Coalescent Process
#'
#' Simulates a single sample path of the nested Kingman coalescent starting from
#' `s` species each containing `n` gene lineages, using the Gillespie algorithm.
#'
#' At any time with `S` extant species holding lineage counts
#' `(N_1, ..., N_S)`, pairs of species merge at rate `c_rate * choose(S, 2)`
#' (summing the lineage counts of the two merged species), and pairs of gene
#' lineages within species `i` coalesce at rate `g_rate * choose(N_i, 2)`.
#' Absorption occurs at `(S = 1, N = 1)` after exactly `s + n * s - 2` jumps.
#'
#' @param n Positive integer; initial number of gene lineages per species.
#' @param s Positive integer; initial number of species.
#' @param c_rate Positive numeric scalar; pairwise species merger rate.
#'   Defaults to `1`.
#' @param g_rate Positive numeric scalar; pairwise within-species gene
#'   coalescence rate. Defaults to `1`.
#'
#' @return A `data.frame` with `s + n * s - 1` rows and columns:
#' \describe{
#'   \item{time}{Numeric jump times starting at `0`.}
#'   \item{S}{Integer number of extant species.}
#'   \item{N}{Integer total number of extant gene lineages.}
#'   \item{event}{Character label of the event leading to each row (`"start"`,
#'     `"species_merger"`, or `"gene_coalescence"`).}
#' }
#'
#' @importFrom stats rexp runif
#' @export
#'
#' @examples
#' set.seed(42)
#' sim <- simulate_nested_kingman(n = 3, s = 4, c_rate = 1, g_rate = 1)
#' tail(sim, 1)
simulate_nested_kingman <- function(n, s, c_rate = 1, g_rate = 1) {
  stopifnot(
    is.numeric(n), length(n) == 1L, is.finite(n), n >= 1, n == floor(n),
    is.numeric(s), length(s) == 1L, is.finite(s), s >= 1, s == floor(s),
    is.numeric(c_rate), length(c_rate) == 1L, is.finite(c_rate), c_rate > 0,
    is.numeric(g_rate), length(g_rate) == 1L, is.finite(g_rate), g_rate > 0
  )
  
  counts <- rep(as.integer(n), as.integer(s))
  S <- length(counts)
  N <- sum(counts)
  t <- 0
  
  n_steps   <- S + N - 2L
  time_vec  <- numeric(n_steps + 1L)
  S_vec     <- integer(n_steps + 1L)
  N_vec     <- integer(n_steps + 1L)
  event_vec <- character(n_steps + 1L)
  
  time_vec[1L]  <- 0
  S_vec[1L]     <- S
  N_vec[1L]     <- N
  event_vec[1L] <- "start"
  
  for (k in seq_len(n_steps)) {
    r_species  <- if (S >= 2L) c_rate * S * (S - 1) / 2 else 0
    gene_rates <- g_rate * counts * (counts - 1) / 2
    r_gene     <- sum(gene_rates)
    r_tot      <- r_species + r_gene
    
    t <- t + stats::rexp(1L, rate = r_tot)
    
    if (r_gene == 0 || stats::runif(1L) * r_tot < r_species) {
      pair <- sample.int(S, 2L)
      counts[pair[1L]] <- counts[pair[1L]] + counts[pair[2L]]
      counts <- counts[-pair[2L]]
      S <- S - 1L
      ev <- "species_merger"
    } else {
      idx <- sample.int(S, 1L, prob = gene_rates)
      counts[idx] <- counts[idx] - 1L
      N <- N - 1L
      ev <- "gene_coalescence"
    }
    
    time_vec[k + 1L]  <- t
    S_vec[k + 1L]     <- S
    N_vec[k + 1L]     <- N
    event_vec[k + 1L] <- ev
  }
  
  data.frame(
    time  = time_vec,
    S     = S_vec,
    N     = N_vec,
    event = event_vec,
    stringsAsFactors = FALSE
  )
}