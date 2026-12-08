# Phase-Type Distributions for the TMRCA in Structured and Multispecies Coalescent Models

## 1. Overview

This repository provides a computational and analytical framework for studying the **Time to the Most Recent Common Ancestor (TMRCA)** and related genealogical functionals in structured and hierarchical coalescent processes. Following the matrix-analytic methodology established by Hobolth et al. (2019, 2024), we formulate each coalescent model as an absorbing continuous-time Markov chain (CTMC) and exploit **phase-type (PH) theory** to obtain exact probability densities, cumulative distribution functions, and higher-order moments.

By representing the genealogical process through its state space and transition rate matrix, this framework circumvents the analytically daunting convolutions and model-specific recursion schemes traditionally required in coalescent theory. The software is developed in R following Test-Driven Development (TDD) principles, with the goal of providing a modular, open-source toolkit for comparing classical panmictic coalescents against more complex population and macroevolutionary structures.

------------------------------------------------------------------------

## 2. Phase-Type Framework

Following standard notational conventions in phase-type theory (Bladt & Nielsen, 2017; Hobolth et al., 2019), we denote matrices by bold uppercase letters (e.g., $\mathbf{T}, \boldsymbol{\Lambda}$), column vectors by bold lowercase Roman letters (e.g., $\mathbf{t}, \mathbf{e}$), and row vectors by bold lowercase Greek letters (e.g., $\boldsymbol{\alpha}$).

Let $\{X_t\}_{t \ge 0}$ be a time-homogeneous CTMC on a finite state space consisting of $p$ transient states and a single absorbing state (representing the MRCA). Its infinitesimal generator $\boldsymbol{\Lambda}$ can be partitioned as:

$$\boldsymbol{\Lambda} = \begin{pmatrix} \mathbf{T} & \mathbf{t} \\ \mathbf{0} & 0 \end{pmatrix}$$

where $\mathbf{T} \in \mathbb{R}^{p \times p}$ is the **sub-intensity matrix** governing transitions among transient states, $\mathbf{t} = -\mathbf{T}\mathbf{e}$ is the column vector of exit (absorption) rates, and $\mathbf{e} = (1, \dots, 1)^\top$ is the column vector of ones.

If the process is initialized according to the distribution $\boldsymbol{\alpha}$ over the transient states, the time to absorption $\tau = \inf\{t \ge 0 : X_t = \text{MRCA}\}$ follows a continuous phase-type distribution, denoted $\tau \sim \text{PH}_p(\boldsymbol{\alpha}, \mathbf{T})$. Its key distributional properties admit closed-form matrix expressions:

- **Probability Density Function (PDF):** $f_\tau(u) = \boldsymbol{\alpha} e^{\mathbf{T}u} \mathbf{t}, \quad u \ge 0$
- **Cumulative Distribution Function (CDF):** $F_\tau(u) = 1 - \boldsymbol{\alpha} e^{\mathbf{T}u} \mathbf{e}, \quad u \ge 0$
- $k$-th Moment: $\mathbb{E}[\tau^k] = k! \, \boldsymbol{\alpha} (-\mathbf{T})^{-k} \mathbf{e}, \quad k \in \mathbb{N}$

------------------------------------------------------------------------

## 3. Implemented Coalescent Models

### 3.1. The Nested Kingman Coalescent

The nested Kingman coalescent ("Kingman-in-Kingman"; Blancas et al., 2019) models neutral evolution simultaneously at the level of species and at the level of individual gene lineages constrained to evolve within the species tree.

Consider an initial sample of $s$ species, each containing $l$ gene lineages (for a total of $ls$ lineages). We represent the state of the system by a vector $\mathbf{a} = (a_1, a_2, \dots, a_{ls})$, where $a_i$ denotes the number of extant species currently containing exactly $i$ gene lineages. The state space is given by:

$$E_{\text{NK}} =\left\lbrace (a_1, a_2, \dots, a_{ls}) \in \mathbb{Z}_{\ge 0}^{ls} : 1 \le \sum_{i=1}^{ls} i a_i \le ls \right\rbrace$$

Because simultaneous species and gene mergers occur with probability zero in the Kingman-in-Kingman regime, the generator decomposes cleanly into two disjoint transition classes:

1.  **Species mergers (rate** $c > 0$ per pair of species): Two species containing $i$ and $j$ lineages merge into a single species with $i+j$ lineages: $$(a_1, \dots, a_i, \dots, a_j, \dots, a_{i+j}, \dots, a_{ls}) \longrightarrow (a_1, \dots, a_i - 1, \dots, a_j - 1, \dots, a_{i+j} + 1, \dots, a_{ls})$$ occurring at rate $c \, a_i a_j$ if $i \neq j$, and $c \binom{a_i}{2}$ if $i = j$.
2.  **Within-species gene coalescences (rate** $1$ per pair of lineages): Two lineages within the same species of size $i \ge 2$ coalesce: $$(a_1, \dots, a_{i-1}, a_i, \dots, a_{ls}) \longrightarrow (a_1, \dots, a_{i-1} + 1, a_i - 1, \dots, a_{ls})$$ occurring at rate $a_i \binom{i}{2}$.

The unique absorbing state is $(1, 0, \dots, 0)$, corresponding to a single remaining species containing a single ancestral gene lineage. Because the cardinality of $E_{\text{NK}}$ grows rapidly with the product $ls$, this repository implements dedicated state-space enumeration and sparse/structured matrix construction routines.

### 3.2. The Two-Island Structured Coalescent

The two-island model describes a subdivided population consisting of two demes (islands) undergoing independent Kingman coalescence within each island and constant-rate backward migration between islands.

For an initial sample of $n$ lineages in Island 1 and $m$ lineages in Island 2, the state of the process is encoded by the ordered pair $(a, b)$, representing the number of active lineages in Island 1 and Island 2, respectively. The state space is:

$$E_{\text{2I}} = \left\lbrace (a, b) \in \mathbb{Z}_{\ge 0}^2 : 1 \le a + b \le n + m \right\rbrace$$

Let $\gamma_1, \gamma_2 > 0$ denote the pairwise coalescence rates in Islands 1 and 2, and let $m_{12}, m_{21} \ge 0$ denote the per-lineage backward migration rates from Island 1 to 2 and from Island 2 to 1, respectively. From any transient state $(a, b)$ with $a + b \ge 2$, the possible transitions are:

1.  **Coalescence in Island 1:** $(a, b) \longrightarrow (a - 1, b)$ at rate $\binom{a}{2}\gamma_1$ (for $a \ge 2$).
2.  **Coalescence in Island 2:** $(a, b) \longrightarrow (a, b - 1)$ at rate $\binom{b}{2}\gamma_2$ (for $b \ge 2$).
3.  **Migration (**$1 \to 2$): $(a, b) \longrightarrow (a - 1, b + 1)$ at rate $a \, m_{12}$ (for $a \ge 1$).
4.  **Migration (**$2 \to 1$): $(a, b) \longrightarrow (a + 1, b - 1)$ at rate $b \, m_{21}$ (for $b \ge 1$).

Absorption occurs upon entering the set $\{(1, 0), (0, 1)\}$, where only one lineage remains in the system. For standard phase-type calculations, these two absorbing states may be lumped into a single MRCA state.

------------------------------------------------------------------------

## 4. Extension to Piecewise-Constant Epochs

While the baseline implementations above assume time-homogeneous transition rates, natural populations frequently experience demographic shifts such as bottlenecks, population expansions, or changes in migration and speciation rates. The phase-type framework accommodates such time-inhomogeneous dynamics through **piecewise-constant epochs** (Miroshnikov & Steinrücken, 2017; Albrecher & Bladt, 2019; Zeng et al., 2021).

Consider a partition of backward time into $K$ contiguous epochs, $0 = t_0 < t_1 < \dots < t_{K-1} < t_K = \infty$, where the process evolves as a time-homogeneous CTMC with sub-intensity matrix $\mathbf{T}^{(k)}$ during epoch $k$ of duration $\Delta_k = t_k - t_{k-1}$.

- **Survival Probability and CDF:** Because the state distribution at the end of epoch $k$ serves as the initial distribution for epoch $k+1$, the survival function of the TMRCA at time $u \in [t_{m-1}, t_m)$ is given directly by the ordered product of matrix exponentials: $$\mathbb{P}(\tau > u) = \boldsymbol{\alpha} \left( \prod_{k=1}^{m-1} e^{\mathbf{T}^{(k)} \Delta_k} \right) e^{\mathbf{T}^{(m)} (u - t_{m-1})} \mathbf{e}$$
- **Moments and Expected TMRCA:** Integrating the survival function piecewise over each epoch yields closed-form expressions for the expected TMRCA without requiring simulation, allowing seamless modeling of isolation-with-migration (IM) regimes, instantaneous population size changes, and epoch-specific species merger rates.

------------------------------------------------------------------------

## 5. Software Design and Testing

The codebase is structured in R with an emphasis on mathematical correctness and modularity:

- **State-Space & Rate-Matrix Generators:** Dedicated functions construct the state spaces and transition rate matrices for both the nested Kingman and two-island models (e.g., `two_islands_state_space()`, `two_islands_rate_matrix()`).
- **Test-Driven Development (TDD):** Core mathematical invariants—including zero row sums of generator matrices, conservation of lineage counts under migration, exact transition rates, and agreement with analytical benchmarks (such as the standard Kingman coalescent as a limiting case)—are verified using automated unit tests via `testthat`.

------------------------------------------------------------------------

## 6. References

- Albrecher, H., & Bladt, M. (2019). Inhomogeneous phase-type distributions and heavy tails. *Journal of Applied Probability*, 56(4), 1044–1064.
- Bladt, M., & Nielsen, B. F. (2017). *Matrix-Exponential Distributions in Applied Probability*. Springer.
- Blancas, A., Rogers, T., Schweinsberg, J., & Siri-Jégousse, A. (2019). The nested Kingman coalescent: Speed of coming down from infinity. *The Annals of Applied Probability*, 29(3), 1808–1836.
- Hobolth, A., Siri-Jégousse, A., & Bladt, M. (2019). Phase-type distributions in population genetics. *Theoretical Population Biology*, 127, 16–32.
- Hobolth, A., Rivas-González, I., Bladt, M., & Futschik, A. (2024). Phase-type distributions in mathematical population genetics: An emerging framework. *Theoretical Population Biology*, 157, 14–32.
- Miroshnikov, A., & Steinrücken, M. (2017). Computing the joint distribution of the total tree length across loci in populations with variable size. *Theoretical Population Biology*, 118, 1–19.
- Zeng, K., Charlesworth, B., & Hobolth, A. (2021). Studying models of balancing selection using phase-type theory. *Genetics*, 218(2), iyab055.
