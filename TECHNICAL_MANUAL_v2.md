# Criticality (`IsingPhaseSim.jl` & `Criticality Web`) — Condensed Technical Reference Manual (v2.0)

> **Expanded Modular Documentation Suite:** For the complete Qiskit/NumPy-grade User Guide, Theoretical Derivations, Optimization Guide, Full API Reference, Developer Continuation Handbook, and Interactive Smart Dashboard, see **[`docs/README.md`](./docs/README.md)** and **[`docs/index.html`](./docs/index.html)**.  
> **Release Version:** `v2.0.0`  
> **Architecture:** Dual-Runtime Statistical Mechanics & Renormalization Group Platform  
> **Backends:**  
> 1. **Julia Research Library (`IsingPhaseSim.jl` — `src/`)** — Zero-allocation, multi-threaded computational physics engine.  
> 2. **Standalone Web Application (`Criticality Web` — `web/`)** — Off-main-thread Web Worker + TypedArray + HTML5 Canvas laboratory for GitHub Pages.  
> **Related Dossiers:** [`REPORT_v1.md`](./REPORT_v1.md) (v1 Audit) | [`BUG_REPORT_v1.md`](./BUG_REPORT_v1.md) (v1 Bug & Mitigation Dossier) | [`ARCHITECTURE_v2.md`](./ARCHITECTURE_v2.md) (v2 Design Blueprint)

---

## Table of Contents

1. [System Overview & Design Philosophy](#1-system-overview--design-philosophy)
2. [Memory Architecture & Data Structures Reference](#2-memory-architecture--data-structures-reference)
   - [2.1 Flat Contiguous Neighbor Tables (`Matrix{Int32}` / `Int32Array`)](#21-flat-contiguous-neighbor-tables-matrixint32--int32array)
   - [2.2 Pre-Allocated Monte Carlo Workspace (`MCWorkspace` / `SimEngineBuffers`)](#22-pre-allocated-monte-carlo-workspace-mcworkspace--simenginebuffers)
3. [Lattice Geometries, Chromatic Partitions & Metric Embeddings](#3-lattice-geometries-chromatic-partitions--metric-embeddings)
   - [3.1 Square Lattice ($z = 4$, Bipartite $\chi_c = 2$)](#31-square-lattice-z--4-bipartite-chi_c--2)
   - [3.2 Triangular Lattice ($z = 6$, Tripartite $\chi_c = 3$)](#32-triangular-lattice-z--6-tripartite-chi_c--3)
   - [3.3 Honeycomb Lattice ($z = 3$, Bipartite $\chi_c = 2$)](#33-honeycomb-lattice-z--3-bipartite-chi_c--2)
   - [3.4 Kagome Lattice ($z = 4$, Tripartite $\chi_c = 3$)](#34-kagome-lattice-z--4-tripartite-chi_c--3)
   - [3.5 3D Cubic Lattice ($z = 6$, Bipartite $\chi_c = 2$)](#35-3d-cubic-lattice-z--6-bipartite-chi_c--2)
4. [Statistical Mechanics & Markov Chain Monte Carlo (MCMC) Kernels](#4-statistical-mechanics--markov-chain-monte-carlo-mcmc-kernels)
   - [4.1 Hamiltonian, Local Field & Incremental Energy Tracking](#41-hamiltonian-local-field--incremental-energy-tracking)
   - [4.2 Metropolis-Hastings with Precomputed Boltzmann LUT](#42-metropolis-hastings-with-precomputed-boltzmann-lut)
   - [4.3 Glauber Dynamics](#43-glauber-dynamics)
   - [4.4 Chromatic Sublattice Checkerboard (Heat-Bath)](#44-chromatic-sublattice-checkerboard-heat-bath)
   - [4.5 Zero-Allocation Wolff Single-Cluster Update (Detailed Balance for $h \neq 0$ & Stopping-Time Analysis)](#45-zero-allocation-wolff-single-cluster-update-detailed-balance-for-h-neq-0--stopping-time-analysis)
   - [4.6 Swendsen-Wang Multi-Cluster Decomposition & Conditional Field Heat-Bath](#46-swendsen-wang-multi-cluster-decomposition--conditional-field-heat-bath)
   - [4.7 Parallel Tempering (Replica Exchange MCMC)](#47-parallel-tempering-replica-exchange-mcmc)
   - [4.8 Wang-Landau Flat-Histogram Density of States Sampler](#48-wang-landau-flat-histogram-density-of-states-sampler)
5. [Graph Algorithms: Hoshen-Kopelman Union-Find & Percolation Detection](#5-graph-algorithms-hoshen-kopelman-union-find--percolation-detection)
6. [Spectral, Correlation, Renormalization Group & Scaling Algorithms](#6-spectral-correlation-renormalization-group--scaling-algorithms)
   - [6.1 Self-Contained Radix-2 Cooley-Tukey 1D & 2D FFT](#61-self-contained-radix-2-cooley-tukey-1d--2d-fft)
   - [6.2 2D Static Structure Factor $S(k_x, k_y)$ & Critical Opalescence](#62-2d-static-structure-factor-sk_x-k_y--critical-opalescence)
   - [6.3 Wiener-Khinchin Spatial Correlation $G(r)$ & Exact Second-Moment $\xi_{2\text{nd}}$](#63-wiener-khinchin-spatial-correlation-gr--exact-second-moment-xi_2textnd)
   - [6.4 Unbiased Autocorrelation $C(t)$ & Madras-Sokal Automatic Windowing](#64-unbiased-autocorrelation-ct--madras-sokal-automatic-windowing)
   - [6.5 Real-Time Kadanoff Block-Spin Renormalization Group Tower](#65-real-time-kadanoff-block-spin-renormalization-group-tower)
   - [6.6 Continuous Interpolated Finite-Size Scaling (FSS) & Universal Data Collapse](#66-continuous-interpolated-finite-size-scaling-fss--universal-data-collapse)
   - [6.7 Delete-1 Block Jackknife & Landau Free Energy Landscape $F(m)$](#67-delete-1-block-jackknife--landau-free-energy-landscape-fm)
7. [Web Worker Asynchronous Architecture & Backpressure Protocol](#7-web-worker-asynchronous-architecture--backpressure-protocol)
8. [Complete API Reference (Julia & TypeScript)](#8-complete-api-reference-julia--typescript)
9. [Developer Extension Cookbook](#9-developer-extension-cookbook)

---

## 1. System Overview & Design Philosophy

**Criticality v2** is engineered around three foundational principles:

1. **Mathematical & Physical Exactness:** Every estimator and transition kernel satisfies strict statistical-mechanical identities—including exact detailed balance under external longitudinal fields ($h \neq 0$), unbiased Markov stopping times, periodic reflection weights in discrete cosine transforms, and exact unit-distance ($1.0$) Euclidean bond embeddings.
2. **Zero-Allocation Cache Locality:** Both the Julia library ([`src/`](file:///Users/raven/Projects/Criticality/src)) and the TypeScript Web Worker engine ([`web/src/engine/`](file:///Users/raven/Projects/Criticality/web/src/engine)) eliminate inner-loop heap allocations by packing adjacency lists, spin configurations, Union-Find trees, and BFS stacks into flat, pre-allocated contiguous arrays (`Matrix{Int32}` in Julia; `Int32Array` / `Int8Array` / `Float32Array` in TypeScript).
3. **1-to-1 Dual-Engine Parity:** Every module in the Julia research package has a direct structural counterpart in the standalone Web Worker engine:

| Architectural Layer | Julia Module (`src/`) | TypeScript Web Engine (`web/src/engine/`) | Primary Responsibility |
| :--- | :--- | :--- | :--- |
| **Topology & Geometry** | [`src/lattices.jl`](file:///Users/raven/Projects/Criticality/src/lattices.jl) | [`web/src/engine/lattices.ts`](file:///Users/raven/Projects/Criticality/web/src/engine/lattices.ts) | Flat adjacency tables, chromatic sublattices, unit-distance Euclidean coordinates, $T_c$ constants. |
| **Hamiltonian & Local Field** | [`src/ising.jl`](file:///Users/raven/Projects/Criticality/src/ising.jl) | [`web/src/engine/algorithms.ts`](file:///Users/raven/Projects/Criticality/web/src/engine/algorithms.ts) | Bond energy $\sum_{\langle ij\rangle} s_i s_j$, local site energy $e_i$, incremental $\Delta E$, magnetization. |
| **MCMC & Cluster Kernels** | [`src/montecarlo.jl`](file:///Users/raven/Projects/Criticality/src/montecarlo.jl) | [`web/src/engine/algorithms.ts`](file:///Users/raven/Projects/Criticality/web/src/engine/algorithms.ts) | Metropolis, Glauber, Checkerboard, Wolff, Swendsen-Wang, Parallel Tempering, Wang-Landau, Union-Find clusters. |
| **Observables & Error Bars** | [`src/observables.jl`](file:///Users/raven/Projects/Criticality/src/observables.jl) | [`web/src/engine/analysis.ts`](file:///Users/raven/Projects/Criticality/web/src/engine/analysis.ts) | Specific heat $C_v$, susceptibility $\chi$, Binder cumulant $U_4$, Jackknife error bars, Landau $F(m)$. |
| **Spectral, RG & FSS Analysis** | [`src/analysis.jl`](file:///Users/raven/Projects/Criticality/src/analysis.jl) | [`web/src/engine/fft.ts`](file:///Users/raven/Projects/Criticality/web/src/engine/fft.ts), [`analysis.ts`](file:///Users/raven/Projects/Criticality/web/src/engine/analysis.ts) | Radix-2 1D/2D FFT, $S(k_x, k_y)$, $G(r)$, $\xi_{2\text{nd}}$, Madras-Sokal $\tau_{\text{int}}$, Block-Spin RG, FSS Collapse. |
| **Interactive Visualization** | [`src/gui.jl`](file:///Users/raven/Projects/Criticality/src/gui.jl) | [`web/src/components/`](file:///Users/raven/Projects/Criticality/web/src/components) | Full-screen geometric lattice canvas, 4 live color modes, 6 floating glassmorphic windows. |

---

## 2. Memory Architecture & Data Structures Reference

### 2.1 Flat Contiguous Neighbor Tables (`Matrix{Int32}` / `Int32Array`)

In a lattice with $N$ sites and maximum coordination number $z_{\max} \in \{3, 4, 6\}$, storing an array of $N$ `Vector{Int}` objects (as in v1) incurs $N$ heap allocations and pointer indirections on every spin-flip attempt.

In v2, all neighbor indices are packed into a single contiguous block of $z_{\max} \times N$ 32-bit integers:

- **Julia ([`src/lattices.jl:32-44`](file:///Users/raven/Projects/Criticality/src/lattices.jl#L32-L44)):**
  - `neighbors_table::Matrix{Int32}` has dimensions `(z_max, N)` (column-major in Julia, so column `i` is contiguous in memory!).
  - `degrees::Vector{Int8}` of length `N` stores the exact number of valid neighbors $d_i \le z_{\max}$ for site $i$.
  - Calling `neighbors(lat, i)` returns `@inbounds view(lat.neighbors_table, 1:d_i, i)`—a stack-allocated `SubArray` with zero heap allocation.
  - Inner-loop kernels ([`neighbor_spin_sum`](file:///Users/raven/Projects/Criticality/src/ising.jl#L39-L48)) index `nb_table[k, i]` directly for `k in 1:d_i`.

- **TypeScript ([`web/src/engine/lattices.ts:17-42`](file:///Users/raven/Projects/Criticality/web/src/engine/lattices.ts#L17-L42)):**
  - `neighborTable: Int32Array` has length `N * zMax` (row-major stride `zMax`).
  - `degree: Uint8Array` has length `N`.
  - Neighbors of site `i` reside at indices `i * zMax + k` for `0 <= k < degree[i]`.

- **Small-$L$ Periodic Self/Duplicate Bond Deduplication:**
  Both [`_pack_neighbors!`](file:///Users/raven/Projects/Criticality/src/lattices.jl#L59-L78) in Julia and [`packNeighbors`](file:///Users/raven/Projects/Criticality/web/src/engine/lattices.ts#L17-L42) in TypeScript filter out self-loops (`c != site`) and deduplicate candidate indices before storing them in the table. This guarantees that even at $L = 2$ with `Periodic` boundary conditions (where `wrap(i+1, 2) == wrap(i-1, 2)`), each undirected bond is represented once.

### 2.2 Pre-Allocated Monte Carlo Workspace (`MCWorkspace` / `SimEngineBuffers`)

Both [`MCWorkspace`](file:///Users/raven/Projects/Criticality/src/montecarlo.jl#L9-L33) in Julia and [`SimEngineBuffers`](file:///Users/raven/Projects/Criticality/web/src/engine/algorithms.ts#L14-L39) in TypeScript pre-allocate all scratch arrays once per lattice initialization:

| Buffer Field | Julia Type | TypeScript Type | Length | Purpose |
| :--- | :--- | :--- | :---: | :--- |
| `bfs_stack` / `bfsStack` | `Vector{Int32}` | `Int32Array` | $N$ | Explicit DFS/BFS stack for Wolff cluster growth. |
| `cluster_nodes` / `clusterBuffer` | `Vector{Int32}` | `Int32Array` | $N$ | Records all site indices added to the current Wolff cluster so rejected flips ($h \neq 0$) can be reverted in $\mathcal{O}(|C|)$ time. |
| `uf_parent` / `ufParent` | `Vector{Int32}` | `Int32Array` | $N$ | Disjoint-set forest parent pointers for Hoshen-Kopelman / Swendsen-Wang. |
| `uf_size` / `ufSize` | `Vector{Int32}` | `Int32Array` | $N$ | Component size tracker for union-by-size balancing. |
| `cluster_flip` / `clusterFlip` | `BitVector` | `Uint8Array` | $N$ | Root-cluster flip decision flags in Swendsen-Wang. |
| `boltzmann_lut` / `boltzmannLut` | `Vector{Float64}` | `Float64Array` | $2 z_{\max} + 1$ | Precomputed $\exp(-2 \beta J p)$ lookup table for $p = s_i \sum_{j \in \partial i} s_j \in [-z_{\max}, +z_{\max}]$. |

---

## 3. Lattice Geometries, Chromatic Partitions & Metric Embeddings

Every lattice constructor in [`src/lattices.jl`](file:///Users/raven/Projects/Criticality/src/lattices.jl) and [`web/src/engine/lattices.ts`](file:///Users/raven/Projects/Criticality/web/src/engine/lattices.ts) builds:
1. The flat neighbor table (`neighbors_table` / `neighborTable`).
2. A **valid proper vertex coloring** (`sublattice_lists` / `sublatticeSites`) of chromatic number $\chi_c \in \{2, 3\}$ such that no two sites of the same color share an edge, enabling conflict-free parallel Heat-Bath / Checkerboard updates.
3. Exact Euclidean coordinates `(coords_x, coords_y)` where **every nearest-neighbor bond has exact Euclidean length $1.0$**.

### 3.1 Square Lattice ($z = 4$, Bipartite $\chi_c = 2$)
- **Unit cells:** $L \times L$, $B = 1$ site per cell, $N = L^2$.
- **Linear index (1-based Julia / 0-based TS):** $\text{idx}_{\text{JL}}(i, j) = (i - 1)L + j$; $\quad \text{idx}_{\text{TS}}(i, j) = i L + j$.
- **Euclidean coordinates:** $\mathbf{r}(i, j) = (j, i)$.
- **Chromatic coloring ($\chi_c = 2$):** $c(i, j) = (i + j) \bmod 2$.
- **Exact Ferromagnetic Critical Temperature ($h = 0$):**
  $$\frac{k_B T_c}{J} = \frac{2}{\ln(1 + \sqrt{2})} \approx 2.269185314213022$$

### 3.2 Triangular Lattice ($z = 6$, Tripartite $\chi_c = 3$)
- **Unit cells:** $L \times L$, $B = 1$ site per cell, $N = L^2$.
- **Topological neighbor offsets:** $(\Delta i, \Delta j) \in \{(\pm 1, 0), (0, \pm 1), (+1, +1), (-1, -1)\}$.
- **Euclidean Bravais basis:**
  $$\mathbf{a}_1 = (1, 0), \qquad \mathbf{a}_2 = \left(-\frac{1}{2}, \frac{\sqrt{3}}{2}\right), \qquad \mathbf{r}(i, j) = j \mathbf{a}_1 + i \mathbf{a}_2 = \left(j - \frac{1}{2}i, \; \frac{\sqrt{3}}{2}i\right)$$
  - *Verification:* Offsets $(0, 1) \mapsto \mathbf{a}_1$ (length $1$), $(1, 0) \mapsto \mathbf{a}_2$ (length $1$), and $(1, 1) \mapsto \mathbf{a}_1 + \mathbf{a}_2 = (+1/2, \sqrt{3}/2)$ (length $\sqrt{1/4 + 3/4} = 1$).
- **Chromatic coloring ($\chi_c = 3$):** $c(i, j) = (i + j) \bmod 3$.
  - *Verification:* The three bond directions change $(i + j)$ by $+1$, $+1$, and $+2 \equiv -1 \pmod 3$. None is $0 \pmod 3$, so no two neighbors share the same color!
- **Exact Ferromagnetic Critical Temperature ($J > 0, h = 0$):**
  $$\frac{k_B T_c}{J} = \frac{4}{\ln 3} \approx 3.640956906507206$$

### 3.3 Honeycomb Lattice ($z = 3$, Bipartite $\chi_c = 2$)
- **Unit cells:** $L \times L$, $B = 2$ sublattices $s \in \{0, 1\}$ per cell, $N = 2L^2$.
- **Linear index:** $\text{idx}_{\text{TS}}(i, j, s) = 2(i L + j) + s$.
- **Bond topology:** Site $A(i, j) = (i, j, 0)$ connects to $B(i, j)$, $B(i - 1, j)$, and $B(i, j - 1)$.
- **Euclidean embedding:**
  $$\mathbf{a}_j = \left(\frac{\sqrt{3}}{2}, \frac{3}{2}\right), \quad \mathbf{a}_i = \left(-\frac{\sqrt{3}}{2}, \frac{3}{2}\right), \quad \boldsymbol{\delta}_B = (0, 1)$$
  $$\mathbf{r}_A(i, j) = j \mathbf{a}_j + i \mathbf{a}_i, \qquad \mathbf{r}_B(i, j) = \mathbf{r}_A(i, j) + \boldsymbol{\delta}_B$$
  - *Verification:* The three bond vectors from $A(i, j)$ are $(0, 1)$, $(-\sqrt{3}/2, -1/2)$, and $(+\sqrt{3}/2, -1/2)$—all of exact unit length $1.0$ separated by $120^\circ$!
- **Chromatic coloring ($\chi_c = 2$):** $c(i, j, s) = s \in \{0, 1\}$.
- **Exact Ferromagnetic Critical Temperature ($h = 0$):**
  $$\frac{k_B T_c}{J} = \frac{2}{\ln(2 + \sqrt{3})} \approx 1.518651477993862$$

### 3.4 Kagome Lattice ($z = 4$, Tripartite $\chi_c = 3$)
- **Unit cells:** $L \times L$, $B = 3$ basis sites $s \in \{0, 1, 2\}$ per cell, $N = 3L^2$.
- **Linear index:** $\text{idx}_{\text{TS}}(i, j, s) = 3(i L + j) + s$.
- **Euclidean embedding:**
  $$\mathbf{a}_i = (2, 0), \quad \mathbf{a}_j = (1, \sqrt{3}), \quad \boldsymbol{\delta}_0 = (0, 0), \quad \boldsymbol{\delta}_1 = (1, 0), \quad \boldsymbol{\delta}_2 = \left(\frac{1}{2}, \frac{\sqrt{3}}{2}\right)$$
  $$\mathbf{r}(i, j, s) = i \mathbf{a}_i + j \mathbf{a}_j + \boldsymbol{\delta}_s$$
- **Chromatic coloring ($\chi_c = 3$):** $c(i, j, s) = s \in \{0, 1, 2\}$ (since every bond connects two distinct basis indices).
- **Exact Ferromagnetic Critical Temperature ($J > 0, h = 0$):**
  $$\frac{k_B T_c}{J} = \frac{4}{\ln(3 + 2\sqrt{3})} \approx 2.143319440328311$$

### 3.5 3D Cubic Lattice ($z = 6$, Bipartite $\chi_c = 2$)
- Supported in [`src/lattices.jl`](file:///Users/raven/Projects/Criticality/src/lattices.jl#L354-L427) ($N = L^3$, $T_c \approx 4.5115248 J$).

---

## 4. Statistical Mechanics & Markov Chain Monte Carlo (MCMC) Kernels

### 4.1 Hamiltonian, Local Field & Incremental Energy Tracking
The classical Ising Hamiltonian is:
$$\mathcal{H}(\{s_i\}) = -J \sum_{\langle i, j \rangle} s_i s_j - h \sum_{i=1}^N s_i, \qquad s_i \in \{-1, +1\}$$
Defining the local neighbor spin sum $S_{\partial i} = \sum_{j \in \partial i} s_j$ and local effective field $h_{\text{loc}, i} = J S_{\partial i} + h$:
- **Local Site Energy ([`local_energy`](file:///Users/raven/Projects/Criticality/src/ising.jl#L53-L57)):**
  $$e_i = -s_i (J S_{\partial i} + h)$$
- **Single-Spin Flip Energy Change ([`delta_energy`](file:///Users/raven/Projects/Criticality/src/ising.jl#L63-L67)):**
  $$\Delta E_i = \mathcal{H}(s_i \to -s_i) - \mathcal{H}(s_i) = 2 s_i (J S_{\partial i} + h)$$

### 4.2 Metropolis-Hastings with Precomputed Boltzmann LUT
- **Implementation:** [`metropolis_sweep!`](file:///Users/raven/Projects/Criticality/src/montecarlo.jl#L49-L77) (Julia) | [`metropolisSweep`](file:///Users/raven/Projects/Criticality/web/src/engine/algorithms.ts#L106-L143) (TypeScript).
- When $h = 0$, the integer product $p = s_i S_{\partial i}$ takes only $2 z_{\max} + 1$ discrete values in $\{-z_{\max}, \dots, +z_{\max}\}$. The Boltzmann factor $\exp(-2 \beta J p)$ is pre-tabulated in `boltzmann_lut[p + z_max + 1]`, avoiding transcendental `exp()` calls inside the $N$-step inner loop.

### 4.3 Glauber Dynamics
- **Implementation:** [`glauber_sweep!`](file:///Users/raven/Projects/Criticality/src/montecarlo.jl#L96-L107) (Julia) | [`glauberSweep`](file:///Users/raven/Projects/Criticality/web/src/engine/algorithms.ts#L147-L167) (TypeScript).
- Uses the continuous-time master-equation transition probability:
  $$W_{\text{Glauber}}(s_i \to -s_i) = \frac{1}{1 + \exp(\beta \Delta E_i)}$$

### 4.4 Chromatic Sublattice Checkerboard (Heat-Bath)
- **Implementation:** [`checkerboard_sweep!`](file:///Users/raven/Projects/Criticality/src/montecarlo.jl#L115-L129) (Julia) | [`checkerboardSweep`](file:///Users/raven/Projects/Criticality/web/src/engine/algorithms.ts#L171-L197) (TypeScript).
- Sweeps sequentially through the $\chi_c \in \{2, 3\}$ chromatic sublattices $V_1, \dots, V_{\chi_c}$. Since sites within $V_c$ share no bonds, their conditional probabilities given the rest of the lattice are mutually independent:
  $$P(s_i^{\text{new}} = +1 \mid \{s_j\}_{j \in \partial i}) = \frac{1}{1 + \exp(-2 \beta (J S_{\partial i} + h))}$$

### 4.5 Zero-Allocation Wolff Single-Cluster Update (Detailed Balance for $h \neq 0$ & Stopping-Time Analysis)
- **Implementation:** [`wolff_step!`](file:///Users/raven/Projects/Criticality/src/montecarlo.jl#L139-L214) & [`wolff_sweep!`](file:///Users/raven/Projects/Criticality/src/montecarlo.jl#L223-L227) (Julia) | [`wolffStep`](file:///Users/raven/Projects/Criticality/web/src/engine/algorithms.ts#L201-L273) & [`wolffSweep`](file:///Users/raven/Projects/Criticality/web/src/engine/algorithms.ts#L275-L286) (TypeScript).
- **In-Place Visited Marking ($\mathcal{O}(|C|)$ Complexity):**
  As soon as a neighbor $v$ is activated with probability $P_{\text{add}} = 1 - e^{-2\beta |J|}$, its spin is flipped immediately (`s[v] = -s[v]`) and its index is pushed onto `bfs_stack` and `cluster_nodes`. Because its spin is now inverted, subsequent checks `s[v] == target_spin` automatically evaluate to `false` without needing a `falses(N)` bit-array or an $\mathcal{O}(N)$ post-flip scan.
- **Exact Detailed Balance for $h \neq 0$:**
  During cluster growth, we accumulate the net magnetization change $\Delta M = -2 \sum_{u \in C} s_u^{\text{orig}}$. The Zeeman energy change is $\Delta E_h = -h \Delta M$. If $\Delta E_h > 0$, the cluster flip is accepted with probability $\exp(-\beta \Delta E_h)$; if rejected, we iterate over `cluster_nodes[1:cluster_len]` to revert the spins in $\mathcal{O}(|C|)$ time.
- **Why Variable Stopping-Time Loops Bias Observables:**
  A subtle Markov chain pitfall occurs if one defines a "sweep" as `while flipped < N: flipped += wolff_step!()` and measures right after the `while` loop terminates. Because choosing a random seed spin selects a cluster $C$ with probability $|C|/N$, larger clusters terminate the `while` loop in fewer steps than smaller clusters. Measuring at the stopping boundary systematically over-samples low-energy ordered configurations where $|C| \approx N$! Executing a **fixed number of cluster steps** per measurement eliminates stopping-time bias completely (verified against the exact 16-state $2 \times 2$ partition function in [`test/test_analysis_and_mc.jl:13-60`](file:///Users/raven/Projects/Criticality/test/test_analysis_and_mc.jl#L13-L60)).

### 4.6 Swendsen-Wang Multi-Cluster Decomposition & Conditional Field Heat-Bath
- **Implementation:** [`swendsen_wang_sweep!`](file:///Users/raven/Projects/Criticality/src/montecarlo.jl#L266-L332) (Julia) | [`swendsenWangSweep`](file:///Users/raven/Projects/Criticality/web/src/engine/algorithms.ts#L316-L384) (TypeScript).
- Decomposes the entire lattice into Fortuin-Kasteleyn connected components $C_1, \dots, C_K$ using Union-Find with path compression.
- **Exact Conditional Distribution for $h \neq 0$:**
  Given the active FK bond graph, all internal and boundary bond weights are fixed. The marginal Boltzmann weight of assigning spin orientation $s_r \in \{-1, +1\}$ to cluster $C_r$ of size $|C_r|$ is proportional to $\exp(\beta h |C_r| s_r)$. Sampling each cluster independently with the Heat-Bath probability:
  $$P(s_r^{\text{new}} = +1) = \frac{1}{1 + \exp(-2 \beta h |C_r|)}$$
  satisfies exact detailed balance for arbitrary $(J > 0, h)$.

### 4.7 Parallel Tempering (Replica Exchange MCMC)
- **Implementation:** [`parallel_tempering_step!`](file:///Users/raven/Projects/Criticality/src/montecarlo.jl#L412-L440) (Julia) | [`parallelTemperingSweep`](file:///Users/raven/Projects/Criticality/web/src/engine/algorithms.ts#L388-L448) (TypeScript).
- Evolves $R$ replicas across inverse temperatures $\beta_1 > \beta_2 > \dots > \beta_R$ and swaps configurations between adjacent replicas $(r, r+1)$ with probability:
  $$P_{\text{swap}}(r \leftrightarrow r+1) = \min\Big(1, \; \exp\big[(\beta_r - \beta_{r+1})(E_r - E_{r+1})\big]\Big)$$

### 4.8 Wang-Landau Flat-Histogram Density of States Sampler
- **Implementation:** [`wang_landau_simulation`](file:///Users/raven/Projects/Criticality/src/montecarlo.jl#L449-L530) (Julia) | [`wangLandauSweep`](file:///Users/raven/Projects/Criticality/web/src/engine/algorithms.ts#L452-L588) (TypeScript).
- Performs a random walk in bond-energy space $E_{\text{bond}} \in [-E_{\max}, +E_{\max}]$ with transition probability $P(E_1 \to E_2) = \min\big(1, \exp[\ln g(E_1) - \ln g(E_2)]\big)$, updating $\ln g(E) \leftarrow \ln g(E) + \ln f$ and halving $\ln f \leftarrow \ln f / 2$ whenever the visited energy histogram $H(E)$ satisfies $\min_E H(E) \ge 0.80 \bar{H}$.

---

## 5. Graph Algorithms: Hoshen-Kopelman Union-Find & Percolation Detection

Implemented in [`identify_clusters`](file:///Users/raven/Projects/Criticality/src/montecarlo.jl#L341-L408) (Julia) and [`identifyClusters`](file:///Users/raven/Projects/Criticality/web/src/engine/algorithms.ts#L592-L678) (TypeScript):
1. Initializes `parent[i] = i` and `sz[i] = 1` for $i \in 1\dots N$.
2. Iterates over all undirected bonds $(i, j)$ with $s_i == s_j$:
   - If `fk_bonds == true`, activates the bond with Fortuin-Kasteleyn probability $P_{\text{add}} = 1 - e^{-2\beta |J|}$.
   - If `fk_bonds == false`, activates all aligned nearest-neighbor bonds ($P_{\text{add}} = 1$).
3. Tracks unit-cell coordinate bounding boxes `[min_i, max_i, min_j, max_j]` for every root cluster $r$. Any cluster whose extent reaches $L - 1$ along row or column unit cells is flagged as the **percolating / spanning cluster** (`spanning_cluster_id`).

---

## 6. Spectral, Correlation, Renormalization Group & Scaling Algorithms

### 6.1 Self-Contained Radix-2 Cooley-Tukey 1D & 2D FFT
Both [`src/analysis.jl:8-140`](file:///Users/raven/Projects/Criticality/src/analysis.jl#L8-L140) and [`web/src/engine/fft.ts`](file:///Users/raven/Projects/Criticality/web/src/engine/fft.ts) implement in-place bit-reversal + butterfly Cooley-Tukey Radix-2 1D and 2D Fast Fourier Transforms with zero external binary library dependencies.

### 6.2 2D Static Structure Factor $S(k_x, k_y)$ & Critical Opalescence
- **Implementation:** [`structure_factor_2d`](file:///Users/raven/Projects/Criticality/src/analysis.jl#L228-L233) (Julia) | [`computeStructureAndCorrelations`](file:///Users/raven/Projects/Criticality/web/src/engine/analysis.ts#L42-L142) (TypeScript).
- Extracts the $L \times L$ Bravais unit-cell magnetization grid $m_{u_i, u_j}$ and computes:
  $$S(k_x, k_y) = \frac{1}{L^2} \left| \sum_{u_i, u_j} m_{u_i, u_j} e^{-2\pi i (k_x u_j + k_y u_i) / L} \right|^2$$
  centered at $\mathbf{k} = (0, 0)$ via `fftshift`.

### 6.3 Wiener-Khinchin Spatial Correlation $G(r)$ & Exact Second-Moment $\xi_{2\text{nd}}$
- **Implementation:** [`spatial_correlation`](file:///Users/raven/Projects/Criticality/src/analysis.jl#L243-L266) & [`correlation_length`](file:///Users/raven/Projects/Criticality/src/analysis.jl#L303-L337) (Julia) | [`computeStructureAndCorrelations`](file:///Users/raven/Projects/Criticality/web/src/engine/analysis.ts#L87-L133) (TypeScript).
- Computes the exact 2D periodic correlation matrix $G(\Delta i, \Delta j) = \mathcal{F}_{2\text{D}}^{-1}(| \mathcal{F}_{2\text{D}}(m) |^2) / L^2$ and averages along the principal lattice axes.
- Evaluates the discrete cosine transform over $r \in \{0, \dots, L/2\}$ using **exact periodic reflection multiplicities**:
  $$w_r = \begin{cases} 1 & \text{if } r = 0 \text{ or } (L \text{ even and } r = L/2) \\ 2 & \text{if } 1 \le r < L/2 \end{cases}$$
  $$\tilde{G}(0) = \sum_{r=0}^{L/2} w_r G(r), \qquad \tilde{G}(q_{\min}) = \sum_{r=0}^{L/2} w_r G(r) \cos\left(\frac{2\pi r}{L}\right)$$
  $$\xi_{2\text{nd}} = \frac{1}{2 \sin(\pi / L)} \sqrt{\max\left(0, \; \frac{\tilde{G}(0)}{\tilde{G}(q_{\min})} - 1\right)}$$

### 6.4 Unbiased Autocorrelation $C(t)$ & Madras-Sokal Automatic Windowing
- **Implementation:** [`autocorrelation`](file:///Users/raven/Projects/Criticality/src/analysis.jl#L150-L180) & [`integrated_autocorrelation_time`](file:///Users/raven/Projects/Criticality/src/analysis.jl#L189-L203) (Julia) | [`computeAutocorrelation`](file:///Users/raven/Projects/Criticality/web/src/engine/analysis.ts#L147-L207) (TypeScript).
- Normalizes lag $t$ by the exact number of overlapping pairs $(M - t)$:
  $$C(t) = \frac{1}{\sigma^2 (M - t)} \sum_{k=1}^{M-t} (x_k - \bar{x})(x_{k+t} - \bar{x})$$
- Accumulates $\tau_{\text{int}}(W) = \frac{1}{2} + \sum_{t=1}^W C(t)$ up to the Madras-Sokal self-consistent window $W \ge 5 \, \tau_{\text{int}}(W)$.

### 6.5 Real-Time Kadanoff Block-Spin Renormalization Group Tower
- **Implementation:** [`block_spin_rg`](file:///Users/raven/Projects/Criticality/src/analysis.jl#L345-L384) (Julia) | [`computeBlockSpinRG`](file:///Users/raven/Projects/Criticality/web/src/engine/analysis.ts#L212-L279) (TypeScript).
- Iteratively decimates $2 \times 2$ blocks of unit cells via majority rule ($L \to L/2 \to L/4 \to L/8$) with unbiased random tie-breaking when the block sum vanishes, and computes the renormalized nearest-neighbor correlation $G^{(k)}(1)$ at each scale $k$.

### 6.6 Continuous Interpolated Finite-Size Scaling (FSS) & Universal Data Collapse
- **Implementation:** [`finite_size_scaling`](file:///Users/raven/Projects/Criticality/src/analysis.jl#L412-L469) & [`universal_data_collapse`](file:///Users/raven/Projects/Criticality/src/analysis.jl#L497-L508) (Julia) | [`extractFSSEstimates`](file:///Users/raven/Projects/Criticality/web/src/engine/analysis.ts#L334-L408) & [`computeCollapseDispersion`](file:///Users/raven/Projects/Criticality/web/src/engine/analysis.ts#L413-L450) (TypeScript).
- Interpolates $U_4(T)$ curves onto a shared temperature interval to locate the exact root crossing $U_{4, L_1}(T_c^*) = U_{4, L_2}(T_c^*)$, then interpolates $\ln |m|(T)$ and $\ln \chi(T)$ continuously at $T_c^*$ to extract critical exponent ratios $\beta/\nu$ and $\gamma/\nu$ via linear regression against $\ln L$.

### 6.7 Delete-1 Block Jackknife & Landau Free Energy Landscape $F(m)$
- **Implementation:** [`jackknife_error`](file:///Users/raven/Projects/Criticality/src/observables.jl#L95-L117) & [`free_energy_landscape`](file:///Users/raven/Projects/Criticality/src/observables.jl#L126-L145) (Julia) | [`computeFreeEnergyLandscape`](file:///Users/raven/Projects/Criticality/web/src/engine/analysis.ts#L284-L320) (TypeScript).
- Partitions correlated time series into $B$ contiguous blocks, evaluates leave-one-block-out estimators $\theta_{(-b)}$, and computes the standard error:
  $$\sigma_{\text{JK}} = \sqrt{\frac{B - 1}{B} \sum_{b=1}^B \left(\theta_{(-b)} - \bar{\theta}\right)^2}$$

---

## 7. Web Worker Asynchronous Architecture & Backpressure Protocol

The standalone web application ([`web/src/`](file:///Users/raven/Projects/Criticality/web/src)) separates rendering from computation across three threads:

1. **Main UI Thread (`React 18` + `HTML5 Canvas`):**
   - Renders [`LatticeCanvas.tsx`](file:///Users/raven/Projects/Criticality/web/src/components/LatticeCanvas.tsx) and the 6 floating glassmorphic windows.
   - Sends `{ type: 'ACK_FRAME' }` inside `requestAnimationFrame` after painting each frame.
2. **Real-Time Simulation Worker ([`simulation.worker.ts`](file:///Users/raven/Projects/Criticality/web/src/engine/simulation.worker.ts)):**
   - Waits for `ACK_FRAME` before scheduling the next Monte Carlo tick, guaranteeing zero message-queue backpressure.
   - Processes `{ type: 'UPDATE_PARAMS' }` messages between sweeps so $T, J, h$, and algorithm changes take effect on the very next sweep without interrupting the simulation.
3. **Batch Sweep Worker ([`sweep.worker.ts`](file:///Users/raven/Projects/Criticality/web/src/engine/sweep.worker.ts)):**
   - Executes multi-temperature and multi-$L$ Finite-Size Scaling sweeps asynchronously, streaming `{ type: 'SWEEP_PROGRESS' }` updates as each temperature point finishes.

---

## 8. Complete API Reference (Julia & TypeScript)

### 8.1 Julia Package API (`IsingPhaseSim`)

```julia
using IsingPhaseSim

# 1. Create a lattice (Square, Triangular, Honeycomb, Kagome, Cubic)
lat = create_lattice("Kagome", 32; bc=Periodic)
tc  = critical_temperature(lat)              # 2.14331944...

# 2. Define Hamiltonian H = -J Σ s_i s_j - h Σ s_i
model = IsingModel(J=1.0, h=0.0)
ws    = MCWorkspace(nsites(lat), coordination(lat))

# 3. Run Monte Carlo sweeps (:metropolis, :glauber, :checkerboard, :wolff, :swendsen_wang)
mc_sweep!(lat, model, 1.0 / tc, :wolff, ws)

# 4. Cluster analysis & percolation
cl = identify_clusters(lat; β=1.0/tc, J=1.0, fk_bonds=true)
# cl.cluster_ids, cl.n_clusters, cl.max_cluster_size, cl.spanning_cluster_id

# 5. Spectral, Correlation & Block-Spin RG Analysis
Sq = structure_factor_2d(lat)                # Centered 2D S(kx, ky)
G  = spatial_correlation(lat)                # Axial/radial G(r)
xi = correlation_length(lat)                 # Second-moment ξ_2nd
rg = block_spin_rg(lat; max_steps=3)         # rg.levels, rg.nn_correlations

# 6. Multi-size Temperature Sweeps & Finite-Size Scaling
sweeps = [
    compute_sweep_results(
        run_temperature_sweep("Square", L, model; algo=:swendsen_wang, T_range=range(1.8, 2.8, length=25)),
        L, "Square"
    )
    for L in (8, 16, 32)
]
fss = finite_size_scaling(sweeps)            # (Tc, beta_nu, gamma_nu)
collapsed = universal_data_collapse(sweeps; Tc=fss.Tc, beta_nu=0.125, gamma_nu=1.75, nu=1.0)
```

---

## 9. Developer Extension Cookbook

### Adding a New Lattice Geometry
1. **Julia ([`src/lattices.jl`](file:///Users/raven/Projects/Criticality/src/lattices.jl)):** Define `struct MyLattice <: AbstractLattice` with the standard 11 fields (`L, spins, neighbors_table, degrees, sublattice_lists, coords_x, coords_y, cell_i, cell_j, basis_id, bc`), implement `coordination`, `is_bipartite`, `critical_temperature`, and register it in `create_lattice`.
2. **TypeScript ([`web/src/engine/lattices.ts`](file:///Users/raven/Projects/Criticality/web/src/engine/lattices.ts)):** Add the geometry name to `LatticeType` in [`types.ts`](file:///Users/raven/Projects/Criticality/web/src/engine/types.ts) and add its branch in `buildLatticeTopology(type, L, bc)` returning the flat `neighborTable`, `coordsX`, `coordsY`, and `bondSegments`. All 7 Monte Carlo algorithms and Canvas renderers will support it automatically.

### Adding a New Monte Carlo Kernel
1. **Julia ([`src/montecarlo.jl`](file:///Users/raven/Projects/Criticality/src/montecarlo.jl)):** Implement `my_kernel_sweep!(lat, model, β, ws)` and add `elseif algo == :my_kernel` to `mc_sweep!`.
2. **TypeScript ([`web/src/engine/algorithms.ts`](file:///Users/raven/Projects/Criticality/web/src/engine/algorithms.ts)):** Implement `myKernelSweep(buf, J, h, beta, prng)`, add `'MyKernel'` to `AlgorithmType` in [`types.ts`](file:///Users/raven/Projects/Criticality/web/src/engine/types.ts), and add its `case` to `executeOneSweep()` in [`simulation.worker.ts`](file:///Users/raven/Projects/Criticality/web/src/engine/simulation.worker.ts).
