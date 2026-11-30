# Criticality (`IsingPhaseSim`) — v1 Architecture & Technical Audit Report

> **Document Version:** v1.0 (Baseline Audit)  
> **Package Name:** `IsingPhaseSim` (`v0.1.0`)  
> **Language / Runtime:** Julia ($\ge 1.9$)  
> **Purpose:** Complete technical, mathematical, and architectural baseline audit prior to the v2 overhaul.

---

## 1. Executive Summary & Repository Structure

`Criticality` (packaged as [`IsingPhaseSim`](file:///Users/raven/Projects/Criticality/src/IsingPhaseSim.jl)) is a statistical mechanics simulation suite written in Julia for studying phase transitions and critical phenomena in the classical Ising model across five lattice geometries in 2D and 3D. It pairs a Monte Carlo physics engine with an interactive web-based dashboard built on `WGLMakie` and `Bonito`.

### Repository Layout
```text
Criticality/
├── Project.toml                 # Package metadata & dependencies (FFTW, WGLMakie, Observables, etc.)
├── Manifest.toml                # Locked dependency graph (Julia 1.9+)
├── Ising_Simulation_Guide.md    # Theoretical reference notes (MCMC, Cluster, Wang-Landau, Tensor Networks)
├── LICENSE                      # MIT License
├── src/
│   ├── IsingPhaseSim.jl         # Module entry point & public exports (42 exported symbols)
│   ├── lattices.jl              # 5 lattice geometries, topologies, and boundary conditions (363 lines)
│   ├── ising.jl                 # Ising Hamiltonian, O(N) total energy, O(z) local ΔE, magnetization (60 lines)
│   ├── montecarlo.jl            # Metropolis-Hastings, Wolff single-cluster, and T-sweep runner (176 lines)
│   ├── observables.jl           # Time-series container, Cv, χ, Binder cumulant U4, SweepResult (142 lines)
│   ├── analysis.jl              # FFT autocorrelation, τ_int, spatial G(r), second-moment ξ, FSS (300 lines)
│   └── gui.jl                   # Interactive WGLMakie + Bonito web server dashboard (316 lines)
└── test/
    ├── runtests.jl              # Test suite runner
    ├── test_lattices.jl         # Topology, coordination, and neighbor symmetry tests (199 lines)
    └── test_observables.jl      # Ground-state energy, ΔE consistency, and MCMC validity tests (136 lines)
```

---

## 2. Module-by-Module Technical & Nitty-Gritty Breakdown

### 2.1 Lattice Topologies ([`src/lattices.jl`](file:///Users/raven/Projects/Criticality/src/lattices.jl))

All geometries inherit from [`AbstractLattice`](file:///Users/raven/Projects/Criticality/src/lattices.jl#L9) and share an identical concrete memory layout:
```julia
L::Int                              # Linear system size (unit cells per dimension)
spins::Vector{Int8}                 # Contiguous 1D spin array, s_i ∈ {-1, +1}
neighbors_list::Vector{Vector{Int}} # Precomputed adjacency list per site
bc::BoundaryCondition               # Enum: Periodic or Open
```

| Lattice Type | Struct | Dim | Coordination $z$ | Total Sites $N$ | Unit Cell / Indexing Formula | `spin_matrix` Projection |
| :--- | :--- | :---: | :---: | :---: | :--- | :--- |
| **Square** | [`SquareLattice`](file:///Users/raven/Projects/Criticality/src/lattices.jl#L48-L53) | 2D | $4$ | $L^2$ | `(i-1)*L + j` | $L \times L$ `reshape` |
| **Triangular** | [`TriangularLattice`](file:///Users/raven/Projects/Criticality/src/lattices.jl#L99-L104) | 2D | $6$ | $L^2$ | `(i-1)*L + j` with offsets $\pm(1,0), \pm(0,1), \pm(1,1)$ | $L \times L$ `reshape` |
| **Honeycomb** | [`HoneycombLattice`](file:///Users/raven/Projects/Criticality/src/lattices.jl#L143-L148) | 2D | $3$ | $2L^2$ | `2*((i-1)*L + (j-1)) + s + 1`, $s \in \{0,1\}$ (A/B sublattices) | $2L \times L$ interleaved copy |
| **Kagome** | [`KagomeLattice`](file:///Users/raven/Projects/Criticality/src/lattices.jl#L212-L217) | 2D | $4$ | $3L^2$ | `3*((i-1)*L + (j-1)) + s + 1`, $s \in \{0,1,2\}$ (corner-sharing triangles) | $3L \times L$ interleaved copy |
| **Cubic** | [`CubicLattice`](file:///Users/raven/Projects/Criticality/src/lattices.jl#L295-L300) | 3D | $6$ | $L^3$ | `(i-1)*L^2 + (j-1)*L + k` | $L \times L$ 2D slice at $k = \max(1, \lfloor L/2 \rfloor)$ |

#### Implementation Details & Edge Cases:
- **Adjacency List Overhead:** Storing `neighbors_list::Vector{Vector{Int}}` allocates $N$ separate heap-allocated `Vector{Int}` objects. During tight Monte Carlo loops, iterating over `neighbors(lat, i)` chases pointers across non-contiguous heap memory rather than using stack-allocated tuples (`NTuple{z, Int}`) or flat `Matrix{Int}` / stencil arithmetic.
- **Small-$L$ Periodic Self/Double-Bonding:** For `Periodic` boundary conditions with $L \le 2$, `wrap(i+1, 2) == wrap(i-1, 2)`, which causes duplicate neighbor entries in `neighbors_list` (e.g., on $L=2$ Square PBC, each site gets 2 distinct neighbors listed twice).
- **Kagome Open Boundary Conditions (OBC):** In [`KagomeLattice`](file:///Users/raven/Projects/Criticality/src/lattices.jl#L232-L275):
  - Site $0$ in cell $(i,j)$ connects to `(i, j-1, 2)` when `j > 1`, and `(i-1, j, 1)` when `i > 1`.
  - Site $1$ connects to `(i+1, j, 0)` when `i < L`, and `(i+1, j-1, 2)` when `i < L && j > 1`.
  - Site $2$ connects to `(i, j+1, 0)` when `j < L`, and `(i-1, j+1, 1)` when `i > 1 && j < L`.
  - **Verification:** Let cell $(i,j)$ have site $1$ and cell $(i',j') = (i+1, j-1)$ have site $2$. Site $1$ in $(i,j)$ checks `i < L && j > 1`, which is equivalent to $i' = i+1 \le L \implies i' > 1$ and $j' = j-1 \ge 1 \implies j' < L$. Thus, bond symmetry $\text{j} \in \text{nb}(i) \iff \text{i} \in \text{nb}(j)$ is strictly preserved under both PBC and OBC! (Note: [`test_lattices.jl`](file:///Users/raven/Projects/Criticality/test/test_lattices.jl#L122-L139) only tested Kagome PBC and Honeycomb PBC, omitting OBC tests for both).

---

### 2.2 Ising Hamiltonian & Local Energy ([`src/ising.jl`](file:///Users/raven/Projects/Criticality/src/ising.jl))

The Hamiltonian implemented in [`IsingModel`](file:///Users/raven/Projects/Criticality/src/ising.jl#L5-L8) is:
$$H = -J \sum_{\langle i,j \rangle} s_i s_j - h \sum_{i=1}^N s_i, \quad s_i \in \{-1, +1\}$$

- **Full Energy ([`energy`](file:///Users/raven/Projects/Criticality/src/ising.jl#L16-L31)):** Iterates over $i \in 1\dots N$ and counts bonds with `j > i` to avoid double-counting. Runs in $\mathcal{O}(zN)$ time.
- **Local Spin-Flip Energy ([`delta_energy`](file:///Users/raven/Projects/Criticality/src/ising.jl#L40-L48)):** Flipping $s_i \to -s_i$ yields:
  $$\Delta E = H(s'_i = -s_i) - H(s_i) = 2 s_i \left( J \sum_{j \in \partial i} s_j + h \right)$$
  Runs in $\mathcal{O}(z)$ time.
- **Integer Overflow Subtlety in [`magnetization`](file:///Users/raven/Projects/Criticality/src/ising.jl#L51-L53):** `sum(spins(lat))` sums a `Vector{Int8}`, which in Julia promotes the accumulator to `Int64` (safe from overflow).

---

### 2.3 Monte Carlo Engine ([`src/montecarlo.jl`](file:///Users/raven/Projects/Criticality/src/montecarlo.jl))

1. **Metropolis Single-Spin Flip ([`metropolis_sweep!`](file:///Users/raven/Projects/Criticality/src/montecarlo.jl#L11-L26)):**
   - Performs $N$ random site selections `i = rand(1:N)`.
   - Evaluates `exp(-β * dE)` on the fly inside the inner loop when `dE > 0.0` instead of using a precomputed lookup table (even though a comment on line 15 notes that $\Delta E$ takes only a few discrete values when $h=0$).
2. **Wolff Single-Cluster Update ([`wolff_step!`](file:///Users/raven/Projects/Criticality/src/montecarlo.jl#L48-L82) & [`wolff_sweep!`](file:///Users/raven/Projects/Criticality/src/montecarlo.jl#L87-L94)):**
   - Bond activation probability: $P_{\text{add}} = 1 - e^{-2\beta J}$.
   - Uses a `BitVector` (`cluster = falses(N)`) and a dynamic `Vector{Int}` (`stack = Int[seed]`) allocated **fresh on every single cluster step**, followed by an $\mathcal{O}(N)$ full-lattice scan (`for i in 1:N if cluster[i] s[i] = -s[i] end`) instead of flipping spins as they are added to the cluster!
   - **Critical Physics Bugs in `wolff_step!` (Detailed in Section 3 below):**
     1. Ignores external magnetic field $h \neq 0$ (violates detailed balance when $h \neq 0$).
     2. Unsafe for antiferromagnetic coupling $J < 0$ ($P_{\text{add}} \le 0$, causing `wolff_sweep!` to spin in $N$ single-site flips that unconditionally accept with probability 1, sampling $T = \infty$!).
3. **Temperature Sweep Runner ([`run_temperature_sweep`](file:///Users/raven/Projects/Criticality/src/montecarlo.jl#L120-L175)):**
   - Re-initializes a fresh random lattice (`create_lattice(...)`) at every temperature $T$ instead of annealing from the previous temperature configuration.
   - Recomputes full $\mathcal{O}(zN)$ [`energy(model, lat)`](file:///Users/raven/Projects/Criticality/src/montecarlo.jl#L155) and $\mathcal{O}(N)$ [`magnetization(lat)`](file:///Users/raven/Projects/Criticality/src/montecarlo.jl#L156) at every measurement step rather than tracking $\Delta E$ and $\Delta M$ incrementally during updates.
   - Single-threaded loop over `T_range`.

---

### 2.4 Physical Observables ([`src/observables.jl`](file:///Users/raven/Projects/Criticality/src/observables.jl))

[`ObservableSet`](file:///Users/raven/Projects/Criticality/src/observables.jl#L9-L30) records intensive per-spin time series $e = E/N$ and $m = M/N$, along with $e^2, m^2, m^4, |m|$.
- **Specific Heat per spin ([`specific_heat`](file:///Users/raven/Projects/Criticality/src/observables.jl#L64-L70)):**
  $$C_v = \beta^2 N \left( \langle e^2 \rangle - \langle e \rangle^2 \right) = \frac{\langle E^2 \rangle - \langle E \rangle^2}{N k_B T^2}$$
  *(Mathematically exact intensive heat capacity with $k_B = 1$).*
- **Magnetic Susceptibility per spin ([`susceptibility`](file:///Users/raven/Projects/Criticality/src/observables.jl#L75-L81)):**
  $$\chi = \beta N \left( \langle m^2 \rangle - \langle |m| \rangle^2 \right)$$
  *(Standard finite-size connected susceptibility proxy below/near $T_c$ for $h=0$, though true thermodynamic $\chi$ above $T_c$ uses $\langle m \rangle = 0$).*
- **Binder Fourth-Order Cumulant ([`binder_cumulant`](file:///Users/raven/Projects/Criticality/src/observables.jl#L87-L91)):**
  $$U_4 = 1 - \frac{\langle m^4 \rangle}{3 \langle m^2 \rangle^2}$$
  *(Approaches $2/3$ in the ordered phase $T \ll T_c$ and $0$ in the Gaussian disordered phase $T \gg T_c$).*

---

### 2.5 Critical Analysis & Finite-Size Scaling ([`src/analysis.jl`](file:///Users/raven/Projects/Criticality/src/analysis.jl))

1. **FFT Autocorrelation ([`autocorrelation`](file:///Users/raven/Projects/Criticality/src/analysis.jl#L15-L43)):**
   - Zero-pads mean-centered time series $\tilde{x}_k = x_k - \bar{x}$ of length $N$ to `nextpow(2, 2N)`, applies Wiener-Khinchin via `ifft(fft(x_padded) .* conj.(fft(x_padded)))`, and normalizes by `var_x * N`.
   - **Subtlety:** Dividing by `var_x * N` instead of `var_x * (N - t)` gives the biased estimator that decays artificially by $(1 - t/N)$ at large lags $t$.
2. **Integrated Autocorrelation Time ([`integrated_autocorrelation_time`](file:///Users/raven/Projects/Criticality/src/analysis.jl#L51-L61)):**
   - Computes $\tau_{\text{int}} = \frac{1}{2} + \sum_{t=1}^{t_{\text{cut}}} C(t)$, truncating when $C(t) < 0.05$ (rather than Madras-Sokal self-consistent windowing $t_{\text{cut}} \ge c \, \tau_{\text{int}}$).
3. **Spatial Correlation Function ([`spatial_correlation`](file:///Users/raven/Projects/Criticality/src/analysis.jl#L74-L143)):**
   - Computes $G(r) = \langle s_{i,j} s_{i, j+r} \rangle - \bar{s}^2$ for $r \in 0 \dots \lfloor L/2 \rfloor$ along a single lattice direction (`j` in 2D, `k` in 3D).
   - **Major Physics Flaw:** Computes $G(r)$ on a **single instantaneous spin snapshot** `lat` and subtracts the spatial mean squared $\bar{s}^2 = \left(\frac{1}{N}\sum_i s_i\right)^2$ of that single snapshot! Furthermore, for correlation length estimation, subtracting $\bar{s}^2$ on a finite lattice forces $\sum_{r} G(r) = 0$, which breaks the second-moment formula (see Section 3.1 below).
4. **Second-Moment Correlation Length ([`correlation_length`](file:///Users/raven/Projects/Criticality/src/analysis.jl#L154-L187)):**
   - Attempts to compute $\xi = \frac{1}{2\sin(\pi/L)} \sqrt{\frac{\tilde{G}(0)}{\tilde{G}(q_{\min})} - 1}$, with a fallback to $1/e$ linear interpolation.
5. **Finite-Size Scaling ([`finite_size_scaling`](file:///Users/raven/Projects/Criticality/src/analysis.jl#L200-L299)):**
   - Finds pairwise crossings of $U_4(T)$ between adjacent sizes $L_i, L_{i+1}$, averages them to get $T_c$, and performs OLS log-log regression on $|m(T_{\text{nearest}})| \sim L^{-\beta/\nu}$ and $\chi(T_{\text{nearest}}) \sim L^{\gamma/\nu}$.

---

### 2.6 Interactive Web Dashboard ([`src/gui.jl`](file:///Users/raven/Projects/Criticality/src/gui.jl))

- Built on `WGLMakie` + `Bonito.App`, served on `0.0.0.0:8080`.
- Provides reactive `Observables` for lattice geometry, $L \in 8:4:64$, boundary condition, $T \in [0.1, 6.0]$, $J \in [-3.0, 3.0]$, $h \in [-2.0, 2.0]$, and algorithm (`Metropolis` / `Wolff`).
- Renders 5 axes in a $1000 \times 800$ dark-themed `Figure`:
  1. `ax_spin`: 2D `heatmap!` of `spin_data` (`colormap=:RdBu`).
  2. `ax_en`: Live energy per spin vs step.
  3. `ax_mag`: Live magnetization per spin vs step.
  4. `ax_cv`: Specific heat $C_v$ vs $T$ (populated during Temperature Sweep).
  5. `ax_chi`: Susceptibility $\chi$ vs $T$ (populated during Temperature Sweep).
- **Dead / Unplotted Observables in `gui.jl`:**
  - `sweep_E`, `sweep_absM`, `sweep_U4`, `autocorr_data`, `autocorr_lags`, `corr_func_data`, `corr_func_r`, `tau_int_val`, `corr_length_val`, `T_start`, and `T_end` are computed and updated in `gui.jl` (lines 37–56, 74–88, 240–241), **but are never wired to any plot or DOM element in the UI!**

---

## 3. Mathematical Sanity Check & Critical Bugs Discovered

In accordance with rigorous mathematical verification, every formula in the codebase was audited from first principles. Several **critical mathematical and physical bugs** were identified in v1:

### 3.1 Bug #1: Broken Second-Moment Correlation Length $\xi$ (`src/analysis.jl:107-171`)
In [`spatial_correlation`](file:///Users/raven/Projects/Criticality/src/analysis.jl#L105-L117), the connected correlation along rows of length $L$ is computed as:
$$G(r) = \frac{1}{L^2} \sum_{i=1}^L \sum_{j=1}^L s_{i,j} s_{i, \text{mod}_1(j+r, L)} - \bar{s}^2$$
Then, in [`correlation_length`](file:///Users/raven/Projects/Criticality/src/analysis.jl#L159-L165), the Fourier modes $\tilde{G}(0)$ and $\tilde{G}(q_{\min})$ ($q_{\min} = 2\pi/L$) are computed by summing **only over the half-lattice** $r \in \{0, 1, \dots, \lfloor L/2 \rfloor\}$:
```julia
G_tilde_0 = sum(G)
q_min = 2π / L
G_tilde_q = 0.0
for r in 0:r_max
    G_tilde_q += G[r+1] * cos(q_min * r)
end
```
**Why this fails mathematically (3 compounding errors):**
1. **Missing reflection weights in Discrete Cosine Transform:** On a periodic ring of length $L$ (for even $L$), $G(L - r) = G(r)$. The full discrete Fourier transform over $r \in \{0, \dots, L-1\}$ is:
   $$\tilde{G}_{\text{full}}(q) = \sum_{r=0}^{L-1} G(r) e^{-iqr} = G(0) + 2 \sum_{r=1}^{L/2 - 1} G(r) \cos(qr) + G(L/2) \cos(q L/2)$$
   By summing `for r in 0:r_max` with weight $1$ on all terms, `G_tilde_0` and `G_tilde_q` over-weight $r=0$ and $r=L/2$ by a factor of $2$ relative to interior points $1 \le r < L/2$!
2. **Vanishing Zero-Momentum Mode ($\tilde{G}(0) \le 0$) due to Single-Snapshot $\bar{s}^2$ Subtraction:**
   Notice that if we sum $G(r)$ over the full periodic row $r \in 0 \dots L-1$:
   $$\sum_{r=0}^{L-1} \left( \frac{1}{L^2} \sum_{i=1}^L \sum_{j=1}^L s_{i,j} s_{i, j+r} - \bar{s}^2 \right) = \frac{1}{L} \sum_{i=1}^L (\bar{s}_{\text{row } i})^2 - L \bar{s}^2$$
   Because subtracting the global spatial average $\bar{s}^2$ removes the $q=0$ mode (and in 1D/isotropic limits $\sum_{r=0}^{L-1} G_{\text{conn}}(r) = 0$), the standard second-moment correlation length $\xi_{2\text{nd}}$ **must** be defined using the **unsubtracted** structure factor $S(q) = \frac{1}{N} \langle |\sum_{\mathbf{r}} s_{\mathbf{r}} e^{-i\mathbf{q}\cdot\mathbf{r}}|^2 \rangle$ (or using ensemble averages above $T_c$ where $\langle s \rangle = 0$).
3. **Always Hits Fallback / Returns `0.1`:** Because of (1) and (2), `G_tilde_0 / G_tilde_q > 1` almost always fails or produces garbage, dropping into the $1/e$ linear interpolation fallback on a noisy single snapshot.

---

### 3.2 Bug #2: Wolff Algorithm Violates Detailed Balance for $h \neq 0$ and Breaks for $J < 0$ (`src/montecarlo.jl:48-82`)
In [`wolff_step!`](file:///Users/raven/Projects/Criticality/src/montecarlo.jl#L51):
```julia
P_add = 1.0 - exp(-2.0 * β * model.J)
```
The cluster is grown and flipped unconditionally with probability $1$.
- **Case 1 ($h \neq 0$):** Flipping a cluster $C$ of size $|C|$ with spin $s_C$ changes the Zeeman field energy by $\Delta E_h = 2 h s_C |C|$. Because `wolff_step!` completely ignores `model.h`, the acceptance probability of $1$ violates detailed balance whenever $h \neq 0$! (And the GUI allows the user to slide $h \in [-2, 2]$ while using `Wolff`!). To satisfy detailed balance with $h \neq 0$, either a ghost spin (Coniglio-Klein / Swendsen-Wang with ghost site) must be introduced or the cluster flip must be accepted with Metropolis probability $\min(1, e^{-2\beta h s_C |C|})$.
- **Case 2 ($J < 0$, Antiferromagnetic):** When $J < 0$, $-2\beta J > 0 \implies e^{-2\beta J} > 1 \implies P_{\text{add}} < 0$. Consequently, `rand() < P_add` is **always false**. Every `wolff_step!` creates a cluster of size $1$ (just `seed`) and flips `s[seed] = -s[seed]` **unconditionally (with probability 1)**! Thus, running Wolff with $J < 0$ in the GUI simulates an infinite-temperature ($T = \infty$) random coin flip!

---

### 3.3 Bug #3: Incorrect Binder Cumulant Crossing Interpolation (`src/analysis.jl:259-289`)
In [`_find_binder_crossing`](file:///Users/raven/Projects/Criticality/src/analysis.jl#L269-L287):
```julia
j = argmin(abs.(r2.T .- T))
T_next = r1.T[i+1]
j_next = argmin(abs.(r2.T .- T_next))
```
Instead of linearly interpolating $U_{4,2}(T)$ at $T = r_1.T[i]$, it snaps to the nearest grid index `j` in `r2.T`. Next, when computing the crossing fraction:
```julia
diff_now = r1.U4[i] - r2.U4[j]
diff_next = r1.U4[i+1] - r2.U4[j_next]
```
And then evaluating $\beta/\nu$ and $\gamma/\nu$ in [`finite_size_scaling`](file:///Users/raven/Projects/Criticality/src/analysis.jl#L224-L244):
```julia
idx = argmin(abs.(r.T .- Tc))
m_tc = r.absM[idx]
```
It evaluates $|m|$ and $\chi$ at the **nearest discrete grid point** `r.T[idx]` rather than interpolating $|m|(T_c)$ and $\chi(T_c)$ (or using histogram reweighting). On a coarse temperature grid, this introduces huge discretization errors into the critical exponents $\beta/\nu$ and $\gamma/\nu$.

---

### 3.4 Bug #4: Performance & Memory Allocation Bottlenecks
1. **$\mathcal{O}(N)$ Allocations & Full-Lattice Scan per Single Wolff Step (`src/montecarlo.jl:58-79`):**
   At high temperatures ($T > T_c$), average cluster size $\langle |C| \rangle \sim \mathcal{O}(1)$. Thus [`wolff_sweep!`](file:///Users/raven/Projects/Criticality/src/montecarlo.jl#L87-L94) calls `wolff_step!` $\sim \mathcal{O}(N)$ times per sweep. Inside `wolff_step!`, `cluster = falses(N)` and `for i in 1:N if cluster[i] s[i] = -s[i] end` take $\mathcal{O}(N)$ time and allocate heap memory on every call. Consequently, **one Wolff sweep at high $T$ takes $\mathcal{O}(N^2)$ time instead of $\mathcal{O}(N)$!**
   *Fix:* Flip `s[j] = -s[j]` immediately when adding `j` to `stack` (since flipped spins already have `s[j] == -cluster_spin`, they naturally act as their own visited mask without needing `cluster = falses(N)` or a post-pass scan!).
2. **$\mathcal{O}(N)$ Full-Lattice Energy Recalculation on Every Measurement (`src/montecarlo.jl:155`, `src/gui.jl:146,217`):**
   Recomputing `energy(model, lat)` loops over all $N$ sites and $zN$ neighbor entries instead of maintaining running energy $E$ and magnetization $M$ or vectorizing.
3. **Pointer-Chasing `Vector{Vector{Int}}` in `AbstractLattice`:**
   Every call to `neighbors(lat, i)` dereferences a pointer to a heap-allocated `Vector{Int}`. Since $z$ is small ($3, 4, 6$), storing neighbors in a flat `Matrix{Int}` of size $(z, N)$ or `Vector{NTuple{z, Int}}` eliminates pointer indirection and enables SIMD/cache locality.
4. **Live GUI Modifying `current_model` Mid-Run Race Conditions (`src/gui.jl:113-116, 138`):**
   In `gui.jl:138`, `mod = current_model[]` is captured once before the `while running[]` loop. Changing the `J` or `h` sliders during a live run updates `current_model[]`, **which has zero effect on the running simulation loop** until `Stop` and `Start` are clicked! Similarly, changing `algo_dropdown` during a run has no effect.

---

## 4. Test Coverage & Quality Audit

Running the test suite (`test/runtests.jl`) covers:
- [`test/test_lattices.jl`](file:///Users/raven/Projects/Criticality/test/test_lattices.jl): Checks `nsites`, `coordination`, neighbor count, neighbor symmetry ($j \in \partial i \iff i \in \partial j$), no self-loops (for $L \ge 4$), spin operations, and `create_lattice` factory.
  - **Missing in `test_lattices.jl`:** `HoneycombLattice` OBC, `KagomeLattice` OBC, small-$L$ edge cases ($L=2$).
- [`test/test_observables.jl`](file:///Users/raven/Projects/Criticality/test/test_observables.jl): Checks ferromagnetic ground-state energy $E_0 = -zNJ/2$ (for Square, Triangular, Honeycomb, Cubic; omits Kagome), `delta_energy` exactness against full `energy` difference, external field $h$ energy, spin validity $\pm 1$ after Metropolis/Wolff, and non-`NaN` `ObservableSet` outputs.
  - **Missing across entire test suite:**
    1. **Zero tests for [`src/analysis.jl`](file:///Users/raven/Projects/Criticality/src/analysis.jl):** `autocorrelation`, `integrated_autocorrelation_time`, `spatial_correlation`, `correlation_length`, and `finite_size_scaling` are completely untested.
    2. **Zero tests for [`run_temperature_sweep`](file:///Users/raven/Projects/Criticality/src/montecarlo.jl#L120) and [`compute_sweep_results`](file:///Users/raven/Projects/Criticality/src/observables.jl#L107).**
    3. **Zero physical accuracy / detailed balance tests:** No validation against exact 2D Ising Onsager solutions ($T_c = 2/\ln(1+\sqrt{2}) \approx 2.269185$, internal energy $u(T_c) = -\sqrt{2}J$) or exact $2 \times 2$ partition function benchmarks.

---

## 5. Roadmap & Opportunities for the v2 Upgrade

When upgrading `Criticality` from v1 to v2, the following pillars will transform it into a research-grade, high-performance statistical physics platform:

1. **Zero-Allocation, Cache-Optimal Core Engine:**
   - Replace `Vector{Vector{Int}}` with flat static neighbor tables (`Matrix{Int32}` or `SVector`/`NTuple{z, Int32}`).
   - Fix `wolff_step!` to be $\mathcal{O}(|C|)$ strictly (in-place spin flip on cluster addition + pre-allocated buffer) so high-$T$ Wolff sweeps run in $\mathcal{O}(N)$ instead of $\mathcal{O}(N^2)$.
   - Precompute Boltzmann lookup tables for Metropolis/Glauber when $h=0$ or uniform $z$, and track $\Delta E, \Delta M$ incrementally.
   - Multi-threaded temperature sweeps (`Threads.@threads`) with thermal annealing and independent per-thread RNGs (`Xoshiro`).
2. **Expanded Algorithms (Fulfilling `Ising_Simulation_Guide.md`):**
   - **Glauber Dynamics** & **Checkerboard (Red-Black) Parallel Metropolis**.
   - **Swendsen-Wang Multi-Cluster** algorithm.
   - **Parallel Tempering (Replica Exchange MCMC)** for frustrated systems (e.g., antiferromagnetic Triangular & Kagome lattices where $J < 0$).
   - **Wang-Landau Flat-Histogram Sampling** to directly compute density of states $g(E)$ and free energy/entropy across all $T$.
   - Proper handling of $h \neq 0$ and $J < 0$ in cluster algorithms (ghost spin / Metropolis cluster acceptance / safety guards).
3. **Mathematically Rigorous Physics & Statistical Analysis:**
   - Fix 2D/3D structure factor $S(\mathbf{q})$ and second-moment correlation length $\xi_{2\text{nd}}$ using proper full-lattice FFT / ensemble averages.
   - Madras-Sokal automatic windowing for integrated autocorrelation time $\tau_{\text{int}}$.
   - **Jackknife & Bootstrap Error Analysis** for non-linear observables ($C_v, \chi, U_4, \xi$).
   - **Histogram Reweighting (Ferrenberg-Swendsen)** for pinpoint $T_c$ and critical exponent extraction in Finite-Size Scaling.
4. **Upgraded Interactive Dashboard (`gui.jl`):**
   - Fix live reactive parameter updates ($J, h$, algorithm) without requiring restart.
   - Surface all hidden plots: $U_4(T)$ Binder crossings, $G(r)$ spatial correlation, $C(t)$ autocorrelation with $\tau_{\text{int}}$, $\xi(T)$, 3D volumetric/isosurface rendering for `CubicLattice`, and true geometric rendering for Honeycomb/Kagome/Triangular lattices (instead of distorted rectangular heatmaps).
