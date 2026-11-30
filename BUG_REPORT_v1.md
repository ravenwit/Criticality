# Criticality (`IsingPhaseSim`) — v1 Detailed Bug & Mitigation Dossier

> **Document Version:** v1.0 (Bug Isolation & Remediation Reference)  
> **Companion Document:** [`REPORT_v1.md`](file:///Users/raven/Projects/Criticality/REPORT_v1.md)  
> **Scope:** Exhaustive mathematical derivations, root-cause analyses, physical consequences, and concrete code mitigations for every bug, numerical flaw, performance bottleneck, and UI defect in `IsingPhaseSim` v0.1.0.

---

## Summary Matrix of Identified Bugs

| ID | Category | Severity | Location | Summary |
| :--- | :--- | :---: | :--- | :--- |
| **BUG-01** | Physics / Math | **Critical** | [`src/analysis.jl:105-187`](file:///Users/raven/Projects/Criticality/src/analysis.jl#L105-L187) | Second-moment correlation length $\xi_{2\text{nd}}$ & $G(r)$ fail due to missing periodic reflection weights ($2\times$), single-snapshot $\bar{s}^2$ zero-mode cancellation, and 1D-only slicing. |
| **BUG-02** | Physics / MCMC | **Critical** | [`src/montecarlo.jl:48-82`](file:///Users/raven/Projects/Criticality/src/montecarlo.jl#L48-L82) | Wolff cluster algorithm violates detailed balance when $h \neq 0$ and degenerates into an infinite-temperature ($T=\infty$) random coin flip when $J < 0$. |
| **BUG-03** | Performance | **High** | [`src/montecarlo.jl:58-94`](file:///Users/raven/Projects/Criticality/src/montecarlo.jl#L58-L94) | `wolff_step!` allocates `falses(N)` and scans all $N$ spins per cluster, turning an $\mathcal{O}(N)$ high-$T$ Wolff sweep into an $\mathcal{O}(N^2)$ bottleneck. |
| **BUG-04** | Numerical / FSS | **High** | [`src/analysis.jl:200-289`](file:///Users/raven/Projects/Criticality/src/analysis.jl#L200-L289) | Finite-Size Scaling (`finite_size_scaling`) snaps to nearest discrete $T$-grid indices instead of interpolating $U_4(T)$, $|m|(T_c)$, and $\chi(T_c)$. |
| **BUG-05** | Statistics | **Medium** | [`src/analysis.jl:15-61`](file:///Users/raven/Projects/Criticality/src/analysis.jl#L15-L61) | FFT autocorrelation normalizes by $N$ instead of $(N - t)$ (biased estimator) and uses an arbitrary fixed threshold ($0.05$) instead of Madras-Sokal windowing for $\tau_{\text{int}}$. |
| **BUG-06** | Topology | **Medium** | [`src/lattices.jl:58-328`](file:///Users/raven/Projects/Criticality/src/lattices.jl#L58-L328) | Periodic boundary conditions at $L \le 2$ generate duplicate neighbor bonds (`wrap(i+1, 2) == wrap(i-1, 2)`), corrupting coordination and bond energy. |
| **BUG-07** | Performance | **Medium** | [`src/lattices.jl:48-300`](file:///Users/raven/Projects/Criticality/src/lattices.jl#L48-L300), [`src/montecarlo.jl:11-26, 155`](file:///Users/raven/Projects/Criticality/src/montecarlo.jl#L11-L26) | Pointer-chasing `Vector{Vector{Int}}` adjacency lists, un-tabulated `exp(-β*dE)` calls in inner loops, and full $\mathcal{O}(zN)$ energy recomputations on every measurement. |
| **BUG-08** | Concurrency / UI | **High** | [`src/gui.jl:113-173`](file:///Users/raven/Projects/Criticality/src/gui.jl#L113-L173) | Live simulation loop captures `mod = current_model[]` and `algo` once before entering `while running[]`; moving $J$, $h$, or algorithm controls mid-run silently does nothing. |
| **BUG-09** | Dead UI Code | **Medium** | [`src/gui.jl:37-56, 74-88, 240-241`](file:///Users/raven/Projects/Criticality/src/gui.jl#L37-L56) | 10 computed `Observables` (`sweep_E`, `sweep_absM`, `sweep_U4`, `autocorr_data`, `corr_func_data`, `tau_int_val`, `corr_length_val`, etc.) are never displayed in the GUI. |
| **BUG-10** | Visualization | **Medium** | [`src/lattices.jl:196-207, 279-290, 330-340`](file:///Users/raven/Projects/Criticality/src/lattices.jl#L196-L207) | Non-square lattices (`Honeycomb`, `Kagome`, `Triangular`) are projected into distorted rectangular `heatmap!` grids, and `Cubic` only shows a single fixed 2D slice. |

---

## Detailed Bug Reports & Mitigations

### BUG-01: Broken Second-Moment Correlation Length $\xi_{2\text{nd}}$ & Spatial Correlation $G(r)$

- **Files & Lines:** [`src/analysis.jl:74-187`](file:///Users/raven/Projects/Criticality/src/analysis.jl#L74-L187)
- **Current Code:**
  ```julia
  # In spatial_correlation(lat):
  r_max = L ÷ 2
  G = zeros(r_max + 1)
  m_avg = mean(Float64.(mat))
  for r in 0:r_max
      corr = 0.0; count = 0
      for i in 1:L, j in 1:L
          j2 = mod1(j + r, L)
          corr += mat[i, j] * mat[i, j2]
          count += 1
      end
      G[r+1] = corr / count - m_avg^2
  end

  # In correlation_length(lat):
  G_tilde_0 = sum(G)
  q_min = 2π / L
  G_tilde_q = 0.0
  for r in 0:r_max
      G_tilde_q += G[r+1] * cos(q_min * r)
  end
  if G_tilde_q > 0 && G_tilde_0 / G_tilde_q > 1
      ratio = G_tilde_0 / G_tilde_q - 1.0
      ξ = sqrt(ratio) / (2.0 * sin(π / L))
      return ξ
  end
  ```

#### Mathematical Root-Cause Analysis
There are **three independent mathematical errors** compounding here:

1. **Missing Multiplicity Weights in Half-Domain Fourier Sum:**
   On a periodic ring of even length $L$, the correlation function satisfies periodic reflection symmetry $G(L - r) = G(r)$ for $r \in \{1, \dots, L/2 - 1\}$.
   The true discrete Fourier transform over the full periodic domain $r \in \{0, 1, \dots, L-1\}$ is:
   $$\tilde{G}(q) = \sum_{r=0}^{L-1} G(r) e^{-i q r} = G(0) + 2 \sum_{r=1}^{L/2 - 1} G(r) \cos(q r) + G(L/2) \cos(q L / 2)$$
   By writing `G_tilde_0 = sum(G)` and summing `G[r+1] * cos(q_min * r)` over `r in 0:r_max` with weight $1$ everywhere, the endpoints $r = 0$ and $r = L/2$ are weighted **twice as heavily** as interior distances $1 \le r < L/2$.
   *Sanity Check:* Suppose $G(r) = \delta_{r,0}$ (infinite temperature $T \to \infty$, completely uncorrelated spins where $\xi = 0$).
   - True $\tilde{G}(0) = G(0) = 1$, and true $\tilde{G}(q_{\min}) = G(0) = 1$, giving $\xi = 0$.
   - Suppose instead $G(r)$ has weak positive correlations up to $r = L/2$. Over-weighting $r=0$ in $\tilde{G}(q_{\min})$ artificially inflates $\tilde{G}(q_{\min})$ relative to $\tilde{G}(0)$, systematically underestimating $\xi$.

2. **Exact Zero-Mode Cancellation from Single-Snapshot $\bar{s}^2$ Subtraction:**
   For a single configuration $s$, let $M = \sum_{\mathbf{r}} s_{\mathbf{r}}$ and $\bar{s} = M / N$. If we define the full 2D connected correlation on a single snapshot as $G_{\text{snap}}(\mathbf{r}) = \frac{1}{N} \sum_{\mathbf{x}} s_{\mathbf{x}} s_{\mathbf{x}+\mathbf{r}} - \bar{s}^2$, then its zero-momentum Fourier mode is identically zero:
   $$\tilde{G}_{\text{snap}}(\mathbf{0}) = \sum_{\mathbf{r}} G_{\text{snap}}(\mathbf{r}) = \frac{1}{N} \left(\sum_{\mathbf{x}} s_{\mathbf{x}}\right)^2 - N \bar{s}^2 = N \bar{s}^2 - N \bar{s}^2 \equiv 0$$
   In `spatial_correlation`, because `corr` only correlates along a single row `i` (`mat[i, j] * mat[i, j2]`) while subtracting the global 2D mean squared `m_avg^2`, summing over $r \in 0 \dots L-1$ yields:
   $$\tilde{G}_{\text{row}}(0) = L \left( \frac{1}{L} \sum_{i=1}^L \bar{s}_{\text{row } i}^2 - \bar{s}_{\text{global}}^2 \right) = L \, \text{Var}_i(\bar{s}_{\text{row } i})$$
   which measures only the variance between row magnetizations rather than the magnetic susceptibility $\chi / \beta = N \langle m^2 \rangle$!

3. **Single-Snapshot Noise vs. Ensemble Averaging:**
   Correlation functions $G(\mathbf{r})$ and structure factors $S(\mathbf{q})$ are **ensemble averages** $\langle s_{\mathbf{0}} s_{\mathbf{r}} \rangle$. Computing them on a single instantaneous Monte Carlo configuration yields $\mathcal{O}(1)$ relative fluctuations at every distance $r$.

#### How to Mitigate in v2
1. **Use the Ensemble-Averaged Structure Factor $S(\mathbf{q})$:**
   During measurement sweeps, accumulate the spin Fourier modes along the principal lattice reciprocal vectors $\mathbf{q}_1 = (2\pi/L, 0)$ (and $(0, 2\pi/L)$):
   $$m(\mathbf{q}) = \frac{1}{N} \sum_{\mathbf{r}} s_{\mathbf{r}} e^{-i \mathbf{q} \cdot \mathbf{r}}$$
   Accumulate the ensemble averages $\mathcal{S}(\mathbf{0}) = N \langle m^2 \rangle$ (unsubtracted in the symmetric phase $T \ge T_c$, or connected $N(\langle m^2 \rangle - \langle |m| \rangle^2)$ when tracking above/below $T_c$) and $\mathcal{S}(\mathbf{q}_{\min}) = N \langle |m(\mathbf{q}_{\min})|^2 \rangle$.
   Then the second-moment correlation length is:
   $$\xi_{2\text{nd}} = \frac{1}{2 \sin(\pi / L)} \sqrt{\frac{\mathcal{S}(\mathbf{0})}{\mathcal{S}(\mathbf{q}_{\min})} - 1}$$
2. **Fix 1D/2D `spatial_correlation` via FFT (Wiener-Khinchin on PBC):**
   Average $G(r)$ along **all** symmetry-equivalent axes (e.g., both rows and columns on a Square lattice; all 3 axes on a Cubic lattice), and when computing Fourier sums from $G(r)$ on $r \in 0 \dots \lfloor L/2 \rfloor$, apply exact periodic multiplicity weights:
   ```julia
   w(r, L) = (r == 0 || (iseven(L) && r == L ÷ 2)) ? 1.0 : 2.0
   ```

---

### BUG-02: Wolff Cluster Algorithm Violates Detailed Balance for $h \neq 0$ and Breaks for $J < 0$

- **Files & Lines:** [`src/montecarlo.jl:48-82`](file:///Users/raven/Projects/Criticality/src/montecarlo.jl#L48-L82)
- **Current Code:**
  ```julia
  function wolff_step!(lat::AbstractLattice, model::IsingModel, β::Float64)
      N = nsites(lat)
      s = spins(lat)
      P_add = 1.0 - exp(-2.0 * β * model.J)   # bond activation probability
      ...
  ```

#### Mathematical Root-Cause Analysis
1. **External Magnetic Field ($h \neq 0$):**
   In the Fortuin-Kasteleyn / Wolff derivation, the ratio of internal bond weights before and after flipping a cluster $C$ cancels against the boundary bond rejection probabilities $(1 - P_{\text{add}})^{|\partial C^+|}$ **only for the pair-interaction part** $-J \sum_{\langle i,j \rangle} s_i s_j$.
   When $h \neq 0$, flipping all spins in $C$ from $s_C$ to $-s_C$ changes the external field energy by:
   $$\Delta E_h = -h \sum_{i \in C} (-s_C) - \left(-h \sum_{i \in C} s_C\right) = 2 h s_C |C|$$
   Therefore, to satisfy detailed balance $\frac{W(s \to s')}{W(s' \to s)} = e^{-\beta \Delta E}$, the cluster flip **cannot** be accepted with probability $1$; it must either:
   - Be accepted with Metropolis acceptance probability $A(C) = \min\left(1, e^{-2 \beta h s_C |C|}\right)$, **or**
   - Include a "ghost spin" $s_0 = \text{sign}(h)$ connected to every site $i$ with bond activation probability $P_{\text{ghost}} = 1 - e^{-2\beta |h|}$ (Coniglio-Klein construction).

2. **Antiferromagnetic Coupling ($J < 0$):**
   When $J < 0$, $-2\beta J > 0 \implies e^{-2\beta J} > 1 \implies P_{\text{add}} = 1 - e^{-2\beta J} < 0$.
   Because `rand() < P_add` is never satisfied when $P_{\text{add}} \le 0$, the BFS loop terminates immediately with `cluster_size == 1` (only `seed`), and then flips `s[seed] = -s[seed]` with probability $1$!
   In [`wolff_sweep!`](file:///Users/raven/Projects/Criticality/src/montecarlo.jl#L87-L94), `while flipped < N` then executes $N$ unconditional single-spin flips, completely ignoring $\beta$ and $J$, and sampling the $T = \infty$ uniform distribution!

#### How to Mitigate in v2
1. **Guard or Generalize for $J < 0$:**
   - On **bipartite** lattices (Square, Honeycomb, Cubic with even $L$) at $h=0$, antiferromagnetic $J < 0$ Wolff can grow clusters across *anti-aligned* neighbors ($s_j == -s_i$) with $P_{\text{add}} = 1 - e^{-2\beta |J|}$.
   - On **frustrated non-bipartite** lattices (Triangular, Kagome) with $J < 0$, standard Wolff clusters percolate above $T_c$ and freeze; automatically fall back to Metropolis + Parallel Tempering (or Kandel-Ben-Av-Domany plaquette cluster updates) and display a clear badge in the UI.
2. **Enforce Detailed Balance for $h \neq 0$:**
   Multiply the cluster flip by the exact Zeeman Metropolis acceptance factor $\min(1, \exp(-2 \beta h s_C |C|))$, or implement the ghost-spin Swendsen-Wang/Wolff extension.

---

### BUG-03: $\mathcal{O}(N^2)$ High-Temperature Bottleneck & Heap Allocations in `wolff_step!`

- **Files & Lines:** [`src/montecarlo.jl:58-82`](file:///Users/raven/Projects/Criticality/src/montecarlo.jl#L58-L82)
- **Current Code:**
  ```julia
  cluster = falses(N)
  stack = Int[seed]
  cluster[seed] = true
  ...
  # Flip all spins in the cluster
  @inbounds for i in 1:N
      if cluster[i]
          s[i] = -s[i]
      end
  end
  ```

#### Mathematical & Algorithmic Root-Cause Analysis
Let $|C|$ be the number of spins in a cluster.
- A proper Wolff cluster step should perform work strictly proportional to the cluster size: $\mathcal{O}(z |C|)$.
- Then [`wolff_sweep!`](file:///Users/raven/Projects/Criticality/src/montecarlo.jl#L87-L94), which runs `wolff_step!` until $\sum |C| \ge N$, performs total work $\sum \mathcal{O}(z |C|) = \mathcal{O}(z N)$ per sweep at **all** temperatures.
- However, the current implementation allocates `cluster = falses(N)` ($\mathcal{O}(N)$ zeroing + heap allocation) and loops `for i in 1:N` ($\mathcal{O}(N)$ scan) on **every single call** to `wolff_step!`.
- In the paramagnetic phase ($T > T_c$), $\langle |C| \rangle = \mathcal{O}(1)$, so `wolff_sweep!` calls `wolff_step!` $\sim N$ times. Total work per sweep becomes $N \times \mathcal{O}(N) = \mathcal{O}(N^2)$! For a $32^3$ cubic lattice ($N = 32,768$), that is $\sim 10^9$ operations per sweep instead of $\sim 2 \times 10^5$!

#### How to Mitigate in v2
Flip each spin **immediately** upon adding it to the BFS stack! Because a flipped spin now has `s[j] == -cluster_spin`, the condition `s[j] == cluster_spin` is automatically `false` for all already-visited sites in the cluster—completely eliminating the `cluster = falses(N)` bit-array and the $\mathcal{O}(N)$ post-scan!
```julia
function wolff_step!(lat::AbstractLattice, model::IsingModel, β::Float64,
                     stack::Vector{Int}= Int[])
    model.J <= 0.0 && return _metropolis_fallback!(lat, model, β)
    N = nsites(lat)
    s = spins(lat)
    P_add = 1.0 - exp(-2.0 * β * model.J)

    seed = rand(1:N)
    @inbounds cluster_spin = s[seed]
    @inbounds s[seed] = -cluster_spin   # Flip immediately! Acts as visited marker

    empty!(stack)
    push!(stack, seed)
    cluster_size = 0

    while !isempty(stack)
        site = pop!(stack)
        cluster_size += 1
        @inbounds for j in neighbors(lat, site)
            if s[j] == cluster_spin && rand() < P_add
                s[j] = -cluster_spin    # Flip on discovery!
                push!(stack, j)
            end
        end
    end
    return cluster_size
end
```
*(If $h \neq 0$ and the cluster flip is rejected by the Zeeman factor, we simply iterate over the recorded cluster indices in `cluster_nodes` to flip them back in $\mathcal{O}(|C|)$ time).*

---

### BUG-04: Nearest-Neighbor Grid Snapping in Finite-Size Scaling (`finite_size_scaling`)

- **Files & Lines:** [`src/analysis.jl:200-289`](file:///Users/raven/Projects/Criticality/src/analysis.jl#L200-L289)
- **Current Code:**
  ```julia
  # In _find_binder_crossing:
  j = argmin(abs.(r2.T .- T))
  T_next = r1.T[i+1]
  j_next = argmin(abs.(r2.T .- T_next))
  diff_now = r1.U4[i] - r2.U4[j]
  diff_next = r1.U4[i+1] - r2.U4[j_next]

  # In finite_size_scaling:
  idx = argmin(abs.(r.T .- Tc))
  m_tc = r.absM[idx]
  ```

#### Mathematical Root-Cause Analysis
Near $T_c$, observables vary rapidly with slope $\frac{\partial U_4}{\partial T} \propto L^{1/\nu}$, $\frac{\partial |m|}{\partial T} \propto L^{(1-\beta)/\nu}$, and $\frac{\partial \chi}{\partial T} \propto L^{(\gamma+1)/\nu}$.
Evaluating `r.absM[idx]` and `r.chi[idx]` at the nearest grid point $T_{\text{idx}}$ rather than interpolating at the continuous crossing temperature $T_c$ introduces an error of order:
$$\delta (\ln |m|) \approx \frac{\delta T}{T_c} L^{1/\nu}$$
Because $L^{1/\nu}$ grows with system size $L$, a fixed temperature grid spacing $\Delta T$ causes **systematic bias in the log-log slope** (`_linear_slope(logL, logM)`) that worsens as $L$ increases!

#### How to Mitigate in v2
1. **Piecewise-Linear / Cubic Spline Interpolation:** Interpolate $U_4(T)$, $\ln |m(T)|$, and $\ln \chi(T)$ continuously at $T_c$ before performing log-log linear regression.
2. **Multi-Histogram / Ferrenberg-Swendsen Reweighting:** Store energy/magnetization histograms $(E, M)$ near $T_c$ so any observable $\langle \mathcal{O} \rangle_T$ can be evaluated continuously at arbitrary $T$ with analytical derivatives $\frac{\partial U_4}{\partial T} = \beta^2 (\langle U_4 E \rangle - \langle U_4 \rangle \langle E \rangle)$ to directly extract $\nu$!

---

### BUG-05: Biased Autocorrelation Normalization & Arbitrary Cutoff in $\tau_{\text{int}}$

- **Files & Lines:** [`src/analysis.jl:15-61`](file:///Users/raven/Projects/Criticality/src/analysis.jl#L15-L61)
- **Current Code:**
  ```julia
  for t in 0:max_lag
      C[t+1] = acf_raw[t+1] / (var_x * N)
  end
  ```

#### Mathematical Root-Cause Analysis
1. In the padded non-circular FFT cross-correlation of a length-$N$ series, the sum at lag $t$ contains $(N - t)$ overlapping products:
   $$\text{acf\_raw}[t+1] = \sum_{k=1}^{N-t} (x_k - \bar{x})(x_{k+t} - \bar{x})$$
   Dividing by `var_x * N` instead of `var_x * (N - t)` multiplies the true autocorrelation by $(1 - t/N)$.
2. In `integrated_autocorrelation_time`, cutting off at `C[t] < 0.05` biases $\tau_{\text{int}}$ downward when $C(t)$ has a long critical tail, or upward when $N$ is small and noisy.

#### How to Mitigate in v2
1. Normalize lag $t$ by `var_x * (N - t)`.
2. Implement the **Madras-Sokal automatic windowing algorithm**: accumulate $\tau_{\text{int}}(W) = \frac{1}{2} + \sum_{t=1}^{W} C(t)$ and stop at the smallest window $W$ satisfying $W \ge c \, \tau_{\text{int}}(W)$ (typically $c = 5$ or $6$).

---

### BUG-06: Duplicate Neighbor Bonds Under Periodic Boundary Conditions at $L \le 2$

- **Files & Lines:** [`src/lattices.jl:58-328`](file:///Users/raven/Projects/Criticality/src/lattices.jl#L58-L328)
- **Root Cause:** For `L = 2` with `Periodic` boundaries, `wrap(i - 1, 2) == wrap(i + 1, 2)`. Both `up` and `down` push the **same** neighbor index into `nbs`.
- **Mitigation:** Enforce $L \ge 3$ for `Periodic` boundary conditions (or deduplicate / explicitly document double-bond torus conventions).

---

### BUG-07: Inner-Loop Performance Bottlenecks (`Vector{Vector{Int}}`, `exp()`, Full Energy Recalculation)

- **Files & Lines:** [`src/lattices.jl:48-300`](file:///Users/raven/Projects/Criticality/src/lattices.jl#L48-L300), [`src/montecarlo.jl:18-24, 155`](file:///Users/raven/Projects/Criticality/src/montecarlo.jl#L18-L24)
- **Root Cause:**
  1. `neighbors_list::Vector{Vector{Int}}` causes pointer chasing on every site visit.
  2. `metropolis_sweep!` calls `exp(-β * dE)` $N$ times per sweep instead of using a precomputed stack tuple for $h = 0$.
  3. `run_temperature_sweep` calls `energy(model, lat)` ($\mathcal{O}(zN)$) and `magnetization(lat)` ($\mathcal{O}(N)$) on every measurement instead of tracking running $E$ and $M$ via $\Delta E$ and $\Delta M = -2 s_i$.
- **Mitigation:** Store neighbors in a flat `Matrix{Int32}` of dimensions `(z_max, N)` (with `0` sentinel for missing open-boundary neighbors), precompute Boltzmann tables when $h=0$, and maintain running energy/magnetization state.

---

### BUG-08: Live GUI Controls (`J`, `h`, `algo`) Disconnected from Running Loop

- **Files & Lines:** [`src/gui.jl:113-173`](file:///Users/raven/Projects/Criticality/src/gui.jl#L113-L173)
- **Root Cause:** Inside `on(start_btn.value)`, lines 138–139 read `mod = current_model[]` and `algo = algo_type[] == "Wolff" ? :wolff : :metropolis` **outside** the `while running[]` loop! Only `temperature[]` is read inside the loop (`β = 1.0 / temperature[]`). Moving the $J$, $h$, or Algorithm controls while the simulation is running has zero effect on the physics!
- **Mitigation:** Read `current_model[]` and `algo_type[]` inside the `while running[]` loop on every sweep.

---

### BUG-09 & BUG-10: Unwired GUI Observables & Distorted Lattice Visualizations

- **Files & Lines:** [`src/gui.jl:37-56, 74-88, 240-241, 263-279`](file:///Users/raven/Projects/Criticality/src/gui.jl#L37-L56)
- **Root Cause:**
  1. `sweep_E`, `sweep_absM`, `sweep_U4`, `autocorr_data`, `corr_func_data`, `tau_int_val`, `corr_length_val`, `T_start`, and `T_end` are computed in the background but never rendered in the DOM or Makie `Figure`.
  2. `HoneycombLattice`, `KagomeLattice`, and `TriangularLattice` are plotted as rectangular pixel `heatmap!` matrices (`2L×L`, `3L×L`, `L×L`), destroying the true hexagonal/kagome/triangular bond geometry and visual domain structure. `CubicLattice` only renders a single static slice at $k = L \div 2$.
- **Mitigation:** Render true 2D vertex/polygon coordinates $(x_i, y_i)$ with bond segments for non-square lattices, 3D instanced voxel/point-cloud rendering for `CubicLattice`, and full multi-panel telemetry for all critical observables.
