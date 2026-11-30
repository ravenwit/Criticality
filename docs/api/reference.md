# Complete Dual-Runtime API Reference (Julia & TypeScript)

> **Navigation:** [Documentation Hub](../README.md) · [Interactive Dashboard](../index.html) · **Previous:** [Web Worker & UI Architecture](../architecture/web-worker-and-ui.md) · **Next:** [Developer Continuation Handbook](../contributing/developer-handbook.md)

This reference documents every public type, constructor, function, parameter, return contract, and time complexity across both **Tier 1 (`IsingPhaseSim.jl` — `src/`)** and **Tier 2 (`Criticality Web` — `web/src/`)**.

---

## Part I — Julia Package API (`IsingPhaseSim.jl`)

All symbols listed below are exported from [`src/IsingPhaseSim.jl`](../../src/IsingPhaseSim.jl).

### 1. Lattice Types & Constructors ([`src/lattices.jl`](../../src/lattices.jl))

| Symbol | Signature / Definition | Description & Complexity |
| :--- | :--- | :--- |
| `BoundaryCondition` | `@enum BoundaryCondition Periodic Open` | Toroidal periodic (`Periodic`) vs. free-edge (`Open`) boundaries. |
| `AbstractLattice` | `abstract type AbstractLattice end` | Base type for all lattice topologies. |
| `SquareLattice` | `SquareLattice(L::Int; bc=Periodic)` | $N = L^2$, $z = 4$, $\chi_c = 2$. Build: $\mathcal{O}(L^2)$. |
| `TriangularLattice` | `TriangularLattice(L::Int; bc=Periodic)` | $N = L^2$, $z = 6$, $\chi_c = 3$. Unit-length $60^\circ$ basis. |
| `HoneycombLattice` | `HoneycombLattice(L::Int; bc=Periodic)` | $N = 2L^2$, $z = 3$, $\chi_c = 2$. Unit-length hexagonal basis. |
| `KagomeLattice` | `KagomeLattice(L::Int; bc=Periodic)` | $N = 3L^2$, $z = 4$, $\chi_c = 3$. Corner-sharing triangles. |
| `CubicLattice` | `CubicLattice(L::Int; bc=Periodic)` | $N = L^3$, $z = 6$, $\chi_c = 2$. 3D simple cubic lattice. |
| `create_lattice` | `create_lattice(name::String, L::Int; bc=Periodic)` | Factory accepting `"Square"`, `"Triangular"`, `"Honeycomb"`, `"Kagome"`, `"Cubic"`. |
| `LATTICE_NAMES` | `const LATTICE_NAMES` | Canonical list of supported lattice names. |

### 2. Lattice Interface ([`src/lattices.jl`](../../src/lattices.jl))

| Function | Signature | Return Type | Notes |
| :--- | :--- | :---: | :--- |
| `nsites` | `nsites(lat::AbstractLattice)` | `Int` | Total spin count $N$. |
| `spins` | `spins(lat::AbstractLattice)` | `Vector{Int8}` | Contiguous spin array $s_i \in \{-1, +1\}$. |
| `neighbors_table` | `neighbors_table(lat::AbstractLattice)` | `Matrix{Int32}` | Shape `(z_max, N)` column-major adjacency matrix. |
| `neighbors` | `neighbors(lat::AbstractLattice, i::Int)` | `SubArray{Int32, 1}` | Zero-allocation view `neighbors_table[1:d_i, i]`. |
| `degree` | `degree(lat::AbstractLattice, i::Int)` | `Int` | Exact neighbor count $d_i \le z_{\max}$ of site `i`. |
| `coordination` | `coordination(lat::AbstractLattice)` | `Int` | Maximum bulk coordination $z_{\max} \in \{3, 4, 6\}$. |
| `is_bipartite` | `is_bipartite(lat::AbstractLattice)` | `Bool` | `true` for Honeycomb, even-size/Open Square & Cubic; `false` for Triangular/Kagome. |
| `num_sublattices` | `num_sublattices(lat::AbstractLattice)` | `Int` | Chromatic number $\chi_c \in \{2, 3\}$. |
| `sublattice_sites` | `sublattice_sites(lat::AbstractLattice, c::Int)` | `Vector{Int32}` | Independent set of site indices with color $c \in 1:\chi_c$. |
| `site_position` | `site_position(lat::AbstractLattice, i::Int)` | `Tuple{Float64, Float64}` | Exact Euclidean coordinates $(x_i, y_i)$ with bond length $1.0$. |
| `unit_cell_coords` | `unit_cell_coords(lat::AbstractLattice, i::Int)` | `Tuple{Int, Int, Int}` | `(cell_i, cell_j, basis_id)` (1-based). |
| `critical_temperature` | `critical_temperature(lat::AbstractLattice)` | `Float64` | Exact analytical $T_c$ (or high-precision 3D Cubic $4.511523$) at $J=1, h=0$. |
| `boundary` | `boundary(lat::AbstractLattice)` | `BoundaryCondition` | `Periodic` or `Open`. |
| `lattice_name` | `lattice_name(lat::AbstractLattice)` | `String` | Geometry name string. |
| `spin_matrix` | `spin_matrix(lat::AbstractLattice)` | `Matrix{Int8}` | 2D spin matrix view/projection (middle slice for `CubicLattice`). |
| `randomize!` / `all_up!` / `all_down!` | `randomize!(lat)` etc. | `lat` | In-place spin initialization ($T=\infty$, $+1$, $-1$). |

### 3. Ising Hamiltonian & Local Observables ([`src/ising.jl`](../../src/ising.jl))

| Symbol | Signature | Return Type | Complexity |
| :--- | :--- | :---: | :---: |
| `IsingModel` | `IsingModel(; J=1.0, h=0.0)` | `IsingModel` | $\mathcal{O}(1)$ |
| `bond_energy_sum` | `bond_energy_sum(lat)` | `Int64` | $\mathcal{O}(zN)$ (each bond counted once via `j > i`) |
| `energy` | `energy(model, lat)` | `Float64` | $\mathcal{O}(zN)$: $-J \sum_{\langle ij\rangle} s_i s_j - h \sum_i s_i$ |
| `energy_per_spin` | `energy_per_spin(model, lat)` | `Float64` | $\mathcal{O}(zN)$: `energy(model, lat) / nsites(lat)` |
| `neighbor_spin_sum` | `neighbor_spin_sum(lat, i::Int)` | `Int` | $\mathcal{O}(z)$ inline flat-table sum |
| `local_energy` | `local_energy(model, lat, i::Int)` | `Float64` | $\mathcal{O}(z)$: $-s_i(J\sum_{j\in\partial i} s_j + h)$ |
| `delta_energy` | `delta_energy(model, lat, i::Int)` | `Float64` | $\mathcal{O}(z)$: $2 s_i(J\sum_{j\in\partial i} s_j + h)$ |
| `magnetization` | `magnetization(lat)` | `Int64` | $\mathcal{O}(N)$ SIMD sum $\sum_i s_i$ |
| `magnetization_per_spin` | `magnetization_per_spin(lat)` | `Float64` | $\mathcal{O}(N)$: $M / N$ |
| `abs_magnetization_per_spin` | `abs_magnetization_per_spin(lat)` | `Float64` | $\mathcal{O}(N)$: $\lvert M\rvert / N$ |

### 4. Monte Carlo Kernels, Clusters & Sweeps ([`src/montecarlo.jl`](../../src/montecarlo.jl))

| Symbol | Signature | Returns / Notes |
| :--- | :--- | :--- |
| `MCWorkspace` | `MCWorkspace(N::Int, z_max::Int=6)` | Reusable zero-allocation scratch workspace for all kernels. |
| `metropolis_sweep!` | `metropolis_sweep!(lat, model, β, ws=nothing)` | $N$ random single-spin Metropolis updates (LUT-accelerated when $h=0$). |
| `metropolis_step!` | `metropolis_step!(lat, model, β)` | Single random spin-flip attempt; returns `Bool` (accepted). |
| `glauber_sweep!` | `glauber_sweep!(lat, model, β)` | $N$ logistic Glauber updates $1/(1+e^{\beta\Delta E})$. |
| `checkerboard_sweep!` | `checkerboard_sweep!(lat, model, β)` | Chromatic Heat-Bath sweep across `1:num_sublattices(lat)`. |
| `wolff_step!` | `wolff_step!(lat, model, β, ws=nothing)` | $\mathcal{O}(z\lvert C\rvert)$ Wolff cluster flip with exact $h \neq 0$ Zeeman check and $J<0$ handling. Returns cluster size `Int`. |
| `wolff_sweep!` | `wolff_sweep!(lat, model, β, ws=nothing; n_steps=4)` | Fixed `n_steps` Markov cluster updates (zero stopping-time bias). |
| `swendsen_wang_sweep!` | `swendsen_wang_sweep!(lat, model, β, ws=nothing)` | Fortuin-Kasteleyn Union-Find multi-cluster update with exact conditional field Heat-Bath $P(s_r=+1)=1/(1+e^{-2\beta h \lvert C_r\rvert})$. |
| `identify_clusters` | `identify_clusters(lat; β=0.0, J=1.0, fk_bonds=false)` | Returns NamedTuple `(cluster_ids, cluster_sizes, n_clusters, max_cluster_size, spanning_cluster_id)`. |
| `parallel_tempering_step!` | `parallel_tempering_step!(replicas, model, betas; base_algo=:metropolis, parity=1)` | Sweeps each replica + attempts even/odd adjacent replica exchanges; returns accepted swap count. |
| `wang_landau_simulation` | `wang_landau_simulation(lat, model; max_sweeps=2000, flatness_criterion=0.80, min_ln_f=1e-5)` | Returns `(E_values, ln_g, reweight, ln_f_final)` where `reweight(T) -> (E, Cv, F)`. |
| `mc_sweep!` | `mc_sweep!(lat, model, β, algo::Symbol, ws=nothing)` | Dispatches `:metropolis`, `:glauber`, `:checkerboard`, `:wolff`, `:swendsen_wang`. |
| `run_temperature_sweep` | `run_temperature_sweep(lattice_name, L, model; bc=Periodic, algo=:metropolis, T_range=..., n_therm=2000, n_measure=2000, n_skip=2)` | Multi-threaded across `T_range`; returns raw NamedTuple `(T, E, E2, M, M2, M4, absM, Sq)`. |

### 5. Observables, Jackknife & Sweeps ([`src/observables.jl`](../../src/observables.jl))

| Symbol | Signature | Returns |
| :--- | :--- | :--- |
| `ObservableSet` | `ObservableSet(T::Float64, N::Int; capacity=1000)` | Pre-hinted time-series container for intensive moments. |
| `record!` / `nsamples` | `record!(obs, model, lat)` / `nsamples(obs)` | Appends $(e, m, \lvert m\rvert, e^2, m^2, m^4)$ / returns sample count. |
| `mean_energy` / `mean_magnetization` / `mean_abs_magnetization` | `mean_*(obs)` | `Float64` ensemble averages. |
| `specific_heat` | `specific_heat(obs)` | $\beta^2 N (\langle e^2\rangle - \langle e\rangle^2)$. |
| `susceptibility` | `susceptibility(obs)` | $\beta N (\langle m^2\rangle - \langle\lvert m\rvert\rangle^2)$. |
| `binder_cumulant` | `binder_cumulant(obs)` | $1 - \langle m^4\rangle / (3\langle m^2\rangle^2)$. |
| `jackknife_error` | `jackknife_error(estimator_fn, samples; n_blocks=20)` | Delete-1 block Jackknife standard error `Float64`. |
| `free_energy_landscape` | `free_energy_landscape(obs_or_vec; n_bins=41)` | `(m_centers, P_m, F_m)` with Laplace-smoothed $-\ln P(m)$. |
| `SweepResult` & `compute_sweep_results` | `compute_sweep_results(raw, L, lattice_name)` | `SweepResult(T, E, absM, Cv, chi, U4, xi, L, lattice_name)`. |

### 6. Critical Analysis, Spectral & RG ([`src/analysis.jl`](../../src/analysis.jl))

| Symbol | Signature | Returns / Notes |
| :--- | :--- | :--- |
| `autocorrelation` | `autocorrelation(x; max_lag=0)` | Unbiased `(M - t)`-normalized `Vector{Float64}` via padded 1D FFT. |
| `integrated_autocorrelation_time` | `integrated_autocorrelation_time(x; max_lag=0, c_window=5.0, threshold=0.0)` | Madras-Sokal windowed $\tau_{\text{int}}$ (`Float64`). |
| `structure_factor_2d` | `structure_factor_2d(lat)` | Centered $L \times L$ `Matrix{Float64}` $S(k_x, k_y)$ (exact for any $L$). |
| `spatial_correlation` | `spatial_correlation(lat; connected=false)` | Axial/isotropic $G(r)$ for $r \in 0:\lfloor L/2\rfloor$. |
| `correlation_length` | `correlation_length(lat)` | Periodic-weighted second-moment $\xi_{2\text{nd}}$ with $1/e$ fallback. |
| `block_spin_rg` | `block_spin_rg(lat; max_steps=3)` | `(levels::Vector{Matrix{Int8}}, nn_correlations::Vector{Float64})`. |
| `finite_size_scaling` | `finite_size_scaling(results::Vector{SweepResult})` | `(Tc, beta_nu, gamma_nu, binder_crossings)` via continuous linear interpolation. |
| `universal_data_collapse` | `universal_data_collapse(results; Tc, beta_nu=0.125, gamma_nu=1.75, nu=1.0)` | Vector of `(L, x, y_m, y_chi)` rescaled curves. |
| `launch_gui` | `launch_gui(; port=8080)` | Lazily loads `WGLMakie` + `Observables` and starts the optional Julia GUI. |

---

## Part II — TypeScript Web Engine & UI Store API (`web/src/`)

### 1. Core Types & Constants ([`web/src/engine/types.ts`](../../web/src/engine/types.ts))
- `LatticeType`: `'Square' | 'Triangular' | 'Honeycomb' | 'Kagome'`
- `BoundaryType`: `'Periodic' | 'Open'`
- `AlgorithmType`: `'Metropolis' | 'Glauber' | 'Checkerboard' | 'Wolff' | 'SwendsenWang' | 'ParallelTempering' | 'WangLandau'`
- `ColorMode`: `'spin' | 'cluster' | 'energy' | 'activity'`
- `EXACT_TC`: `Record<LatticeType, number>` holding analytical $T_c$ constants at $J=1, h=0$.
- Data interfaces: `LatticeTopology`, `SimulationParams`, `RGLevelData`, `WangLandauData`, `AnalysisSnapshot`, `FrameTickPayload`, `SweepCurvePoint`, `SweepDataset`.

### 2. Engine Modules (`web/src/engine/`)

| Module | Exported Functions / Classes |
| :--- | :--- |
| [`prng.ts`](../../web/src/engine/prng.ts) | `class PRNG(seed)` — `nextUint32()`, `nextFloat()`, `nextInt(maxExclusive)`. |
| [`lattices.ts`](../../web/src/engine/lattices.ts) | `buildLatticeTopology(type, L, bc): LatticeTopology`. |
| [`algorithms.ts`](../../web/src/engine/algorithms.ts) | `createEngineBuffers`, `computeMacroscopicState`, `decayFlipActivity`, `metropolisSweep`, `glauberSweep`, `checkerboardSweep`, `wolffStep`, `wolffSweep`, `swendsenWangSweep`, `parallelTemperingSweep`, `wangLandauSweep`, `identifyClusters`. |
| [`fft.ts`](../../web/src/engine/fft.ts) | `nextPow2(n)`, `isPow2(n)`, `fft1d(re, im, invert)`, `fft2d(re, im, L, invert)` (exact Radix-2 + cached-twiddle arbitrary-$L$ DFT). |
| [`analysis.ts`](../../web/src/engine/analysis.ts) | `extractUnitCellGrid`, `createSpectralAccumulator`, `computeStructureAndCorrelations`, `computeAutocorrelation`, `computeBlockSpinRG`, `computeFreeEnergyLandscape`, `interp1d`, `extractFSSEstimates`, `computeCollapseDispersion`. |

### 3. React Simulation Context Hook ([`web/src/store/simulationStore.tsx`](../../web/src/store/simulationStore.tsx))

Call `const sim = useSimulation()` inside any component wrapped by `<SimulationProvider>`:
- **Reactive State:** `params`, `running`, `colorMode`, `showBonds`, `fps`, `geometry`, `latestFrame`, `latestAnalysis`, `history`, `presetDatasets`, `liveSweepDatasets`, `useLiveSweepData`, `isSweeping`, `sweepProgress`, `windows`, `zenMode`.
- **Simulation Actions:** `updateParams(partial)`, `setRunning(bool)`, `stepOnce()`, `setSpinState('random' | 'up' | 'down')`, `snapToTc()`, `setColorMode(mode)`, `setShowBonds(bool)`, `startLiveSweep(sizes?)`, `abortLiveSweep()`, `setUseLiveSweepData(bool)`.
- **Window Manager Actions:** `toggleWindow(id)`, `focusWindow(id)`, `moveWindow(id, x, y)`, `resizeWindow(id, w, h)`, `minimizeWindow(id)`, `tileWindows()`, `setZenMode(bool)`.
