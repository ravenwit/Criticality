# Developer Continuation, Testing & Extension Handbook

> **Navigation:** [Documentation Hub](../README.md) · [Interactive Dashboard](../index.html) · **Previous:** [Complete API Reference](../api/reference.md)

This handbook is designed so **you (or any external contributor) can pick up Criticality v2 months later with zero ramp-up friction**. It maps every directory and file, documents the verification suite, provides step-by-step extension cookbooks, and lists known technical caveats plus next-phase roadmap items.

---

## 1. Annotated Repository Map ("Where Everything Lives")

```text
Criticality/
├── Project.toml                     # Julia package metadata & compat (Julia >= 1.9)
├── README.md                        # Root public landing page linking into docs/
├── TECHNICAL_MANUAL_v2.md           # Single-file legacy/condensed technical summary
├── ARCHITECTURE_v2.md               # Historical v2 architectural decision log
├── REPORT_v1.md                     # Original v1 baseline audit
├── BUG_REPORT_v1.md                 # Root-cause derivations for v1 BUG-01..BUG-10
│
├── .github/workflows/
│   └── deploy-web.yml               # GitHub Actions CI/CD -> GitHub Pages (web/dist)
│
├── docs/                            # Qiskit/NumPy-grade documentation hub (YOU ARE HERE)
│   ├── README.md                    # GitHub-native Contextual Documentation Dashboard
│   ├── index.html                   # Interactive Smart & Contextual HTML Dashboard
│   ├── user-guide/                  # quickstart.md, web-laboratory.md, julia-tutorials.md
│   ├── theory/                      # statistical-mechanics.md, algorithms-and-estimators.md
│   ├── architecture/                # engineering-and-optimization.md, web-worker-and-ui.md
│   ├── api/                         # reference.md (Complete Julia + TypeScript API)
│   └── contributing/                # developer-handbook.md (this file)
│
├── src/                             # Tier 1: Julia Research Engine (IsingPhaseSim.jl)
│   ├── IsingPhaseSim.jl             # Module entrypoint, exports, lazy WGLMakie loader
│   ├── lattices.jl                  # Flat Matrix{Int32}, chromatic coloring, exact coords
│   ├── ising.jl                     # Hamiltonian, bond_energy_sum, local/delta energy, SIMD M
│   ├── montecarlo.jl                # MCWorkspace + 7 MCMC algorithms + Union-Find + Sweeps
│   ├── observables.jl               # ObservableSet, Cv/χ/U4, Jackknife, F(m), SweepResult
│   ├── analysis.jl                  # Pure-Julia arbitrary-L FFT, S(q), G(r), ξ, τ_int, RG, FSS
│   └── gui.jl                       # Optional WGLMakie interactive GUI
│
├── test/                            # Automated Julia Verification Suite (4,806 assertions)
│   ├── runtests.jl                  # Master test runner
│   ├── test_lattices.jl             # 4,751 topology, symmetry, coloring & unit-bond tests
│   ├── test_observables.jl          # 19 exact small-system observable & Jackknife tests
│   └── test_analysis_and_mc.jl      # 36 exact 2×2 Z(β,h), FFT, ξ, τ_int, RG, WL & FSS tests
│
├── scripts/
│   └── generate_web_presets.jl      # Multi-threaded CLI exporting web presets.json
│
└── web/                             # Tier 2: Standalone Browser Laboratory (GitHub Pages)
    ├── package.json                 # React 18, Lucide icons, Vite 6, TypeScript 5.6
    ├── vite.config.ts               # Relative base './', ES module workers, es2022 target
    ├── public/data/presets/
    │   └── presets.json             # Pre-computed Julia Swendsen-Wang curves (4 lattices × 4 L)
    └── src/
        ├── App.tsx                  # 4-layer viewport layout (Canvas, HUD, Windows, Dock)
        ├── store/simulationStore.tsx# Worker bridge, single-RAF ACK guard, window manager
        ├── engine/
        │   ├── types.ts             # Shared TS interfaces & EXACT_TC constants
        │   ├── prng.ts              # Deterministic Xoshiro128** + SplitMix32
        │   ├── lattices.ts          # Contiguous TypedArray lattice builder
        │   ├── algorithms.ts        # 7 MC kernels + Z₂ gauge stabilizer + Hoshen-Kopelman
        │   ├── fft.ts               # Hybrid Radix-2 FFT + cached-twiddle arbitrary-L DFT
        │   ├── analysis.ts          # Connected S(q)/G(r), EMA accumulator, ξ, τ_int, RG, FSS
        │   ├── simulation.worker.ts # 60 FPS primary worker (single-timer ACK pacing)
        │   └── sweep.worker.ts      # Background multi-L FSS sweep worker
        └── components/
            ├── LatticeCanvas.tsx    # HiDPI canvas, pan/zoom/touch, 4 color modes, bond layer
            ├── FloatingWindow.tsx   # Pointer-Event draggable/resizable glass container
            ├── TopBarAndDock.tsx    # Telemetry HUD bar & bottom window launcher dock
            ├── ScientificPlot.tsx   # Dependency-free HiDPI SVG scientific chart
            └── windows/             # Controls, Thermodynamics, Correlations, FSS, RG, FreeEnergy
```

---

## 2. Verification & Quality Gates

Before committing or merging any physics or UI change, always run **both** verification gates:

### Gate 1 — Julia Unit & Statistical Verification Suite
```bash
julia --project=. test/runtests.jl
```
What this proves mathematically:
1. **Topology & Geometry (`test_lattices.jl`, 4,751 tests):** Coordination degrees, reciprocal edge symmetry ($j \in \partial i \iff i \in \partial j$), $L = 2$ periodic deduplication (zero duplicate bonds), valid chromatic vertex coloring ($\forall \langle i,j\rangle, c_i \neq c_j$), and unit Euclidean bond lengths ($\lVert\mathbf{r}_i - \mathbf{r}_j\rVert_2 = 1.000000 \pm 10^{-10}$).
2. **Observables & Error Bars (`test_observables.jl`, 19 tests):** Exact $2 \times 2$ energy/magnetization, canonical fluctuation formulas, Delete-1 Jackknife scaling, and Landau $\Delta(\beta F) = -\ln(P(m_2)/P(m_1))$.
3. **Exact Partition Function & Spectral Identities (`test_analysis_and_mc.jl`, 36 tests):**
   - Exact enumeration of all $2^4 = 16$ microstates on a $2 \times 2$ periodic Square lattice at $(T = 2.5, J = 1.0, h = 0.4)$ ($\langle e \rangle = -0.597643$, $\langle m \rangle = 0.720263$), verified against `:metropolis`, `:glauber`, `:checkerboard`, `:wolff`, and `:swendsen_wang`.
   - Parseval's theorem and Wiener-Khinchin identity between `structure_factor_2d` and `spatial_correlation`.
   - Analytical synthetic AR(1) autocorrelation decay and Madras-Sokal $\tau_{\text{int}}$.
   - Wang-Landau $\ln g(E) = \ln g(-E)$ bipartite symmetry and canonical reweighting accuracy.

### Gate 2 — TypeScript Strict Check & Vite Production Bundle
```bash
cd web
npm run build
```
Verifies zero TypeScript errors (`tsc -b`), clean ES worker bundling (`simulation.worker` and `sweep.worker`), and valid static output in `web/dist/`.

---

## 3. Step-by-Step Extension Cookbooks

### Cookbook A: Adding a New 2D Lattice Geometry (e.g., Shastry-Sutherland or Union-Jack)
1. **Julia ([`src/lattices.jl`](../../src/lattices.jl)):**
   - Define `struct MyLattice <: AbstractLattice` with the standard 11 fields (`L, spins, neighbors_table, degrees, sublattice_lists, coords_x, coords_y, cell_i, cell_j, basis_id, bc`).
   - Implement `coordination`, `is_bipartite`, `critical_temperature`, `lattice_name`, `spin_matrix`, and register in `create_lattice` and `LATTICE_NAMES`.
   - Add unit-bond and chromatic-coloring checks in [`test/test_lattices.jl`](../../test/test_lattices.jl).
2. **TypeScript ([`web/src/engine/types.ts`](../../web/src/engine/types.ts) & [`lattices.ts`](../../web/src/engine/lattices.ts)):**
   - Append `'MyLattice'` to `LatticeType` and its exact $T_c$ to `EXACT_TC`.
   - Add a `if (type === 'MyLattice')` branch in `buildLatticeTopology(type, L, bc)` returning flat `neighborTable`, `degree`, `sublatticeOffsets/Sites`, `coordsX/Y` (unit bond length), and `bondSegments/bondPairs`.
   - Add `'MyLattice'` to `LATTICES` in [`ControlsWindow.tsx`](../../web/src/components/windows/ControlsWindow.tsx) and `presetDatasets` initializer in [`simulationStore.tsx`](../../web/src/store/simulationStore.tsx).
3. **Presets:** Add `"MyLattice"` to `lattices` in [`scripts/generate_web_presets.jl`](../../scripts/generate_web_presets.jl) and regenerate `presets.json`.

### Cookbook B: Adding a New Monte Carlo Kernel (e.g., Kawasaki Spin-Exchange Dynamics)
1. **Julia ([`src/montecarlo.jl`](../../src/montecarlo.jl)):**
   - Implement `kawasaki_sweep!(lat::AbstractLattice, model::IsingModel, β::Float64)` preserving total magnetization $\sum_i s_i = \text{const}$ by proposing nearest-neighbor opposite-spin swaps $(s_i, s_j) \to (s_j, s_i)$.
   - Register `elseif algo == :kawasaki` in `mc_sweep!` and export `kawasaki_sweep!` in [`src/IsingPhaseSim.jl`](../../src/IsingPhaseSim.jl).
2. **TypeScript ([`web/src/engine/`](../../web/src/engine/)):**
   - Add `'Kawasaki'` to `AlgorithmType` in [`types.ts`](../../web/src/engine/types.ts).
   - Implement `kawasakiSweep(buf, J, h, beta, prng)` in [`algorithms.ts`](../../web/src/engine/algorithms.ts).
   - Add `case 'Kawasaki':` to `executeOneSweep()` in [`simulation.worker.ts`](../../web/src/engine/simulation.worker.ts).
   - Add its button entry to `ALGORITHMS` in [`ControlsWindow.tsx`](../../web/src/components/windows/ControlsWindow.tsx).

### Cookbook C: Adding a New Floating Analytical Window
1. Add a new key (e.g., `'susceptibilityMap'`) to `WindowId` and `buildInitialWindows()` in [`web/src/store/simulationStore.tsx`](../../web/src/store/simulationStore.tsx).
2. Create `web/src/components/windows/MyWindow.tsx` wrapping its content inside `<FloatingWindow id="susceptibilityMap" subtitle="...">`.
3. Mount `<MyWindow />` in [`web/src/App.tsx`](../../web/src/App.tsx) and add a dock launcher button in `dockItems` inside [`web/src/components/TopBarAndDock.tsx`](../../web/src/components/TopBarAndDock.tsx).

---

## 4. Known Subtle Caveats & Active Design Invariants

Keep these four non-obvious invariants in mind when editing the codebase:

1. **Never bypass the single-timer / single-RAF `ACK_FRAME` guards:**
   Any code that calls `emitSnapshot()` in `simulation.worker.ts` must respect `cancelPendingTick()` and `tickTimer === null`—otherwise `FRAME_TICK` $\leftrightarrow$ `ACK_FRAME` ping-pong will multiply into dozens of concurrent loops.
2. **Do not revert `wolff_sweep!` to a `while visited < N` termination condition:**
   Conditional stopping based on the current step's cluster size induces a verifiable Markov stopping-time bias (favoring ordered states with larger $|C|$). Always fix the step count *before* the loop (fixed `n_steps` in Julia; prior-EMA `nSteps` in TypeScript).
3. **Preserve `z2GaugeSign` when adding new cluster updates in `web/src/engine/algorithms.ts`:**
   Because giant clusters ($|C| > 0.56 N$ at $h=0$) are flipped via their complement $V \setminus C$ to prevent 60 Hz monitor strobing, always toggle `buf.z2GaugeSign *= -1` so `simulation.worker.ts` records the true signed magnetization `magPerSpin = (magSum / N) * engine.z2GaugeSign`.
4. **Julia `compute_sweep_results` $\xi$ at $T \ll T_c$:**
   In [`src/observables.jl`](../../src/observables.jl#L205-L210), `compute_sweep_results` currently computes `S0 = N * raw.M2[i]` (unsubtracted Bragg intensity) rather than `N * (raw.M2[i] - raw.absM[i]^2)`. In the Web Lab's real-time [`computeStructureAndCorrelations`](../../web/src/engine/analysis.ts#L120-L157), this is already connected-subtracted + Ornstein-Zernike stabilized. Upgrading Julia's `compute_sweep_results` and regenerating `presets.json` is an ideal low-effort v2.1 polish item.

---

## 5. Future Roadmap Ideas (v2.1 / v3.0)

- **Continuous Spin Models ($O(2)$ XY & $O(3)$ Heisenberg):** Extend `spins` to angle `Float32Array` to visualize Kosterlitz-Thouless vortex-antivortex unbinding on the same 2D geometric canvas.
- **Disordered Systems (Edwards-Anderson Spin Glass & Random-Bond Ising):** Replace scalar `J` with a per-bond `Int8Array` ($J_{ij} = \pm 1$) to study spin-glass frustration and Parallel Tempering overlap distributions $P(q)$.
- **WebGPU / WebGL2 Instanced Shader Renderer:** Scale interactive lattices smoothly from $L = 96$ up to $L = 512$ ($N = 262{,}144$ spins) at 60 FPS using compute-shader checkerboard updates.
- **Zero-Copy `Transferable` ArrayBuffers:** Ping-pong double-buffered `ArrayBuffer` transfers between `simulation.worker.ts` and the main thread to reduce structured-clone overhead at very large $L$.

---

## 6. Release & GitHub Pages Deployment Checklist

1. Run `julia --project=. test/runtests.jl` $\to$ verify **4,806 / 4,806 pass**.
2. Run `cd web && npm run build` $\to$ verify **0 TypeScript / Vite errors**.
3. If preset physics changed, run `julia --project=. --threads=auto scripts/generate_web_presets.jl`.
4. Merge feature/docs branch into `main` and push to `origin`.
5. Confirm `.github/workflows/deploy-web.yml` turns green in GitHub Actions and verify the live GitHub Pages URL.
