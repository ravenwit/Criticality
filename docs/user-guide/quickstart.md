# Quickstart & Installation Guide

> **Navigation:** [Documentation Hub](../README.md) · [Interactive Dashboard](../index.html) · **Next:** [Web Laboratory Manual](./web-laboratory.md) · [Julia Tutorials](./julia-tutorials.md)

Welcome to **Criticality v2**—a dual-runtime computational statistical mechanics platform combining:
1. **`Criticality Web` (`web/`)**: A zero-server, 60 FPS TypeScript + React + Web Worker interactive phase-transition laboratory deployable directly to GitHub Pages.
2. **`IsingPhaseSim.jl` (`src/`)**: A zero-allocation, multi-threaded Julia computational physics package for large-scale sweeps, finite-size scaling (FSS), and reference dataset generation.

Choose the track below that matches your goal.

---

## Track A — Running the Interactive Web Laboratory (No Julia Required)

The browser laboratory runs 100% client-side using dedicated Web Workers (`simulation.worker.ts` and `sweep.worker.ts`) and loads pre-computed high-precision Julia reference curves from [`web/public/data/presets/presets.json`](../../web/public/data/presets/presets.json).

### Prerequisites
- **Node.js** `>= 20.x` and **npm** `>= 10.x`

### 1. Local Development Server
```bash
git clone https://github.com/ravenwit/Criticality.git
cd Criticality/web
npm install
npm run dev
```
Open `http://localhost:5173/` in any modern Chromium, Firefox, or Safari browser.

### 2. Multi-Device Local Network (LAN) Access (Tablets, Phones, Second Monitors)
To explore the interactive lab from another device on the same Wi-Fi/LAN (both mouse and touch Pointer Events are natively supported):

```bash
cd Criticality/web
npm run dev -- --host 0.0.0.0
```
Vite will print both a `Local:` URL and a `Network: http://<your-lan-ip>:5173/` URL. Open the `Network` URL from your tablet, laptop, or phone.

### 3. Production Static Build (GitHub Pages Compatible)
```bash
cd Criticality/web
npm run build
npm run preview
```
- `npm run build` runs strict TypeScript project type-checking (`tsc -b`) followed by `vite build`, emitting a self-contained static bundle into `web/dist/` using relative paths (`base: './'`).
- Pushing to `main` automatically deploys `web/dist/` via [`.github/workflows/deploy-web.yml`](../../.github/workflows/deploy-web.yml).

---

## Track B — Installing & Using the Julia Research Engine (`IsingPhaseSim.jl`)

### Prerequisites
- **Julia** `>= 1.9` (tested on Julia 1.9–1.11).
- Core simulation, FFT spectral analysis, Block-Spin RG, Wang-Landau, and Finite-Size Scaling use **pure Julia standard libraries only** (`Statistics`, `Random`, `LinearAlgebra`, `Markdown`) with zero external binary dependencies—giving instant startup.
- Optional native desktop/browser Julia plotting via `launch_gui()` lazily loads `WGLMakie` and `Observables` only when explicitly invoked.

### 1. Activate the Project Environment
```bash
cd Criticality
julia --project=. -e 'using Pkg; Pkg.instantiate()'
```

### 2. Run the Full Verification Test Suite (4,806 Assertions)
Verify exact lattice topology, chromatic partitions, unit-distance Euclidean embeddings, exact 16-state $2 \times 2$ partition-function agreement across all Monte Carlo kernels under $h \neq 0$, Parseval / Wiener-Khinchin spectral identities, and Jackknife / Wang-Landau correctness:

```bash
julia --project=. test/runtests.jl
```

Expected output summary:
- `test_lattices.jl`: **4,751 / 4,751 passed**
- `test_observables.jl`: **19 / 19 passed**
- `test_analysis_and_mc.jl`: **36 / 36 passed**

### 3. Minimal Julia REPL Session
```julia
using IsingPhaseSim

# Construct a 32×32 periodic Square lattice (N = 1024 spins)
lat = create_lattice("Square", 32; bc=Periodic)
Tc  = critical_temperature(lat)          # 2 / ln(1 + √2) ≈ 2.269185314
model = IsingModel(J=1.0, h=0.0)
ws  = MCWorkspace(nsites(lat), coordination(lat))

# Thermalize with zero-allocation Swendsen-Wang multi-cluster sweeps
for _ in 1:200
    mc_sweep!(lat, model, 1.0 / Tc, :swendsen_wang, ws)
end

# Measure intensive energy, magnetization, clusters, and correlation length
println("e = ", round(energy_per_spin(model, lat), digits=4))
println("|m| = ", round(abs_magnetization_per_spin(lat), digits=4))
println("ξ_2nd = ", round(correlation_length(lat), digits=3))
cl = identify_clusters(lat; β=1.0/Tc, J=1.0, fk_bonds=true)
println("Clusters = ", cl.n_clusters, ", max |C| = ", cl.max_cluster_size)
```

### 4. Regenerating Web Reference Presets (`presets.json`)
To recompute the multi-$L$ ($L \in \{8, 16, 24, 32\}$) Julia Swendsen-Wang reference curves bundled into the Web Laboratory across all four 2D geometries (`Square`, `Triangular`, `Honeycomb`, `Kagome`):

```bash
julia --project=. --threads=auto scripts/generate_web_presets.jl
```
This writes [`web/public/data/presets/presets.json`](../../web/public/data/presets/presets.json).

---

## Troubleshooting

| Symptom | Cause | Resolution |
| :--- | :--- | :--- |
| `presets.json` curves appear empty in the Web Lab | Opening `web/dist/index.html` directly via `file://` blocks `fetch('./data/presets/presets.json')` due to browser CORS policy. | Serve via `npm run dev`, `npm run preview`, `python3 -m http.server`, or GitHub Pages. |
| `WGLMakie` error when calling `launch_gui()` | `WGLMakie` is an optional dependency not pre-installed in minimal Julia environments. | Run `julia --project=. -e 'using Pkg; Pkg.add(["WGLMakie", "Observables"])'`, or use the standalone Web Lab (`web/`). |
| Slow temperature sweeps in Julia | Julia started with 1 thread by default. | Launch with `julia --project=. --threads=auto` so `run_temperature_sweep` parallelizes temperatures across CPU cores. |
| Web canvas zoomed or panned off-center | Manual zoom/pan offset during inspection. | **Double-click** anywhere on the canvas to snap back to centered `1.0×` zoom. |

---

## Related Documentation
- **Explore the UI:** [Web Laboratory User Manual](./web-laboratory.md)
- **Learn the Julia API:** [Julia Computational Physics Tutorials](./julia-tutorials.md)
- **Understand the Physics:** [Statistical Mechanics & Critical Phenomena](../theory/statistical-mechanics.md)
- **Dive into the Code:** [Developer Continuation Handbook](../contributing/developer-handbook.md)
