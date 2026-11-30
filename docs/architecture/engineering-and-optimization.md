# Systems Architecture, Data Layouts & Performance Engineering

> **Navigation:** [Documentation Hub](../README.md) · [Interactive Dashboard](../index.html) · **Previous:** [Algorithms & Estimators](../theory/algorithms-and-estimators.md) · **Next:** [Web Worker & UI Architecture](./web-worker-and-ui.md)

This document explains the **systems-level engineering and optimization decisions** behind **Criticality v2**. Every design choice is aimed at maximizing cache locality, eliminating garbage-collection pauses in inner Monte Carlo loops, and preserving 1-to-1 mathematical parity between Julia (`src/`) and TypeScript (`web/src/engine/`).

---

## 1. Dual-Runtime Structural Parity

Rather than maintaining two divergent codebases or relying on fragile server round-trips for browser interaction, Criticality v2 uses a **mirrored dual-engine architecture**:

```mermaid
flowchart TB
    subgraph Julia["Tier 1: Julia Research Engine (src/)"]
        JL_Lat["lattices.jl\nMatrix{Int32}(z_max, N)"]
        JL_MC["montecarlo.jl\nMCWorkspace + 7 Kernels"]
        JL_Obs["observables.jl\nObservableSet + Jackknife"]
        JL_An["analysis.jl\nFFT + S(q) + ξ_2nd + RG + FSS"]
    end

    subgraph Pipeline["Offline Static Preset Bridge"]
        Gen["scripts/generate_web_presets.jl\nThreads.@threads Swendsen-Wang"]
        JSON["web/public/data/presets/presets.json\n4 Lattices × 4 Sizes × 22 Temps"]
    end

    subgraph Web["Tier 2: Standalone Browser Lab (web/src/)"]
        TS_Lat["lattices.ts\nInt32Array(N * zMax)"]
        TS_MC["algorithms.ts\nSimEngineBuffers + 7 Kernels"]
        TS_An["fft.ts + analysis.ts\nExact Arbitrary-L DFT/FFT + EMA"]
        TS_UI["React 18 + 60 FPS Canvas\n6 Floating Glassmorphic Windows"]
    end

    JL_Lat --> JL_MC --> JL_Obs --> JL_An
    JL_An --> Gen --> JSON --> TS_UI
    TS_Lat --> TS_MC --> TS_An --> TS_UI
```

| Subsystem | Julia (`src/`) | TypeScript (`web/src/engine/`) | Parity Guarantee |
| :--- | :--- | :--- | :--- |
| **Topology & Geometry** | [`lattices.jl`](../../src/lattices.jl) | [`lattices.ts`](../../web/src/engine/lattices.ts) | Identical unit-length ($d = 1.0$) Euclidean bonds, chromatic partitions, and $L = 2$ bond deduplication. |
| **Hamiltonian** | [`ising.jl`](../../src/ising.jl) | [`algorithms.ts`](../../web/src/engine/algorithms.ts) | Identical bond counting (`j > i`) and incremental $\Delta E_i$. |
| **MCMC & Clusters** | [`montecarlo.jl`](../../src/montecarlo.jl) | [`algorithms.ts`](../../web/src/engine/algorithms.ts) | Identical 7 algorithms + path-compressed union-by-size Hoshen-Kopelman. |
| **Spectral & Critical Analysis** | [`analysis.jl`](../../src/analysis.jl) | [`fft.ts`](../../web/src/engine/fft.ts), [`analysis.ts`](../../web/src/engine/analysis.ts) | Identical exact arbitrary-$L$ 2D transforms, Madras-Sokal $\tau_{\text{int}}$, Block-Spin RG, and interpolated FSS. |

---

## 2. Memory Layouts & CPU Cache Locality

### 2.1 Flat Contiguous Neighbor Tables vs. Pointer-Chasing Arrays
In v1, each site stored an independent heap-allocated `Vector{Int}` of neighbors (`Vector{Vector{Int}}`). On a $64 \times 64$ lattice ($N = 4{,}096$), this scattered $4{,}096$ separate `Array` headers ($\sim 300\text{ KB}$) across the heap and incurred pointer-chase L1/L2 cache misses on every single spin-flip attempt.

In v2, all adjacency data is packed into a **single contiguous 32-bit integer array** aligned to each runtime's native memory stride:

| Property | Julia ([`src/lattices.jl`](../../src/lattices.jl)) | TypeScript ([`web/src/engine/lattices.ts`](../../web/src/engine/lattices.ts)) |
| :--- | :--- | :--- |
| **Native Storage Order** | **Column-major** (`Matrix{Int32}` of shape `(z_max, N)`) | **Row-major** (`Int32Array` of length `N * zMax`) |
| **Indexing Site `i`'s `k`-th Neighbor** | `nb_tab[k, i]` (unit stride in `k`!) | `neighborTable[i * zMax + k]` (unit stride in `k`!) |
| **Degree Vector** | `degrees::Vector{Int8}` (length `N`) | `degree: Uint8Array` (length `N`) |
| **Spin Vector** | `spins::Vector{Int8}` (1 byte/spin) | `spins: Int8Array` (1 byte/spin) |
| **Total Core Footprint ($L=64, z=4$)** | `4 KB` spins + `64 KB` neighbors + `4 KB` degrees = **`72 KB`** | **`72 KB`** |

Because `k = 1..d_i` (Julia) and `k = 0..degree[i]-1` (TypeScript) traverse **strictly contiguous bytes in memory**, all $z \in \{3, 4, 6\}$ neighbors of site `i` reside within a single **64-byte CPU cache line**!

### 2.2 Zero-Allocation Workspaces (`MCWorkspace` / `SimEngineBuffers`)
Monte Carlo sweeps execute millions of iterations per second; even a single per-sweep allocation triggers GC pauses in both Julia and V8/JavaScriptCore. Every scratch buffer is allocated **once** upon lattice creation:

| Buffer | Julia (`MCWorkspace`) | TypeScript (`SimEngineBuffers`) | Size | Role |
| :--- | :--- | :--- | :---: | :--- |
| DFS/BFS Stack | `bfs_stack::Vector{Int32}` | `bfsStack: Int32Array` | $N$ | Explicit non-recursive stack for Wolff cluster expansion. |
| Cluster Ledger | `cluster_nodes::Vector{Int32}` | `clusterBuffer: Int32Array` | $N$ | Tracks visited indices so $h \neq 0$ rejections revert in $\mathcal{O}(\lvert C\rvert)$. |
| Union-Find Parent | `uf_parent::Vector{Int32}` | `ufParent: Int32Array` | $N$ | Disjoint-set parent pointers for Swendsen-Wang & Hoshen-Kopelman. |
| Union-Find Size | `uf_size::Vector{Int32}` | `ufSize: Int32Array` | $N$ | Component size tracker for union-by-size balancing. |
| Flip Bitmask | `cluster_flip::BitVector` | `clusterFlip: Uint8Array` | $N$ | Root flip decisions in Swendsen-Wang & $\mathbb{Z}_2$ complement mask. |
| Boltzmann LUT | `boltzmann_lut::Vector{Float64}` | `boltzmannLut: Float64Array` | $2z_{\max} + 1$ | Precomputed $e^{-2\beta J p}$ probabilities when $h = 0$. |

---

## 3. Algorithmic Micro-Optimizations

### 3.1 Elimination of Transcendental `exp()` via Boltzmann LUTs
Evaluating `exp(-β * ΔE)` inside the inner Metropolis loop costs ~15–25 CPU cycles per spin attempt. When $h = 0$, the product $p = s_i \sum_{j \in \partial i} s_j$ is an integer bounded by $p \in [-z_{\max}, +z_{\max}]$.
- Both [`_update_boltzmann_lut!`](../../src/montecarlo.jl#L35-L48) (Julia) and [`metropolisSweep`](../../web/src/engine/algorithms.ts#L144-L158) (TypeScript) populate a tiny $2 z_{\max} + 1$ table (`9` doubles for Square/Kagome, `13` for Triangular, `7` for Honeycomb) once per sweep.
- In Julia, the LUT caches `(last_beta, last_J)` so back-to-back sweeps at constant $(\beta, J)$ perform **zero** `exp()` evaluations across millions of updates.

### 3.2 $\mathcal{O}(\lvert C\rvert)$ Wolff Flip-on-Discovery Trick (Fixing v1 `BUG-04`)
Naive Wolff implementations maintain a `visited::BitVector` of length $N$ and clear it via `fill!(visited, false)` after every cluster flip—turning a tiny 2-spin high-temperature cluster update into an $\mathcal{O}(N)$ scan!

In Criticality v2 ([`wolff_step!`](../../src/montecarlo.jl#L148-L216) / [`wolffStep`](../../web/src/engine/algorithms.ts#L231-L298)):
1. The spin `spins[v]` is **flipped immediately upon discovery** when added to `bfs_stack`.
2. Because `spins[v]` now equals `-target_spin`, no neighbor can ever re-discover `v` during the same BFS expansion—the spin array itself serves as an $\mathcal{O}(1)$ visited bitmap!
3. Only `cluster_len` sites are pushed to `cluster_nodes`; if an $h \neq 0$ Zeeman check rejects the move, only those `cluster_len` indices are flipped back. Total complexity is **strictly $\mathcal{O}(z \lvert C\rvert)$** with zero $\mathcal{O}(N)$ clearing overhead.

### 3.3 Deterministic Fast PRNG in Web Workers (`Xoshiro128**`)
JavaScript's `Math.random()` cannot be seeded for reproducible experiments and carries engine-dependent overhead. [`web/src/engine/prng.ts`](../../web/src/engine/prng.ts) implements **Blackman & Vigna's `Xoshiro128**`** (seeded via `SplitMix32`) using native 32-bit bitwise operations (`Math.imul`, unsigned shifts `>>>`):
- Period: $2^{128} - 1$.
- Passes BigCrush statistical tests (critical for Wolff/Swendsen-Wang cluster algorithms, which are famously sensitive to poor LCG/R250 PRNG correlations—the classic Ferrenberg-Landau-Wong pitfall!).
- Zero heap allocations per call.

### 3.4 Exact Arbitrary-$L$ Hybrid Fourier Transform (`fft.ts` & `src/analysis.jl`)
Standard Radix-2 Cooley-Tukey FFT requires $L = 2^k$. Zero-padding a non-power-of-2 periodic lattice ($L \in \{24, 48, 96\}$) to the next power of 2 ($32, 64, 128$) introduces severe step-edge ringing in $S(\mathbf{q})$ and destroys periodic wrap-around in the Wiener-Khinchin inverse FFT $G(r)$.

Criticality v2 resolves this with a **hybrid exact transform**:
- **Power-of-2 $L$ ($L \in \{8, 16, 32, 64\}$):** In-place Radix-2 Cooley-Tukey butterfly FFT ($\mathcal{O}(L^2 \log L)$ — `49,152` butterflies at $L = 64$, `< 0.05 ms`).
- **Non-power-of-2 $L$ ($L \in \{24, 48, 96\}$):** Exact separable row-column DFT using a lazily cached twiddle-factor matrix (`cos[k*L + m]`, `sin[k*L + m]` in [`dftCache`](../../web/src/engine/fft.ts#L25-L47), `36.9 KB` at $L = 48$). Computing the full 2D transform at $L = 48$ takes $2 \times 48^3 = 221{,}184$ multiply-adds (`~0.15 ms` in modern JS engines) with **zero periodic distortion**.

### 3.5 Hardware-Accelerated Canvas Rendering Fast Paths
[`LatticeCanvas.tsx`](../../web/src/components/LatticeCanvas.tsx) selects between two optimal rendering pipelines:
1. **Square Lattice (Bonds Hidden):** Writes all $N = L^2$ RGBA pixels directly into a tiny $L \times L$ offscreen `ImageData` buffer (`offscreenRef`), then blits it onto the HiDPI display canvas via a single GPU-accelerated `ctx.drawImage(off, ...)` call with `imageSmoothingEnabled = false`. This sustains 60 FPS effortlessly even at $L = 96$ ($N = 9{,}216$).
2. **Non-Orthogonal 2D Geometries (`Triangular`, `Honeycomb`, `Kagome`) & Bond View:** Batches all satisfied bonds into a **single `ctx.beginPath() ... ctx.stroke()`** draw call and all frustrated bonds into a **second batched `ctx.stroke()`** call (2 stroke calls total instead of $zN/2$ individual strokes!), then switches site glyphs from `ctx.arc()` to `ctx.fillRect()` whenever `nodeRadius <= 2.6 px` to avoid sub-pixel antialiasing overhead.

### 3.6 Multi-Threaded Scaling in Julia
[`run_temperature_sweep`](../../src/montecarlo.jl#L596-L659) parallelizes across the outer temperature loop via `Threads.@threads`:
- Each thread allocates its own private `lat` and `MCWorkspace`—**zero shared mutable state** and **zero mutex locks**.
- Each thread writes only to its disjoint scalar slot `results.*[ti]`, yielding near-linear speedup across CPU cores when launched with `julia --project=. --threads=auto`.
