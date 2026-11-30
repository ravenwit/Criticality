# Criticality v2 — Comprehensive Architectural Blueprint & Design Specification

> **Document Version:** v2.0 Blueprint  
> **Companion Documents:** [`REPORT_v1.md`](file:///Users/raven/Projects/Criticality/REPORT_v1.md), [`BUG_REPORT_v1.md`](file:///Users/raven/Projects/Criticality/BUG_REPORT_v1.md)  
> **Architecture:** Dual-Engine Research & Web Visualization Suite (Julia v2 Backend Library + Standalone TypeScript/WebGL/WebWorker Web App for GitHub Pages)

---

## 1. Vision & Architectural Overview

**Criticality v2** transforms the project into two tightly aligned, mathematically verified systems residing in a single repository:

1. **`IsingPhaseSim.jl` (Julia Research Engine — `src/` & `scripts/`):**
   - A zero-allocation, SIMD/cache-friendly, multi-threaded Julia library for high-precision statistical mechanics research, CLI/notebook workflows, and automated generation of reference benchmark datasets (`web/public/data/presets/*.json`).
   - Remediates all 10 mathematical, physical, and algorithmic bugs documented in [`BUG_REPORT_v1.md`](file:///Users/raven/Projects/Criticality/BUG_REPORT_v1.md).
2. **`Criticality Web` (Standalone Interactive Web Laboratory — `web/`):**
   - A 100% browser-powered TypeScript + Vite + React + WebGL/Canvas2D + Web Worker scientific visualization environment.
   - Runs at **60 FPS** directly in the user's browser on **GitHub Pages** with **zero server dependency**, featuring a full-screen interactive geometric lattice canvas underneath a macOS/Sci-Fi style floating glassmorphic window system and dock.

```mermaid
flowchart TB
    subgraph Repo["Criticality v2 Repository"]
        subgraph JuliaPkg["Julia Package (IsingPhaseSim.jl)"]
            JL_Lat["src/lattices.jl\nFlat Matrix{Int32} Adjacency\nExact 2D/3D Coordinates"]
            JL_MC["src/montecarlo.jl\nMetropolis, Glauber, Checkerboard,\nWolff, Swendsen-Wang, Parallel Tempering,\nWang-Landau"]
            JL_Obs["src/observables.jl\nRunning E & M, Histograms P(E,M),\nJackknife & Bootstrap Error Bars"]
            JL_Ana["src/analysis.jl\n2D Structure Factor S(q), Exact ξ_2nd,\nMadras-Sokal τ_int, Spline FSS & RG"]
            JL_Gen["scripts/generate_web_presets.jl\nMulti-threaded High-Precision Export"]
            JL_Lat --> JL_MC --> JL_Obs --> JL_Ana --> JL_Gen
        end

        subgraph WebApp["Standalone Web App (web/ — GitHub Pages)"]
            Presets["public/data/presets/*.json\nHigh-Precision Reference Curves\n(L = 8, 16, 32, 64)"]
            subgraph WorkerPool["Web Workers (Off-Main-Thread Physics)"]
                SimWorker["simulation.worker.ts\nLive MCMC Engine + Cluster Labeling\n+ 2D FFT S(kx,ky) + Block-Spin RG"]
                SweepWorker["sweep.worker.ts\nProgressive T-Sweeps, FSS,\n& Wang-Landau g(E) Sampler"]
            end
            subgraph UI["Full-Screen Viewport + Floating HUD (Main Thread)"]
                Canvas["Full-Screen Lattice Canvas (WebGL / Fast 2D)\nSquare, Triangular, Honeycomb, Kagome\n4 Color Modes + Pan/Zoom"]
                Dock["Bottom Glassmorphic Dock & Top Telemetry Bar"]
                WinMgr["Draggable / Resizable Floating Windows\n1. Controls  2. Thermo  3. S(q) & G(r)\n4. FSS & Collapse  5. Block-Spin RG  6. Free Energy"]
            end
            JL_Gen -.->|"JSON Export"| Presets
            Presets --> WinMgr
            SimWorker <-->|"Zero-Copy TypedArrays"| Canvas
            SimWorker -->|"Live Observables"| WinMgr
            SweepWorker -->|"Sweep & WL Data"| WinMgr
            Dock --> WinMgr
        end
    end
```

---

## 2. Decision Log

| ID | Decision Area | Decision Made | Alternatives Considered | Rationale |
| :--- | :--- | :--- | :--- | :--- |
| **DEC-01** | **Web vs. Julia Coupling** | Pure Browser Physics Engine (`TypeScript` + `Web Workers`) for GitHub Pages + Separate Upgraded Julia Package (`IsingPhaseSim.jl`) that also generates static JSON presets. | 1. Live Julia WebSocket Server only.<br>2. Static dataset viewer only. | GitHub Pages cannot host a stateful Julia process. A dedicated TypeScript Web Worker engine gives instant 60 FPS interactive physics anywhere in the world while keeping the Julia package pure, fast, and focused on research + benchmark generation. |
| **DEC-02** | **Lattice Geometries in Web App** | Focus 100% on **exact 2D geometric lattices** (`Square`, `Triangular`, `Honeycomb`, `Kagome`) with true polygon/bond rendering; exclude 3D Cubic from web canvas (retain 3D Cubic in Julia). | 1. Distorted 2D rectangular heatmaps for Honeycomb/Kagome.<br>2. Full 3D Three.js volume renderer. | True 2D geometric rendering makes frustration on Triangular/Kagome and hexagonal domains on Honeycomb visually unmistakable without the visual clutter of 3D occlusion. |
| **DEC-03** | **Canvas Color Modes** | Support 4 switchable live color modes on the full-screen canvas: **(1) Spin $\pm 1$**, **(2) Connected Cluster ID + Spanning Highlight**, **(3) Local Energy / Frustration $e_i$**, **(4) Time-Since-Last-Flip Activity**. | Single spin $\pm 1$ two-color heatmap. | Directly reveals critical phenomena: percolation of Fortuin-Kasteleyn clusters at $T_c$, domain wall energy contours, and dynamical freezing / critical slowing down. |
| **DEC-04** | **UI Layout Paradigm** | Full-screen interactive lattice background (`100vw x 100vh`) with a **Floating Dock** and **Draggable, Resizable, Minimizable Glassmorphic Windows**. | Fixed grid dashboard or collapsible sidebars. | Puts the living spin system front-and-center as an immersive visual experience while letting the user open any combination of analytical plots side-by-side. |
| **DEC-05** | **Monte Carlo Algorithms** | Implement **7 algorithms** with live hot-swapping mid-simulation: `Metropolis`, `Glauber`, `Checkerboard/Heat-Bath`, `Wolff`, `Swendsen-Wang`, `Parallel Tempering`, and `Wang-Landau`. | Only Metropolis and Wolff. | Allows direct experimental comparison of dynamical critical exponents ($z \approx 2.17$ for local vs $z \approx 0.25$ for cluster), frustration relief via Parallel Tempering ($J < 0$), and flat-histogram density of states $g(E)$ via Wang-Landau. |
| **DEC-06** | **Heavy Multi-Size FSS Data Strategy** | **Hybrid Instant Presets + Live Progressive Sweep Worker**: Ship precomputed high-precision multi-$L$ curves (`L = 8, 16, 32, 64`) for instant FSS/Binder exploration, plus a "Run Live Sweep" button using Web Workers. | Compute everything from scratch on click only. | Computing 4 system sizes $\times$ 50 temperatures $\times$ $10^4$ sweeps takes several seconds; instant presets allow immediate interactive data-collapse exploration while preserving 100% live simulation capability. |

---

## 3. Mathematical & Algorithmic Specifications (Sanity-Checked)

Every formula below is enforced identically across both `IsingPhaseSim.jl` (Julia) and `web/src/engine/` (TypeScript).

### 3.1 Exact Lattice Topologies & 2D Geometric Embeddings
For a lattice of linear size $L$ (unit cells per side):

1. **Square Lattice ($z = 4, N = L^2, T_c = \frac{2}{\ln(1+\sqrt{2})} J \approx 2.2691853 J$):**
   - Site $(i, j) \in \{0,\dots,L-1\}^2$, linear index $\text{idx} = i L + j$.
   - Euclidean coordinates: $\mathbf{r}_{i,j} = (j, i)$.
2. **Triangular Lattice ($z = 6, N = L^2, T_c = \frac{4}{\ln 3} J \approx 3.6409569 J$):**
   - Bravais vectors $\mathbf{a}_1 = (1, 0)$, $\mathbf{a}_2 = \left(\frac{1}{2}, \frac{\sqrt{3}}{2}\right)$.
   - Neighbors of $(i, j)$: $(i \pm 1, j)$, $(i, j \pm 1)$, $(i+1, j-1)$, $(i-1, j+1)$ (note: choosing $(i+1,j-1)$ and $(i-1,j+1)$ or $(i+1,j+1)$ and $(i-1,j-1)$ consistently with $\mathbf{a}_1, \mathbf{a}_2$ so all 6 bonds have exact unit length $1$!).
   - *Mathematical Sanity Check on Triangular Coordinates:*
     If $\mathbf{r}_{i,j} = j \mathbf{a}_1 + i \mathbf{a}_2 = \left(j + \frac{i}{2}, \frac{\sqrt{3}}{2} i\right)$, then the 6 unit-distance neighbors of $(i,j)$ are:
     - $\pm \mathbf{a}_1 \to (i, j \pm 1)$: distance $|\pm(1,0)| = 1$.
     - $\pm \mathbf{a}_2 \to (i \pm 1, j)$: distance $|\pm(1/2, \sqrt{3}/2)| = 1$.
     - $+\mathbf{a}_2 - \mathbf{a}_1 \to (i+1, j-1)$: offset $\left(\frac{1}{2}-1, \frac{\sqrt{3}}{2}\right) = \left(-\frac{1}{2}, \frac{\sqrt{3}}{2}\right)$, distance $= 1$.
     - $-\mathbf{a}_2 + \mathbf{a}_1 \to (i-1, j+1)$: offset $\left(\frac{1}{2}, -\frac{\sqrt{3}}{2}\right)$, distance $= 1$.
     *(Note: In v1 `lattices.jl`, offsets `(1,1)` and `(-1,-1)` were used; with standard skew coordinates $\mathbf{r} = j(1,0) + i(-1/2, \sqrt{3}/2)$, $(1,1)$ has unit length. We will explicitly pair the offset convention with its matching metric tensor so all 6 bonds have length $1$ both topologically and visually!).*
3. **Honeycomb Lattice ($z = 3, N = 2L^2, T_c = \frac{2}{\ln(2+\sqrt{3})} J \approx 1.5186514 J$):**
   - Bipartite hexagonal lattice with two sites $s \in \{A=0, B=1\}$ per unit cell $(i,j)$.
   - Bravais vectors $\mathbf{a}_1 = (\sqrt{3}, 0)$, $\mathbf{a}_2 = \left(\frac{\sqrt{3}}{2}, \frac{3}{2}\right)$; basis offset $\boldsymbol{\delta}_B = (0, 1)$ (or matching cell topology where $A(i,j)$ connects to $B(i,j)$, $B(i-1,j)$, and $B(i,j-1)$).
   - Voronoi Dual Rendering: Each site on the Honeycomb lattice has a regular **triangular/rhombic** or **hexagonal** dual cell, and the bonds form regular hexagons.
4. **Kagome Lattice ($z = 4, N = 3L^2, T_c = \frac{4}{\ln(3 + 2\sqrt{3})} J \approx 2.1433194 J$ for $J > 0$):**
   - 3-site basis $s \in \{0, 1, 2\}$ sitting at the midpoints of the bonds of a triangular lattice: $\boldsymbol{\delta}_0 = (0,0)$, $\boldsymbol{\delta}_1 = \frac{1}{2}\mathbf{a}_1$, $\boldsymbol{\delta}_2 = \frac{1}{2}\mathbf{a}_2$.
   - Corner-sharing up-triangles $\triangle$ within cell $(i,j)$ and down-triangles $\triangledown$ linking $(i,j)_0$, $(i-1,j)_1$, and $(i,j-1)_2$.

### 3.2 Monte Carlo Algorithms & Detailed Balance Fixes
1. **Metropolis-Hastings:** Flip site $i$ with probability $P_{\text{acc}} = \min\left(1, e^{-\beta \Delta E_i}\right)$, where $\Delta E_i = 2 s_i (J \sum_{j \in \partial i} s_j + h)$. Updates running $E \leftarrow E + \Delta E_i$ and $M \leftarrow M - 2 s_i$ in $\mathcal{O}(1)$ time.
2. **Glauber Dynamics:** Flip site $i$ with logistic heat-bath transition probability $P_{\text{Glauber}} = \frac{1}{1 + e^{\beta \Delta E_i}}$.
3. **Heat-Bath / Sublattice Checkerboard Update:** Update independent sublattices sequentially using exact local conditional probability $P(s_i = +1 \mid \{s_j\}) = \frac{1}{1 + e^{-2\beta (J \sum_{j \in \partial i} s_j + h)}}$.
4. **Wolff Single-Cluster (Fixed for $h \neq 0$, $J < 0$, and $\mathcal{O}(|C|)$ complexity):**
   - For $J > 0$: Grow Fortuin-Kasteleyn cluster from random seed $i_0$ with $P_{\text{add}} = 1 - e^{-2\beta J}$ for aligned neighbors ($s_j == s_{i_0}$), flipping spins in-place as they are pushed to the pre-allocated stack ($\mathcal{O}(|C|)$ time, zero heap allocations).
   - If $h \neq 0$: Compute Zeeman energy change $\Delta E_h = 2 h s_{\text{seed}} |C|$. If $\Delta E_h > 0$ and $\text{rand}() \ge e^{-\beta \Delta E_h}$, revert the cluster flip in $\mathcal{O}(|C|)$ time using the recorded cluster node buffer.
   - If $J < 0$ (Antiferromagnetic): On bipartite lattices (Square, Honeycomb), grow staggered clusters across anti-aligned neighbors ($s_j == -s_i$) with $P_{\text{add}} = 1 - e^{-2\beta |J|}$; on non-bipartite frustrated lattices (Triangular, Kagome), automatically fall back to Metropolis / Parallel Tempering.
5. **Swendsen-Wang Multi-Cluster + Hoshen-Kopelman Labeling:**
   - Activate all bonds between aligned spins with probability $P_{\text{add}} = 1 - e^{-2\beta J}$.
   - Decompose the entire lattice into connected Fortuin-Kasteleyn clusters in $\mathcal{O}(N \alpha(N))$ time using union-find with path compression.
   - Flip each cluster $C_k$ with probability $p_k = \frac{1}{1 + e^{2\beta h |C_k| s_{C_k}}}$ ($p_k = 1/2$ when $h = 0$).
   - **Bonus:** This exact same union-find pass outputs the live `clusterIds` array and detects whether any cluster percolates/spans the boundary!
6. **Parallel Tempering (Replica Exchange MCMC):**
   - Maintain $R$ replicas at a geometric temperature ladder $T_1 < T_2 < \dots < T_R$.
   - Perform local/cluster sweeps on each replica, then attempt replica swaps between adjacent temperatures $(T_k, T_{k+1})$ with exact Metropolis-Hastings acceptance probability:
     $$P_{\text{swap}}(k \leftrightarrow k+1) = \min\left(1, \exp\left[(\beta_k - \beta_{k+1})(E_k - E_{k+1})\right]\right)$$
   - Essential for escaping metastable states in frustrated antiferromagnetic ($J < 0$) Triangular and Kagome lattices.
7. **Wang-Landau Flat-Histogram Sampling:**
   - Directly estimates the logarithmic density of states $\ln g(E)$ across energy bins $E$.
   - Accepts transitions $E_1 \to E_2$ with probability $P(E_1 \to E_2) = \min\left(1, \exp[\ln g(E_1) - \ln g(E_2)]\right)$, increments $\ln g(E) \leftarrow \ln g(E) + \ln f$ and histogram $H(E) \leftarrow H(E) + 1$.
   - When $H(E)$ is flat ($H(E) > 0.8 \bar{H}$), reduces modification factor $\ln f \leftarrow \frac{1}{2} \ln f$ down to $\ln f < 10^{-7}$.
   - Enables instant canonical reweighting $Z(T) = \sum_E g(E) e^{-\beta E}$ to compute smooth $E(T)$, $C_v(T)$, and Free Energy $F(T)$ at *any* temperature simultaneously!

### 3.3 Correlation Functions, Structure Factor $S(\mathbf{q})$, & Second-Moment $\xi_{2\text{nd}}$
- **2D Structure Factor:**
  $$S(\mathbf{q}) = \frac{1}{N} \left\langle \left| \sum_{m=1}^N s_m e^{-i \mathbf{q} \cdot \mathbf{r}_m} \right|^2 \right\rangle$$
- **Ensemble-Averaged Second-Moment Correlation Length:**
  Using the fundamental reciprocal lattice vectors $\mathbf{q}_1, \mathbf{q}_2$ of length $|q_{\min}| = 2\pi / L$:
  $$\xi_{2\text{nd}} = \frac{1}{2 \sin(\pi / L)} \sqrt{\frac{\mathcal{S}_{\text{conn}}(\mathbf{0})}{\bar{\mathcal{S}}(\mathbf{q}_{\min})} - 1}$$
  where $\bar{\mathcal{S}}(\mathbf{q}_{\min}) = \frac{1}{2}\left[\langle S(\mathbf{q}_1) \rangle + \langle S(\mathbf{q}_2) \rangle\right]$ and $\mathcal{S}_{\text{conn}}(\mathbf{0}) = N \left(\langle m^2 \rangle - \langle |m| \rangle^2\right)$ (or unsubtracted $N \langle m^2 \rangle$ for $T \ge T_c$).
- **Exact Radial / Axial $G(r)$:**
  Computed via 2D FFT Wiener-Khinchin $\mathcal{F}^{-1}(|\mathcal{F}(s)|^2) / N$ averaged over symmetry axes, with exact periodic reflection weights $w_r \in \{1, 2\}$ if transformed from 1D profiles.

### 3.4 Real-Time Renormalization Group (Block-Spin Decimation Tower)
- Given a $2^k \times 2^k$ unit-cell lattice (e.g., $L = 64$), construct coarse-grained configurations $\mathcal{R}_b(s)$ for scale factors $b = 2, 4, 8$ ($L/2 = 32, L/4 = 16, L/8 = 8$):
  - Group $2 \times 2$ blocks of unit cells (4 spins per block; or $2\times 2$ sublattice-A cells on Honeycomb/Kagome) and apply majority rule with random tie-breaking:
    $$S'_{I,J} = \text{sign}\left(\sum_{(i,j) \in B_{I,J}} s_{i,j}\right) \quad (\text{random } \pm 1 \text{ if sum } == 0)$$
- Compute the renormalized nearest-neighbor correlation $G^{(k)}(1)$ and effective coupling $K_{\text{eff}}^{(k)}$ at each RG level $k = 0, 1, 2, 3$ to visually demonstrate:
  - $T < T_c \implies K^{(k)} \to \infty$ (flows to ordered $T=0$ fixed point).
  - $T > T_c \implies K^{(k)} \to 0$ (flows to disordered $T=\infty$ fixed point).
  - $T \approx T_c \implies K^{(k)} \approx K^*$ (scale-invariant critical fixed point!).

---

## 4. Web Application UI/UX & Window Architecture (`web/`)

### 4.1 Full-Screen Interactive Background Canvas
- Occupies `100vw x 100vh` behind all UI layers.
- Supports smooth mouse-wheel zoom, drag-to-pan, and hover inspection (showing site index, coordinates, local energy $e_i$, cluster ID, and neighbor states).
- **4 Live Shader/Canvas Color Modes:**
  1. **Spin Orientation ($\pm 1$):** Crisp high-contrast Cyberpunk Cyan (`+1`) vs Deep Obsidian/Magenta (`-1`) (plus selectable palettes: Classic RdBu, Viridis, Gold/Indigo).
  2. **Cluster & Percolation View:** Colors every connected Swendsen-Wang / Fortuin-Kasteleyn cluster with a distinct golden-angle HSL hue; highlights the **largest cluster** and flashes a glowing border when a **spanning (percolating) cluster** bridges the lattice boundaries!
  3. **Local Energy & Frustration View:** Colors each site/bond by local energy $e_i \in [-zJ, +zJ]$, making domain walls glow brightly and highlighting frustrated bonds on antiferromagnetic Triangular/Kagome lattices.
  4. **Spin Flip Activity Heatmap:** Exponentially decaying persistence map $\alpha_i(t)$ showing where spin flips are actively occurring (reveals frozen domains vs active critical interfaces).

### 4.2 Top Telemetry Bar & Bottom Floating Dock
- **Top Status Pill Bar:** Displays live FPS, Sweeps/sec, current $T / T_c$ ratio badge (`Subcritical Ordered`, `CRITICAL POINT`, `Supercritical Paramagnetic`, or `Frustrated Spin Liquid`), instantaneous $e$, $|m|$, $\xi$, and $\tau_{\text{int}}$.
- **Bottom Glassmorphic Dock:** Icons to toggle/focus each of the **6 movable floating windows**, plus a "Tile / Cascade Windows" button and a "Hide All Windows (Zen Canvas Mode)" shortcut.

### 4.3 The 6 Movable, Resizable Glassmorphic Windows
1. **Window 1 — Simulation Control & Algorithm Deck:**
   - Lattice selector (`Square`, `Triangular`, `Honeycomb`, `Kagome`), size $L \in \{16, 32, 64, 128\}$, Boundary (`Periodic`, `Open`).
   - Physics sliders: Temperature $T$ with a **"Snap to Exact $T_c$"** button, Coupling $J \in [-2, +2]$, External Field $h \in [-1, +1]$.
   - Live Algorithm Hot-Swapper: `Metropolis`, `Glauber`, `Checkerboard`, `Wolff`, `Swendsen-Wang`, `Parallel Tempering`, `Wang-Landau`.
   - Color Mode switcher (`Spin ±1`, `Clusters`, `Local Energy`, `Flip Activity`).
2. **Window 2 — Thermodynamics & Phase Transition Explorer:**
   - Tabs for **Live Time Series** ($E/N(t)$, $M/N(t)$) and **Temperature Sweep Curves** ($\langle e \rangle(T)$, $\langle |m| \rangle(T)$, Specific Heat $C_v(T)$, Susceptibility $\chi(T)$) with vertical theoretical $T_c$ marker and error bars.
3. **Window 3 — Structure Factor $S(\mathbf{q})$, Correlation $G(r)$ & $\tau_{\text{int}}$:**
   - Live 2D reciprocal-space heatmap $S(k_x, k_y)$ showing the Bragg peak broadening at $T > T_c$ and critical opalescence at $T_c$.
   - Radial correlation $G(r)$ plot (linear & log-log toggle) with live second-moment $\xi_{2\text{nd}}$ badge.
   - Autocorrelation $C(t)$ curve with Madras-Sokal $\tau_{\text{int}}$ readout demonstrating critical slowing down.
4. **Window 4 — Finite-Size Scaling (FSS) & Universal Data Collapse Lab:**
   - Multi-size curves ($L = 8, 16, 32, 64$) for Binder Cumulant $U_4(T)$, $|m|(T)$, and $\chi(T)$.
   - Automatic crossing detector pinpointing $T_c^*$.
   - **Interactive Data Collapse Sliders:** Adjust $T_c$, $\beta/\nu$ (default $1/8 = 0.125$), $\gamma/\nu$ (default $7/4 = 1.75$), and $1/\nu$ (default $1.0$), watching the 4 curves for different $L$ dynamically collapse onto a single universal scaling function $\tilde{M}\big((T-T_c)L^{1/\nu}\big)$ and $\tilde{\chi}\big((T-T_c)L^{1/\nu}\big)$!
   - Toggle between **Instant High-Precision Julia Presets** and **Run Live Browser Sweep**.
5. **Window 5 — Real-Time Block-Spin Renormalization Group (RG) Tower:**
   - Renders 4 synchronized mini-canvases side-by-side: Original $L \times L \to L/2 \times L/2 \to L/4 \times L/4 \to L/8 \times L/8$, plus a live plot of renormalized nearest-neighbor correlation $G^{(k)}(1)$ vs RG step $k$, visually proving fixed-point attraction and scale invariance at $T_c$.
6. **Window 6 — Free Energy Landscape $F(M)$ & Wang-Landau Density of States:**
   - Live histogram of order parameter $P(m)$ and reconstructed Landau effective free energy $F(m) / k_B T = -\ln P(m)$, showing the continuous transition from a single parabolic well ($T > T_c$) to a flat quartic bottom ($T = T_c$) to a symmetric double well ($T < T_c$, spontaneous $\mathbb{Z}_2$ symmetry breaking).
   - Wang-Landau tab showing live convergence of $\ln g(E)$ and flat histogram $H(E)$.
