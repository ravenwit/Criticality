# Interactive Web Laboratory User Manual

> **Navigation:** [Documentation Hub](../README.md) · [Interactive Dashboard](../index.html) · **Previous:** [Quickstart](./quickstart.md) · **Next:** [Julia Tutorials](./julia-tutorials.md)

**Criticality Web** transforms your browser into an interactive statistical mechanics workstation. Beneath a lightweight floating glassmorphic window manager lies a full-screen (`100vw × 100vh`) hardware-accelerated 2D geometric lattice canvas running live off-main-thread Monte Carlo dynamics at up to 60 FPS.

> **Interpretation:** See [Algorithm and Results Limitations](../theory/limitations.md) for rolling-window, background-sweep dispatch, cluster, field, and Wang–Landau caveats. Live visualizations are not automatically equilibrium estimates.

---

## 1. Workspace Layout & Controls

### Full-Screen 2D Geometric Canvas ([`LatticeCanvas.tsx`](../../web/src/components/LatticeCanvas.tsx))
The background canvas renders the exact 2D Euclidean geometry of the selected lattice—every nearest-neighbor bond has true unit Euclidean length $1.0$ (squares on `Square`, $60^\circ$ triangles on `Triangular`, regular hexagons on `Honeycomb`, and corner-sharing Star-of-David triangles on `Kagome`).

| Interaction | Mouse / Trackpad | Touch Device (Tablet / Phone) |
| :--- | :--- | :--- |
| **Pan Lattice** | Left-click + drag on canvas background | One-finger drag on canvas background |
| **Zoom In / Out** | Scroll wheel (`0.35×` to `12.0×`) | — |
| **Reset View** | Double-click canvas background | Double-tap canvas background |
| **Inspect Single Site** | Hover over any spin site to open the live Site Tooltip (`Site #`, `sᵢ`, `Local Eᵢ`, `Cluster ID`, `Flip Activity %`) | — |
| **Move / Resize Windows** | Drag window title bar / drag bottom-right corner grip | Touch-drag title bar / corner grip (Pointer Events) |

### Top Telemetry HUD Bar ([`TopBarAndDock.tsx`](../../web/src/components/TopBarAndDock.tsx))
Displays live diagnostic telemetry across the top edge:
- **Phase Regime Badge:** Automatically classifies the active state into:
  - `FERROMAGNETIC ORDERED (T < Tc)` ($T / T_c < 0.94$)
  - `CRITICAL POINT (T ≈ Tc)` ($0.94 \le T / T_c \le 1.06$)
  - `PARAMAGNETIC DISORDERED (T > Tc)` ($T / T_c > 1.06$)
  - `FRUSTRATED ANTIFERROMAGNET (J < 0)` on non-bipartite `Triangular` or `Kagome` lattices
- **Live Intensive Readouts:** $T$, energy per spin $\langle e \rangle = E/N$, order parameter $|m| = |\sum_i s_i|/N$, Ornstein-Zernike correlation length $\xi$, Madras-Sokal integrated autocorrelation time $\tau_{\text{int}}$, and a gold **`SPANNING CLUSTER!`** indicator whenever a cluster simultaneously percolates across both axes of the lattice.
- **Quick Controls:** Color-mode selector, **`T = Tc`** one-click analytical snap, **`Pause` / `Run`**, single-sweep **`Step`**, **`Zen Mode`** (hides all floating windows for an unobstructed full-screen visualization), and live **`FPS`** counter.

### Bottom Glassmorphic Launcher Dock
Opens, focuses, or closes any of the **6 analytical windows**, plus a **`Tile`** button that neatly arranges all open windows into a non-overlapping grid.

---

## 2. The Four Live Canvas Color Modes

Switch layers instantly from the Top Bar or Controls window without interrupting the simulation:

| Color Mode | Visual Mapping | What Physical Phenomenon It Reveals |
| :--- | :--- | :--- |
| **1. Spin ±1 (`spin`)** | Electric Cyan (`#0edaf0`) for $s_i = +1$; Deep Cosmic Indigo (`#161e36`) for $s_i = -1$. | Domain nucleation, Ostwald coarsening below $T_c$, scale-invariant fractal coastlines at $T = T_c$, and thermal white noise above $T_c$. |
| **2. Clusters (`cluster`)** | Golden-angle deterministic palette per Hoshen-Kopelman Fortuin-Kasteleyn cluster ID. When a spanning cluster occupies $< 82\%$ of $N$ (critical percolation regime), it glows **Radiant Gold** (`#facc15`); when $\ge 82\%$ (ordered sea), it renders in deep ocean teal so minority thermal droplets pop clearly. | Directly visualizes **Fortuin-Kasteleyn percolation**: right at $T = T_c$, the physical cluster percolation threshold coincides exactly with the magnetic phase transition. |
| **3. Local Energy (`energy`)** | Continuous blue-to-amber-crimson map of $e_i / (z|J| + |h|) \in [-1, +1]$ where $e_i = -s_i(J\sum_{j\in\partial i} s_j + h)$. | Highlights **domain walls** (high-energy interfaces separating $+1$ and $-1$ regions) and **geometric frustration** (persistent high-energy triangles on antiferromagnetic Triangular/Kagome lattices even as $T \to 0$). |
| **4. Flip Activity (`activity`)** | Exponentially decaying heatmap (`decay = 0.68`/sweep) glowing neon magenta/white on recently flipped sites. | Exposes **dynamical heterogeneity** and **critical slowing down**: under Metropolis, flips concentrate along domain walls while bulk cores freeze; switching to Wolff immediately lights up macroscopic fractal clusters across the entire lattice. |

### Satisfied vs. Frustrated Bond Overlay
Whenever `Bonds` is checked (enabled automatically on `Honeycomb` and `Kagome`, and available on `Square` and `Triangular`), each interior lattice edge $(u, v)$ is dynamically classified every frame:
- **Satisfied Bond** ($J s_u s_v > 0$): Cool translucent cyan (`rgba(56, 189, 248, 0.22)`).
- **Frustrated / Broken Bond** ($J s_u s_v < 0$): Glowing amber-rose (`rgba(244, 63, 94, 0.38)`, intensified in `Local Energy` mode).

---

## 3. Guide to the Six Floating Analytical Windows

### Window 1: Simulation & Algorithm Deck ([`ControlsWindow.tsx`](../../web/src/components/windows/ControlsWindow.tsx))
- **Lattice Topology:** Hot-swap between `Square` ($N=L^2, z=4$), `Triangular` ($N=L^2, z=6$), `Honeycomb` ($N=2L^2, z=3$), and `Kagome` ($N=3L^2, z=4$). Switching lattices automatically snaps $T$ to that geometry's exact analytical $T_c \cdot |J|$.
- **Linear Size $L$:** Select $L \in \{16, 32, 48, 64, 96\}$ unit cells, with `Periodic` (toroidal) or `Open` (free-edge) boundary conditions.
- **Hamiltonian Sliders:** Continuous real-time control of Temperature $T \in [0.1, 5.5]$, Exchange Coupling $J \in [-2.0, +2.0]$ (Ferro vs. Antiferro), and Longitudinal Field $h \in [-1.5, +1.5]$.
- **Live Hot-Swappable Algorithms:** Switch mid-simulation without losing the spin configuration between `Metropolis`, `Glauber`, `Checkerboard`, `Wolff`, `Swendsen-Wang`, `Parallel Tempering (6 Replicas)`, and `Wang-Landau Flat Histogram`.
- **Sweeps / Visual Frame (`1×`–`12×`):** Accelerate time evolution relative to display refresh.
- **Initial State Presets:** `Randomize (T=∞)`, `All Up (+1)`, and `All Down (-1)` for quench and hysteresis experiments.

### Window 2: Thermodynamics & Phase Curves ([`ThermodynamicsWindow.tsx`](../../web/src/components/windows/ThermodynamicsWindow.tsx))
- **Live Time-Series Tab:** Streams the rolling 240-step history of intensive energy $e(t) = E/N$, signed magnetization $m(t)$, and order parameter $|m|(t)$, alongside real-time rolling-window estimates of $C_v$, $\chi$, and Binder cumulant $U_4$.
- **Phase Transition Curves vs. $T$ Tab:** Plots $\langle |m| \rangle(T)$, $\langle e \rangle(T)$, $C_v(T)$, and $\chi(T)/10$ with a vertical dashed marker at exact $T_c$.
  - **Julia Reference Preset:** Instant high-precision curves generated offline by `IsingPhaseSim.jl` (`presets.json`).
  - **Run Live Worker Sweep:** Launches the secondary background worker (`sweep.worker.ts`) to compute fresh curves at your current $(J, h, \text{BC})$ without slowing down the 60 FPS canvas.

### Window 3: Structure Factor $S(\mathbf{q})$, Spatial $G(r)$ & Autocorrelation $C(t)$ ([`CorrelationsWindow.tsx`](../../web/src/components/windows/CorrelationsWindow.tsx))
- **2D FFT Diffractogram $\log(1 + S(k_x, k_y))$:** EMA-smoothed 2D reciprocal-space scattering intensity over $k_x, k_y \in [-\pi, +\pi]$ (exact arbitrary-$L$ transform with zero padding artifacts). Near $T_c$, watch the **critical opalescence halo** tighten into a blazing peak around $\mathbf{k} = (0, 0)$. On bipartite antiferromagnets ($J < 0$ on `Square`), watch the Bragg peaks shift to the Brillouin-zone corners $(\pm\pi, \pm\pi)$!
- **Connected Spatial Correlation $G(r)/G(0)$:** Axial Wiener-Khinchin connected correlation decay over $r \in [0, L/2]$ with live Ornstein-Zernike correlation length $\xi_{2\text{nd}}$.
- **Time Autocorrelation $C(t)$ & $\tau_{\text{int}}$:** Unbiased $(M - t)$-normalized magnetization autocorrelation and Madras-Sokal integrated autocorrelation time $\tau_{\text{int}}$.

### Window 4: Finite-Size Scaling & Universal Data Collapse ([`FSSCollapseWindow.tsx`](../../web/src/components/windows/FSSCollapseWindow.tsx))
- **Three Interactive Views:**
  1. `|m| L^(β/ν) Collapse` vs. $x = \frac{T - T_c}{T_c} L^{1/\nu}$
  2. `χ L^(-γ/ν) Collapse` vs. $x = \frac{T - T_c}{T_c} L^{1/\nu}$
  3. `Binder U₄(T) Crossing`: Multi-$L$ intersection pinpointing $T_c^*$ independent of finite-size shifts.
- **Interactive Critical Exponent Sliders:** Drag $T_c$, $1/\nu$, $\beta/\nu$, and $\gamma/\nu$ in real time while watching the **Collapse Dispersion Metric $\sigma$** in the window header minimize as all curves $L \in \{8, 16, 24, 32\}$ snap onto a single universal scaling function! Click **`2D Ising Exact`** to verify Onsager's universal exponents ($1/\nu = 1.00$, $\beta/\nu = 0.125$, $\gamma/\nu = 1.75$).

### Window 5: Block-Spin Renormalization Group (RG) ([`RenormalizationWindow.tsx`](../../web/src/components/windows/RenormalizationWindow.tsx))
- Applies iterative $2 \times 2$ Kadanoff majority-rule coarse-graining ($b = 1 \to 2 \to 4 \to 8$, i.e. $L \to L/2 \to L/4 \to L/8$) live to the active lattice.
- Plots the renormalized nearest-neighbor correlation flow $G^{(k)}(1) = \langle s_i^{(k)} s_j^{(k)} \rangle$ across RG step $k$:
  - **$T < T_c$:** Flows upward toward the $T = 0$ ordered fixed point ($G^{(k)}(1) \to +1$).
  - **$T > T_c$:** Flows downward toward the $T = \infty$ disordered fixed point ($G^{(k)}(1) \to 0$).
  - **$T = T_c$:** Remains statistically **self-similar** across all four decimation tiles—an unmistakable visual proof of scale invariance!

### Window 6: Landau Free Energy $F(m)$ & Wang-Landau $\ln g(E)$ ([`FreeEnergyWindow.tsx`](../../web/src/components/windows/FreeEnergyWindow.tsx))
- **Landau $F(m)$ & $P(m)$ Tab:** Constructs the empirical magnetization density $P(m)$ and effective Landau potential $\Delta F(m) / k_B T = -\ln P(m)$. Above $T_c$ you see a single parabolic well at $m = 0$; below $T_c$ it bifurcates into the symmetric **double-well potential** at $\pm m_0$ (spontaneous $\mathbb{Z}_2$ symmetry breaking), which tilts asymmetrically as soon as you slide $h \neq 0$.
- **Wang-Landau DOS $\ln g(E)$ Tab:** Click **`Activate Wang-Landau`** to run flat-histogram random walks in energy space and reconstruct $\ln g(e)$ plus canonical reweighted $C_v(T)$ and $F(T)$ across *all* temperatures simultaneously from a single run.

---

## 4. Suggested 5-Minute Guided Experiments

1. **Witness Critical Slowing Down vs. Cluster Acceleration:**
   Set `Square`, $L = 48$, click **`T = Tc`**, open **Correlations (`S(q) & G(r)`)**, and watch `τ_int` under `Metropolis` climb toward `15–40 sweeps`. Now click **`Wolff Single-Cluster`** in the Algorithm Deck and watch `τ_int` plunge toward `~1–2 sweeps` while `Flip Activity` lights up spanning fractal clusters.
2. **Observe Universal Data Collapse Across Different Geometries:**
   Open **FSS & Collapse**, verify that `Square` collapses tightly at $T_c \approx 2.269$ with $(\beta/\nu = 0.125, \gamma/\nu = 1.75, 1/\nu = 1.0)$. Now switch the lattice to **`Triangular`** ($T_c \approx 3.641$), **`Honeycomb`** ($T_c \approx 1.519$), and **`Kagome`** ($T_c \approx 2.143$): despite completely different critical temperatures and coordination numbers, **all four lattices collapse with the exact same critical exponents**, demonstrating **Universality**.
3. **Explore Geometric Frustration on Triangular / Kagome:**
   Select **`Kagome`** or **`Triangular`**, drag **$J$ to `-1.0` (Antiferro)**, lower **$T$ to `0.2`**, and switch Color Mode to **`Local Energy`** with `Bonds` enabled. Even near absolute zero, no spin assignment can simultaneously satisfy all three edges of a triangle—the canvas remains filled with glowing frustrated bonds and macroscopic ground-state degeneracy!
