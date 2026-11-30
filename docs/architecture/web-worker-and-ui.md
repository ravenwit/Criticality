# Web Worker Concurrency, Canvas & UI Architecture

> **Navigation:** [Documentation Hub](../README.md) · [Interactive Dashboard](../index.html) · **Previous:** [Systems & Optimization](./engineering-and-optimization.md) · **Next:** [Complete API Reference](../api/reference.md)

This document details the software architecture of the standalone browser application in [`web/`](../../web/): its 3-thread concurrency model, exact worker message protocol, backpressure pacing invariants, coordinate transform geometry, cross-device window manager, and GitHub Pages deployment pipeline.

---

## 1. Three-Thread Concurrency Topology

To keep the UI silky-smooth at 60 FPS even during $96 \times 96$ cluster simulations, 2D FFTs, and multi-$L$ Finite-Size Scaling sweeps, Criticality Web isolates work across three independent browser threads:

```mermaid
sequenceDiagram
    participant UI as Main Thread<br/>(React 18 + LatticeCanvas)
    participant SimW as Primary Worker<br/>(simulation.worker.ts)
    participant SwpW as Secondary Worker<br/>(sweep.worker.ts)

    UI->>SimW: INIT (SimulationParams)
    SimW-->>UI: GEOMETRY_READY (coordsX/Y, bondSegments, bondPairs)
    SimW-->>UI: FRAME_TICK (initial snapshot + full analysis)
    UI->>SimW: START

    loop Strict Single-Timer 60 FPS Backpressure Loop
        SimW->>SimW: executeOneSweep() × sweepsPerFrame
        SimW->>SimW: identifyClusters() + (every 3rd tick) FFT/RG/ACF/F(m)
        SimW-->>UI: FRAME_TICK (spins, localEnergy, flipActivity, clusterIds, analysis?)
        UI->>UI: renderCanvas() + update HUD/plots
        UI->>SimW: requestAnimationFrame → ACK_FRAME (single rafId guard)
        SimW->>SimW: setTimeout(scheduleNextTick, 14ms) (single tickTimer guard)
    end

    UI->>SwpW: RUN_SWEEP (lattice, sizes, T range)
    loop Per (L, T) Point
        SwpW-->>UI: SWEEP_PROGRESS (points[], progress)
    end
    SwpW-->>UI: SWEEP_COMPLETE
```

---

## 2. Strict Single-Loop `ACK_FRAME` Backpressure Protocol

A subtle concurrency hazard in Worker-driven React simulations is **ACK loop multiplication**: if out-of-band commands (`INIT`, `UPDATE_PARAMS`, `SET_SPIN_STATE`, `START`) emit a `FRAME_TICK` and the main thread unconditionally replies `ACK_FRAME`, a naive worker that calls `setTimeout(scheduleNextTick, 14)` on every `ACK_FRAME` will spawn multiple concurrent simulation loops that flood `postMessage` and choke the UI.

Criticality v2 enforces **two orthogonal guards** to guarantee that **at most one tick is ever in flight**:

1. **Worker-Side Single-Timer Guard ([`simulation.worker.ts`](../../web/src/engine/simulation.worker.ts#L59-L73)):**
   - Tracks `tickTimer: ReturnType<typeof setTimeout> | null` and `awaitingAck: boolean`.
   - `cancelPendingTick()` clears any armed timer before rebuilding the simulation, pausing, or stepping.
   - `queueTickAfterDelay(delayMs)` always clears any existing `tickTimer` before scheduling a new one, and `ACK_FRAME` only schedules when `running && tickTimer === null`.
2. **Main-Thread Single-RAF Guard ([`simulationStore.tsx`](../../web/src/store/simulationStore.tsx#L228-L320)):**
   - Stores the pending `requestAnimationFrame` handle in `ackRafRef.current`.
   - Before queuing a new `ACK_FRAME`, cancels any stale `ackRafRef.current` via `cancelAnimationFrame` and cleans it up on React `<StrictMode>` unmount.

---

## 3. Complete Web Worker Message Protocol

### 3.1 Main Thread $\to$ `simulation.worker.ts`

| Message `type` | Payload Type | Worker Behavior |
| :--- | :--- | :--- |
| `INIT` | `SimulationParams` | Builds topology & `SimEngineBuffers`, resets EMA spectral accumulator, emits `GEOMETRY_READY` + initial `FRAME_TICK(forceFullAnalysis=true)`. |
| `START` | *(none)* | Sets `running = true`; schedules tick immediately if `!awaitingAck && tickTimer === null`. |
| `STOP` | *(none)* | Sets `running = false`, calls `cancelPendingTick()`, emits final full-analysis `FRAME_TICK`. |
| `STEP_ONCE` | *(none)* | Pauses loop, runs exactly 1 sweep, emits full-analysis `FRAME_TICK`. |
| `ACK_FRAME` | *(none)* | Clears `awaitingAck = false`; if `running && tickTimer === null`, queues next tick after `14 ms`. |
| `UPDATE_PARAMS` | `Partial<SimulationParams>` | If `lattice`, `L`, or `bc` changed: rebuilds topology & buffers cleanly (preserving `running` state). If `T`, `J`, or `h` changed: resets rolling thermodynamic window & EMA spectral accumulator without restarting the lattice. |
| `SET_SPIN_STATE` | `{ mode: 'random' \| 'up' \| 'down' }` | Resets `spins`, `z2GaugeSign = 1`, `flipActivity = 0`, `stepCount = 0`, and rolling windows. |

### 3.2 `simulation.worker.ts` $\to$ Main Thread

| Message `type` | Payload Schema | Frequency |
| :--- | :--- | :--- |
| `GEOMETRY_READY` | `{ lattice, L, N, Tc, coordsX, coordsY, bondSegments, bondPairs }` | On `INIT` or topology rebuild (`lattice`, `L`, `bc` change). |
| `FRAME_TICK` | `FrameTickPayload` (macroscopic observables, cluster stats, `spins`, `localEnergy`, `flipActivity`, `clusterIds`, and optional `analysis: AnalysisSnapshot`) | Every visual tick (`analysis` populated every 3rd tick and on forced snapshots). |

### 3.3 Main Thread $\leftrightarrow$ `sweep.worker.ts`

| Direction | `type` | Payload Schema |
| :--- | :--- | :--- |
| Main $\to$ Worker | `RUN_SWEEP` | `{ lattice, sizes, bc, J, h, algo, tMin, tMax, nPoints, nTherm, nMeasure }` |
| Main $\to$ Worker | `ABORT_SWEEP` | *(none)* — sets `abortRequested = true`, checked between every temperature point via `setTimeout(0)` yield. |
| Worker $\to$ Main | `SWEEP_PROGRESS` | `{ lattice, L, Tc, points: SweepCurvePoint[], progress: number }` |
| Worker $\to$ Main | `SWEEP_COMPLETE` | *(none)* |

---

## 4. EMA Spectral Accumulator & Rolling Thermodynamic Window

Single-snapshot 2D periodograms $|F(\mathbf{q})|^2$ have 100% exponential speckle noise at every reciprocal-space pixel $\mathbf{q}$. To display crisp, physical diffractograms and smooth $G(r)$ curves in real time:
- [`SpectralAccumulator`](../../web/src/engine/analysis.ts#L41-L55) blends each new connected power spectrum into an exponential moving average with smoothing factor $\alpha = 0.22$:
  $$\overline{S}_t(\mathbf{q}) = (1 - \alpha)\,\overline{S}_{t-1}(\mathbf{q}) + \alpha\, S_t(\mathbf{q})$$
- Any change to $(T, J, h, L, \text{lattice}, \text{bc})$ or spin-state reset immediately clears both the 600-sample rolling thermodynamic buffer (`energyWindow`, `magWindow`) and `SpectralAccumulator` so stale high/low-temperature samples never contaminate the new state point.

---

## 5. Canvas World-to-Screen Coordinate Transform & Hit-Testing

[`LatticeCanvas.tsx`](../../web/src/components/LatticeCanvas.tsx) maintains an imperative transform ref `{ zoom, panX, panY }` and a `stateRef` mirror of the latest React props so pan, zoom, double-click reset, and window resize redraw instantaneously via `requestAnimationFrame(renderCanvas)` even when the simulation is **paused**.

Given bounding box $[x_{\min}, x_{\max}] \times [y_{\min}, y_{\max}]$ of the lattice's unit-length Euclidean coordinates and CSS viewport $(W, H)$:

$$\text{span}_x = \max(1, x_{\max} - x_{\min} + 1.5), \qquad \text{span}_y = \max(1, y_{\max} - y_{\min} + 1.5)$$
$$s = \min\!\left(\frac{0.78\, W}{\text{span}_x}, \; \frac{0.78\, H}{\text{span}_y}\right) \cdot \text{zoom}$$
$$c_x = \frac{W}{2} + \text{pan}_x - \frac{x_{\min} + x_{\max}}{2} s, \qquad c_y = \frac{H}{2} + \text{pan}_y - \frac{y_{\min} + y_{\max}}{2} s$$

- **Forward projection (World $\to$ Screen):** $(X_{\text{scr}}, Y_{\text{scr}}) = (c_x + x_i s, \; c_y + y_i s)$.
- **Inverse projection (Mouse Hover $\to$ Site Hit-Test):** $(x_{\text{world}}, y_{\text{world}}) = \left(\frac{X_{\text{mouse}} - c_x}{s}, \; \frac{Y_{\text{mouse}} - c_y}{s}\right)$, selecting the nearest site $i$ with Euclidean distance $< 0.45$ lattice units.

---

## 6. Cross-Device Window Manager & UI Components

| Component File | Responsibility |
| :--- | :--- |
| [`App.tsx`](../../web/src/App.tsx) | Composes `SimulationProvider`, Layer 0 (`LatticeCanvas`), Layer 1 (`TopTelemetryBar`), Layer 2 (all 6 floating windows), and Layer 3 (`BottomDock`). |
| [`simulationStore.tsx`](../../web/src/store/simulationStore.tsx) | React Context bridging `simulation.worker.ts`, `sweep.worker.ts`, `presets.json` loader, responsive initial window placement (left/right edges leaving center unobstructed), auto-snap to $T_c$ on lattice switch, and window Z-order management. |
| [`FloatingWindow.tsx`](../../web/src/components/FloatingWindow.tsx) | Draggable, resizable, minimizable glassmorphic container built on **Pointer Events** (`onPointerDown` / `pointermove` / `pointerup` with `touchAction: 'none'`) for native mouse, trackpad, and touch-screen support. |
| [`ScientificPlot.tsx`](../../web/src/components/ScientificPlot.tsx) | Dependency-free HiDPI SVG line/scatter plotting component supporting multi-series legends, dashed overlays, custom $y$-axis bounds, and vertical $T_c$ markers. |

---

## 7. Static Build & GitHub Pages CI/CD Pipeline

- **Vite Configuration ([`web/vite.config.ts`](../../web/vite.config.ts)):** Uses `base: './'`, `worker: { format: 'es' }`, and `build: { target: 'es2022' }` so the compiled bundle works at any subpath (including `https://<user>.github.io/Criticality/`).
- **Automated Deployment ([`.github/workflows/deploy-web.yml`](../../.github/workflows/deploy-web.yml)):** Triggered on pushes to `main` / `master` or manual `workflow_dispatch`. Uses Node 20, runs `npm install` and `npm run build` (`tsc -b && vite build`) inside `./web`, uploads `./web/dist` via `actions/upload-pages-artifact@v3`, and publishes via `actions/deploy-pages@v4`.
