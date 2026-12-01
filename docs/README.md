# Criticality v2 — Documentation

> **Document Reader:** Open [`docs/index.html`](./index.html) (served over HTTP, e.g. `python3 -m http.server 8000`) for the clean, Google Docs–style documentation reader with a live outline sidebar, search, KaTeX math, Mermaid diagrams, and print-ready formatting.

Welcome to the central knowledge hub for **Criticality v2** (`IsingPhaseSim.jl` + `Criticality Web`) — a dual-runtime statistical mechanics, Markov Chain Monte Carlo (MCMC), and Renormalization Group laboratory.

---

## 1. Choose Your Track (Role-Based Pathways)

| Who Are You? | Start Here | Then Read | Goal |
| :--- | :--- | :--- | :--- |
| **Public User / Student** | [Quickstart Guide](./user-guide/quickstart.md) | [Web Laboratory Manual](./user-guide/web-laboratory.md) | Launch the 60 FPS browser lab, explore 4 color modes & 6 analytical windows, run guided criticality experiments. |
| **Computational Physicist / Researcher** | [Julia Tutorials](./user-guide/julia-tutorials.md) | [Statistical Mechanics Theory](./theory/statistical-mechanics.md) $\to$ [Algorithms & Estimators](./theory/algorithms-and-estimators.md) | Run multi-threaded Julia sweeps, extract $T_c$ & critical exponents via Binder crossing + Jackknife, inspect exact proofs. |
| **Performance / Systems Engineer** | [Systems & Optimization](./architecture/engineering-and-optimization.md) | [Web Worker & UI Architecture](./architecture/web-worker-and-ui.md) | Inspect contiguous `Matrix{Int32}` / `Int32Array` cache layouts, zero-alloc workspaces, LUTs, hybrid arbitrary-$L$ FFT, and single-timer `ACK_FRAME` pacing. |
| **Returning Maintainer ("Pick Up Cold")** | [Developer Continuation Handbook](./contributing/developer-handbook.md) | [Complete API Reference](./api/reference.md) | See the full repo map, run the 4,806-test verification gate, review critical invariants, and follow extension cookbooks. |

---

## 2. Smart Contextual Routing ("I Want To...")

| What I Want To Do | Primary Documentation | Source Files Involved |
| :--- | :--- | :--- |
| **Launch the Web Lab on my tablet / LAN** | [Quickstart — Track A](./user-guide/quickstart.md#track-a--running-the-interactive-web-laboratory-no-julia-required) | [`web/package.json`](../web/package.json), [`web/vite.config.ts`](../web/vite.config.ts) |
| **Understand what the 4 canvas color modes show** | [Web Lab — Color Modes](./user-guide/web-laboratory.md#2-the-four-live-canvas-color-modes) | [`web/src/components/LatticeCanvas.tsx`](../web/src/components/LatticeCanvas.tsx) |
| **Verify exact analytical $T_c$ & universality exponents** | [Statistical Mechanics — Sec. 2 & 3](./theory/statistical-mechanics.md#2-lattice-geometries-chromatic-partitions--exact-critical-temperatures) | [`src/lattices.jl`](../src/lattices.jl), [`web/src/engine/types.ts`](../web/src/engine/types.ts) |
| **Understand algorithm trade-offs, discrepancies & known limitations** | [Algorithm and Results Limitations](./theory/limitations.md) | [`src/montecarlo.jl`](../src/montecarlo.jl), [`web/src/engine/`](../web/src/engine/) |
| **Check the Wolff $h \neq 0$ & Swendsen-Wang proofs** | [Algorithms — Sec. 3](./theory/algorithms-and-estimators.md#3-non-local-cluster-algorithms-z_textdyn-approx-025) | [`src/montecarlo.jl`](../src/montecarlo.jl), [`web/src/engine/algorithms.ts`](../web/src/engine/algorithms.ts) |
| **Understand why $\mathbb{Z}_2$ gauge stabilization stops canvas strobing** | [Algorithms — Sec. 3.1](./theory/algorithms-and-estimators.md#exact-mathbbz_2-gauge-stabilization-web-live-canvas) | [`web/src/engine/algorithms.ts`](../web/src/engine/algorithms.ts), [`web/src/engine/simulation.worker.ts`](../web/src/engine/simulation.worker.ts) |
| **Inspect arbitrary-$L$ FFT, $S(\mathbf{q})$, $G(r)$ & $\xi_{2\text{nd}}$** | [Algorithms — Sec. 5.2–5.3](./theory/algorithms-and-estimators.md#52-exact-arbitrary-l-2d-fourier-transform-connected-smathbfq--wiener-khinchin-gr) | [`web/src/engine/fft.ts`](../web/src/engine/fft.ts), [`web/src/engine/analysis.ts`](../web/src/engine/analysis.ts), [`src/analysis.jl`](../src/analysis.jl) |
| **Debug or extend Web Worker `postMessage` pacing** | [Web Worker & UI — Sec. 2 & 3](./architecture/web-worker-and-ui.md#2-strict-single-loop-ack_frame-backpressure-protocol) | [`web/src/engine/simulation.worker.ts`](../web/src/engine/simulation.worker.ts), [`web/src/store/simulationStore.tsx`](../web/src/store/simulationStore.tsx) |
| **Run multi-$L$ FSS sweeps & regenerate `presets.json`** | [Julia Tutorials — Tutorials 3 & 5](./user-guide/julia-tutorials.md#tutorial-3-multi-l-finite-size-scaling-fss--universal-data-collapse) | [`scripts/generate_web_presets.jl`](../scripts/generate_web_presets.jl), [`web/public/data/presets/presets.json`](../web/public/data/presets/presets.json) |
| **Add a new lattice, MC algorithm, or floating window** | [Developer Handbook — Cookbooks](./contributing/developer-handbook.md#3-step-by-step-extension-cookbooks) | [`src/lattices.jl`](../src/lattices.jl), [`src/montecarlo.jl`](../src/montecarlo.jl), [`web/src/`](../web/src/) |
| **Look up an exact Julia or TypeScript function signature** | [Complete API Reference](./api/reference.md) | [`src/IsingPhaseSim.jl`](../src/IsingPhaseSim.jl), [`web/src/engine/types.ts`](../web/src/engine/types.ts) |
| **Review historical v1 bugs (`BUG-01`..`BUG-10`)** | [`BUG_REPORT_v1.md`](../BUG_REPORT_v1.md) & [`REPORT_v1.md`](../REPORT_v1.md) | Historical baseline dossiers |

---

## 3. Documentation Knowledge Graph

```mermaid
flowchart LR
    Hub["docs/README.md\n& docs/index.html"]

    subgraph Users["User & Research Guides"]
        QS["quickstart.md\nSetup & CLI"]
        WL["web-laboratory.md\nCanvas & 6 Windows"]
        JT["julia-tutorials.md\n5 Reproducible Workflows"]
    end

    subgraph Theory["Theory & Algorithms"]
        SM["statistical-mechanics.md\nExact Tc, FSS, Frustration, RG"]
        AE["algorithms-and-estimators.md\n7 MC Kernels, FFT, ξ, τ_int, JK"]
    end

    subgraph Arch["Architecture & Engineering"]
        EO["engineering-and-optimization.md\nCache Layouts, LUTs, O(|C|) Wolff"]
        WW["web-worker-and-ui.md\n3-Thread ACK Protocol & Canvas"]
    end

    subgraph Dev["Reference & Continuity"]
        API["api/reference.md\nFull Julia + TS API"]
        HB["contributing/developer-handbook.md\nRepo Map, Tests, Cookbooks"]
    end

    Hub --> QS --> WL
    Hub --> JT --> SM --> AE
    Hub --> EO --> WW
    Hub --> API --> HB
    AE -.-> EO
    WW -.-> API
```

---

## 4. Complete Document Catalog

| Section | Document | Audience | Est. Read | Status |
| :--- | :--- | :--- | :---: | :---: |
| **User Guide** | [`user-guide/quickstart.md`](./user-guide/quickstart.md) | Public Users, Researchers | 5 min | Verified v2.0 |
| **User Guide** | [`user-guide/web-laboratory.md`](./user-guide/web-laboratory.md) | Public Users, Educators | 10 min | Verified v2.0 |
| **User Guide** | [`user-guide/julia-tutorials.md`](./user-guide/julia-tutorials.md) | Researchers, Julia Devs | 12 min | Verified v2.0 |
| **Theory** | [`theory/statistical-mechanics.md`](./theory/statistical-mechanics.md) | Physicists, Students | 15 min | Mathematically Verified |
| **Theory** | [`theory/algorithms-and-estimators.md`](./theory/algorithms-and-estimators.md) | Physicists, Algorithm Devs | 18 min | See limitations |
| **Limitations** | [`theory/limitations.md`](./theory/limitations.md) | All Users | 12 min | Implementation cautions |
| **Architecture** | [`architecture/engineering-and-optimization.md`](./architecture/engineering-and-optimization.md) | Performance / Core Devs | 12 min | Synced w/ Codebase |
| **Architecture** | [`architecture/web-worker-and-ui.md`](./architecture/web-worker-and-ui.md) | Frontend / Systems Devs | 12 min | Synced w/ Codebase |
| **API Reference** | [`api/reference.md`](./api/reference.md) | All Developers | Reference | 100% Export Coverage |
| **Contributing** | [`contributing/developer-handbook.md`](./contributing/developer-handbook.md) | Maintainers, Contributors | 12 min | 4,806 Tests Documented |
| **Historical** | [`../REPORT_v1.md`](../REPORT_v1.md) · [`../BUG_REPORT_v1.md`](../BUG_REPORT_v1.md) · [`../ARCHITECTURE_v2.md`](../ARCHITECTURE_v2.md) · [`../TECHNICAL_MANUAL_v2.md`](../TECHNICAL_MANUAL_v2.md) | Auditors, Maintainers | Archive | Preserved |
