# Criticality v2 — `IsingPhaseSim.jl` & Interactive Web Criticality Laboratory

A dual-runtime computational statistical mechanics and critical phenomena platform pairing a **zero-allocation, multi-threaded Julia research engine (`IsingPhaseSim.jl`)** with a **zero-server, 60 FPS TypeScript + React + Web Worker interactive browser laboratory (`web/`)** deployable to GitHub Pages.

---

## Documentation Dashboard & Portal

Start from the **Smart Contextual Documentation Hub**—designed like modern scientific software packages (Qiskit / NumPy / SciML) for both **public users & researchers** and **developers picking up the codebase cold**:

- **Documentation Hub:** [`docs/README.md`](./docs/README.md) *(Role-based tracks, quick lookup matrix, and knowledge graph)*
- **Document Reader:** [`docs/index.html`](./docs/index.html) *(Clean Google Docs–style reader with document tabs, live outline, search, KaTeX equations, Mermaid diagrams, and print-ready layout)*

### Direct Section Links

| Category | Document | Focus |
| :--- | :--- | :--- |
| **User Guide** | [`docs/user-guide/quickstart.md`](./docs/user-guide/quickstart.md) | Installation, local & LAN Web Lab setup, Julia REPL & test suite. |
| **User Guide** | [`docs/user-guide/web-laboratory.md`](./docs/user-guide/web-laboratory.md) | 2D Canvas, 4 color modes, bond layer, 6 floating windows & guided experiments. |
| **User Guide** | [`docs/user-guide/julia-tutorials.md`](./docs/user-guide/julia-tutorials.md) | 5 reproducible Julia computational physics workflows + `presets.json` export. |
| **Theory** | [`docs/theory/statistical-mechanics.md`](./docs/theory/statistical-mechanics.md) | Exact Hamiltonians, Kramers-Wannier $T_c$, critical exponents, FSS, frustration & RG. |
| **Theory** | [`docs/theory/algorithms-and-estimators.md`](./docs/theory/algorithms-and-estimators.md) | MC algorithms, cluster identification, FFT, correlations & Jackknife. |
| **Limitations** | [`docs/theory/limitations.md`](./docs/theory/limitations.md) | Algorithm trade-offs, implementation caveats, and how to compare results safely. |
| **Architecture** | [`docs/architecture/engineering-and-optimization.md`](./docs/architecture/engineering-and-optimization.md) | Cache-line layouts (`Matrix{Int32}` / `Int32Array`), zero-alloc workspaces, LUTs, $\mathcal{O}(\lvert C\rvert)$ Wolff & hybrid FFT. |
| **Architecture** | [`docs/architecture/web-worker-and-ui.md`](./docs/architecture/web-worker-and-ui.md) | 3-thread Web Worker topology, strict single-timer `ACK_FRAME` backpressure, Canvas math & GH Pages CI/CD. |
| **API Reference** | [`docs/api/reference.md`](./docs/api/reference.md) | Complete symbol & signature reference for `IsingPhaseSim.jl` and `web/src/`. |
| **Developer** | [`docs/contributing/developer-handbook.md`](./docs/contributing/developer-handbook.md) | Annotated repo map, 4,806-test verification gates, extension cookbooks, invariants & roadmap. |

---

## Quick Start

### 1. Standalone Interactive Web Laboratory (`web/`)
```bash
cd web
npm install
npm run dev                  # Local: http://localhost:5173/
npm run dev -- --host 0.0.0.0 # Expose to tablets/phones on LAN
npm run build                # Strict tsc -b + static GitHub Pages bundle (web/dist/)
```

### 2. Julia Research Engine (`IsingPhaseSim.jl`)
```bash
# Run full verification suite (4,806 / 4,806 assertions)
julia --project=. test/runtests.jl

# Regenerate multi-L Swendsen-Wang presets for the Web Lab
julia --project=. --threads=auto scripts/generate_web_presets.jl
```

---

## Historical Dossiers
- [`TECHNICAL_MANUAL_v2.md`](./TECHNICAL_MANUAL_v2.md) — Condensed single-file v2 manual.
- [`ARCHITECTURE_v2.md`](./ARCHITECTURE_v2.md) — Original v2 architectural blueprint & decision log.
- [`BUG_REPORT_v1.md`](./BUG_REPORT_v1.md) & [`REPORT_v1.md`](./REPORT_v1.md) — v1 baseline audit and root-cause analysis of `BUG-01` through `BUG-10`.
