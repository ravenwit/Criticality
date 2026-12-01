# Algorithm and Results Limitations

> **Navigation:** [Documentation Hub](../README.md) · [Algorithms & Estimators](./algorithms-and-estimators.md) · [Web Laboratory](../user-guide/web-laboratory.md) · [Julia Tutorials](../user-guide/julia-tutorials.md)

This document explains when Criticality's results should be treated cautiously and where the current implementation differs from the idealized algorithms. It applies to the code in this checkout; it is not a claim that every limitation is inherent to the underlying method. In case of conflict, use these cautions when interpreting stronger claims elsewhere in the documentation.

## 1. First: what can be compared?

The model has energy $H=-J\sum_{\langle ij\rangle}s_i s_j-h\sum_i s_i$, with $s_i=\pm1$ and $k_B=1$. For a fixed model and $T>0$, compatible equilibrium samplers aim to reproduce probabilities proportional to $e^{-H/T}$. **They do not produce the same spin configurations or the same time series.** With adequate equilibration and sampling, their estimates of the *same equilibrium observable* should agree within reliable statistical uncertainty.

A screenshot, a single displayed number, or an equal number of named “sweeps” is not a sufficient comparison. Cluster algorithms generally do not model the same local dynamics as single-spin updates; Monte Carlo time is not automatically physical time. Wang–Landau's live trajectory is not an ordinary fixed-temperature canonical sample at all.

### General method trade-offs

| Method | Useful for | Main limitations |
| :--- | :--- | :--- |
| Metropolis | Simple baseline, local updates, fields and frustration | Slow mixing near criticality or across low-temperature barriers; $N$ random attempts do not visit every site once. |
| Glauber | Local stochastic spin-flip dynamics | Local slowing and barriers; a different update rule and dynamics from Metropolis. |
| Checkerboard heat-bath | Regular color-group updates, with potential for parallelism | Still local; requires a valid coloring; this implementation visits groups and sites sequentially. |
| Wolff | Collective equilibrium sampling, especially suitable zero-field ferromagnets near criticality | A cluster step is not a local sweep; clusters can be small at high $T$ or field-rejected; frustration needs special handling. |
| Swendsen–Wang | Collective multi-cluster sampling for suitable models | Full-lattice cluster construction has overhead; field and antiferromagnetic cases require care. |
| Parallel tempering | Helping replicas cross barriers using temperature exchange | Multiple replicas cost more; poor ladder overlap or inadequate round trips can leave mixing slow. |
| Wang–Landau | Estimating density of states and reweighting energy observables | Difficult convergence and coverage; an adaptive noncanonical trajectory; current implementation has important field and normalization limitations. |

**Safety rule:** the information below highlights identifiable concerns, not a proof that every other parameter combination or output is correct. For quantitative conclusions, validate against independent calculations and small-system exact enumeration.

## 2. Algorithm-specific implementation limitations

### 2.1 Cluster fallbacks and antiferromagnetic fields

In both [`src/montecarlo.jl`](../../src/montecarlo.jl) and [`web/src/engine/algorithms.ts`](../../web/src/engine/algorithms.ts), the Wolff and Swendsen–Wang kernels fall back to Metropolis when $J=0$, or when $J<0$ and the lattice is marked non-bipartite. Triangular and kagome lattices are marked non-bipartite; periodic square and cubic lattices of odd $L$ are also non-bipartite. The Julia Wolff fallback performs **one Metropolis attempt** per call; the browser Wolff fallback performs a **Metropolis sweep** per cluster-step call. A cluster label in the interface does not guarantee a cluster update ran.

For **$J<0$, bipartite lattice, and $h\ne0$**, the Swendsen–Wang implementations choose cluster flips with probability $1/2$ without incorporating the field. That is not the required field-dependent conditional distribution. **Do not rely on that combination for equilibrium results**; use a local sampler and validate it. The live and background workers dispatch differently; see [Section 3](#3-browser-versus-julia-and-browser-worker-differences).

The Wolff field check can reject an entire cluster. At strong field, frequent rejections may make it inefficient. `wolff_step!`'s docstring says it returns zero on rejection, but the current Julia code returns the proposed cluster length after reverting it; do not interpret this return value alone as the number of spins actually flipped.

### 2.2 Wolff sweep size and adaptive scheduling

In Julia, `wolff_sweep!` performs **one** cluster update, which may touch far fewer than $N$ sites. In the browser, `wolffSweep` chooses a number of cluster steps from a moving average of previous cluster sizes, capped at 64. The cap means it does not guarantee approximately $N$ spin visits, particularly when clusters are small. Equal Julia and browser sweep counts are therefore neither equal work nor necessarily equal statistical information.

The browser chooses the count before each group of steps, avoiding a within-group “stop as soon as enough spins were visited” rule. However, the count depends on the chain's prior history; that fact alone does **not** establish unbiased sampling at group boundaries. Validate browser estimates against a fixed-step sampler, especially for precision work. Relevant functions: `wolff_sweep!` and `wolffSweep` in the files above.

### 2.3 Parallel tempering

The live browser method runs six Metropolis replicas at fixed inverse-temperature ratios `[1.45, 1.2, 1.0, 0.82, 0.65, 0.5]` times the selected inverse temperature. This fixed ladder is not automatically appropriate for every size or model; if neighboring energy distributions barely overlap, exchanges may be rare and the method may not improve mixing. The displayed replica is at the selected temperature, not an average across temperatures.

Julia's `parallel_tempering_step!` takes explicit replicas and inverse temperatures and makes one round of local updates and adjacent exchanges. Its `parity` defaults to `1`; callers should alternate parity across calls if they want to attempt both sets of adjacent pairs. Assess swap rates, replica round trips, equilibration and effective samples, not swap acceptance alone.

In the browser, replicas are retained in engine buffers across ordinary parameter or algorithm changes; they are not reinitialized merely because $T$, $J$, $h$, or the selected algorithm changes. Re-equilibrate all replicas after changes. For a clean comparison, rebuild the lattice by changing its size or geometry and then restoring the desired settings; reset the starting state and warm up again. See `parallelTemperingSweep` and `UPDATE_PARAMS` in [`simulation.worker.ts`](../../web/src/engine/simulation.worker.ts).

### 2.4 Wang–Landau: different target and restricted energy model

The Julia and browser implementations estimate a density of states indexed by the **bond sum**, not the full energy including $hM$. They reweight using $E=-J\sum_{\langle ij\rangle}s_i s_j$ and do not include the field term. Use the current implementation for **$h=0$**; it cannot provide general finite-field canonical thermodynamics from this one-dimensional density alone.

Further cautions:

- The walk changes its density-of-states estimate during sampling and is not a canonical trajectory at the selected temperature. Browser rolling $C_v$, $\chi$, $U_4$, magnetization histograms, etc. computed directly from that trajectory are **not ordinary fixed-$T$ equilibrium estimates**. Compare a converged *reweighted* energy or heat capacity instead.
- Histogram flatness is checked only among **visited** bins. A flat visited histogram does not prove that every accessible and thermodynamically relevant energy was discovered, or that the estimated density is accurate. Long trapping within an energy level can also conceal poor exploration.
- Julia can stop at `max_sweeps` before `min_ln_f` is reached. Inspect `ln_f_final`, extend the run and compare independent estimates. A small modification factor alone is not proof of convergence.
- $\ln g$ is shifted by an arbitrary additive constant. Energy and heat-capacity reweighting do not depend on this constant, but the returned free energy has an arbitrary normalization. A shift $\ln g\to\ln g+c$ shifts $F/N$ by $-Tc/N$; do not interpret the result as an absolute free energy or blindly compare relative values across temperatures without normalizing $g$.
- Reweighting is reliable only where the sampled density of states is accurate and covers the energies that matter at the requested temperature. A one-dimensional energy density alone is insufficient for general magnetization observables; those need additional data, such as a joint $g(E,M)$ or conditional measurements.
- In the browser, reweighting substitutes `J=1` when the selected `J` is zero; the displayed reweighted curve is therefore **not** the physical $J=0$ result. Julia instead multiplies by the supplied `J`.
- The browser retains Wang–Landau buffers across ordinary parameter changes and switching away from and back to the algorithm. Rebuild the lattice for a fresh estimate rather than assuming an algorithm switch or a spin reset cleared the density-of-states state.

See `wang_landau_simulation` in [`src/montecarlo.jl`](../../src/montecarlo.jl) and `wangLandauSweep` in [`web/src/engine/algorithms.ts`](../../web/src/engine/algorithms.ts). Reweighting is an estimate derived from an estimated density of states, not automatically “exact” merely because the weighted sum is evaluated directly.

## 3. Browser versus Julia and browser-worker differences

### 3.1 Live worker versus background temperature sweep

The browser's [live worker](../../web/src/engine/simulation.worker.ts) dispatches all seven selectable algorithms. Its separate [background sweep worker](../../web/src/engine/sweep.worker.ts) has a narrower dispatch:

| Selection and settings | Background sweep actually uses |
| :--- | :--- |
| Wolff with $J>0$ and $h=0$ | Wolff |
| Swendsen–Wang with $J>0$ | Swendsen–Wang |
| Checkerboard or Glauber | Selected local method |
| Parallel tempering or Wang–Landau | Metropolis |
| Wolff or Swendsen–Wang outside the conditions above | Metropolis |
| Metropolis | Metropolis |

Consequently, selecting an algorithm for the live canvas does **not** guarantee that a background phase curve uses it. The background worker also carries its configuration from one temperature point to the next, while Julia's `run_temperature_sweep` constructs a fresh lattice for each temperature. Different initialization and warm-up histories can matter if equilibration is inadequate. Julia's unified `mc_sweep!` dispatches the five ordinary methods; parallel tempering and Wang–Landau use separate APIs.

### 3.2 Rolling statistics and changing settings

The browser records at most **600 snapshots** in its rolling energy and magnetization windows. A snapshot is normally recorded after the configured number of sweeps per visual frame, not after every attempted spin flip. These are short, correlated windows, not a substitute for long independent measurements and uncertainty estimates.

Changing $T$, $J$, or $h$ clears the rolling window, but **changing the algorithm alone does not**. Old and new samples may be mixed temporarily; starting from the current configuration also does not establish equilibrium under a new rule. After a change, warm up, allow the old window to be replaced, and check independent starts. A spin-state reset clears rolling statistics but does not necessarily clear the replica or Wang–Landau buffers.

### 3.3 Display sign convention and changes of field

For some large ferromagnetic cluster flips at $h=0$, the browser globally inverts the stored spins to reduce screen strobing and tracks `z2GaugeSign` for recorded signed magnetization. Thus the displayed colors can use a globally inverted representation relative to the tracked signed configuration. At zero field, energy and even spin observables are invariant under global inversion.

Do not assume this convention is harmless when changing to a nonzero field: subsequent updates and `computeMacroscopicState` use stored spins and the new field, while the sign tracker is not reset by a field change. For a clean field experiment, rebuild or reset the spin state, then re-equilibrate. Rebuild rather than just reset when you also need to clear parallel-tempering or Wang–Landau buffers. See `wolffStep`, `swendsenWangSweep`, and `emitSnapshot` in the browser engine.

### 3.4 Reference curves and reproducibility

The web interface can display precomputed Julia preset curves as well as live sweep data; check the selected data source and its model parameters before comparing it with the live lattice. A visual reference curve is not an independent measurement of the current run. The live and sweep workers also use separate deterministic PRNG instances; a change in algorithm changes random-number consumption. Equal initial settings do not imply matching trajectories or independent runs. See [`simulationStore.tsx`](../../web/src/store/simulationStore.tsx), [`simulation.worker.ts`](../../web/src/engine/simulation.worker.ts), and [`sweep.worker.ts`](../../web/src/engine/sweep.worker.ts).

## 4. Observable and analysis limitations

### 4.1 Signed versus absolute magnetization and susceptibility

$m=M/N$ and $|m|$ answer different questions. In a finite zero-field ferromagnet, a well-mixed ensemble has $\langle m\rangle=0$ by symmetry even below the transition, while $\langle|m|\rangle$ can be large. A local sampler trapped in one orientation may show a nonzero short-run $\langle m\rangle$; a cluster sampler may switch orientations frequently.

The repository computes susceptibility as

$$\chi_{|m|}=\beta N\big(\langle m^2\rangle-\langle|m|\rangle^2\big).$$

This differs from the finite-system linear-response expression $\chi_{\mathrm{response}}=\beta N(\langle m^2\rangle-\langle m\rangle^2)$. Check the definition before comparing figures or external references. See [`src/observables.jl`](../../src/observables.jl) and [`simulation.worker.ts`](../../web/src/engine/simulation.worker.ts).

For antiferromagnets, uniform magnetization is often not the appropriate order parameter; a staggered or other lattice-specific order parameter may be needed. A low $|m|$ does not by itself mean an antiferromagnet is disordered.

### 4.2 Correlations, finite size, and cluster labels

- A finite lattice rounds and shifts features such as susceptibility peaks. The displayed analytical $T_c$ references describe particular infinite, zero-field ferromagnetic models; do not apply them uncritically to nonzero fields, frustrated antiferromagnets, or a finite-size peak.
- Correlation-length formulas and Fourier modes involve assumptions about geometry, boundary conditions, connected versus unconnected correlations and the order parameter. For example, Julia's `spatial_correlation` uses periodic correlations even for an open lattice; its unit-cell averaging on multi-site lattices and the browser's analysis choices also affect interpretation. Check the actual estimator before comparing $\xi$ across paths or models. See [`src/analysis.jl`](../../src/analysis.jl) and [`web/src/engine/analysis.ts`](../../web/src/engine/analysis.ts).
- The cluster-labeling functions use an equal-spin condition for their geometric/FK labeling. Do not assume these labels represent the satisfied-bond clusters of an antiferromagnet. Geometric domains and stochastic FK clusters are different constructions.
- The Julia and browser spanning checks use coordinate bounding extents. On a periodic lattice, touching opposite coordinate edges is not by itself a rigorous torus-wrapping test. Treat the indicator as a visualization heuristic, not proof of topological percolation. See `identify_clusters` and `identifyClusters`.

### 4.3 Uncertainty and autocorrelation

Nearby Monte Carlo measurements are correlated. With $\tau_{\rm int}=\tfrac12+\sum_{t\ge1}\rho(t)$, a rough effective sample count is $N_{\rm eff}\approx N_{\rm samples}/(2\tau_{\rm int})$ when the assumptions and time units are appropriate. $\tau_{\rm int}$ is observable-dependent; a short or poorly mixed run may give an unreliable estimate. In this code the estimator stops when the measured correlation becomes nonpositive as well as applying a window rule, so oscillatory or noisy series deserve special care.

Block-jackknife uncertainties require enough sufficiently long blocks relative to the relevant correlations. The Julia `jackknife_error` helper uses equal-sized blocks, discards any remainder, and returns `0.0` when fewer than two blocks can be formed. Zero in that case is **not evidence of zero uncertainty**. See [`src/observables.jl`](../../src/observables.jl).

## 5. A practical comparison checklist

1. Record lattice, $L$ and number of spins, boundary condition, $J$, $h$, $T$, algorithm, runtime, seed where controllable, warm-up and measurement schedule. On honeycomb $N=2L^2$ and on kagome $N=3L^2$.
2. Verify the **actual execution path**, including browser background-sweep and cluster fallbacks. Exclude the known invalid antiferromagnetic Swendsen–Wang field case.
3. Start independent runs from ordered and random configurations. Discard warm-up; check that results do not depend strongly on the start or run length.
4. Compare the same observable and estimator: for example $\langle e\rangle$ and $\langle|m|\rangle$, not a snapshot or $\langle m\rangle$ against $\langle|m|\rangle$.
5. Estimate correlation-aware errors using long blocks and independent runs. Compare differences against the combined uncertainty, not against numerical precision alone.
6. Compare effective samples per wall-clock time, not equal sweep counts. Report the relevant observable and sampling interval.
7. For parallel tempering, inspect exchange and round-trip behavior. For Wang–Landau, check energy coverage and convergence and compare **reweighted**, zero-field observables.
8. Verify small cases by exact enumeration where feasible, and test sensitivity to size, boundary conditions, initialization, and run length. Persistent differences warrant investigation rather than choosing the visually preferred result.

These checks reduce risk; they do not turn a finite simulation or approximate density-of-states estimate into an exact answer.
