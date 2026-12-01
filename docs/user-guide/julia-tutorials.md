# Julia Computational Physics Tutorials (`IsingPhaseSim.jl`)

> **Navigation:** [Documentation Hub](../README.md) · [Interactive Dashboard](../index.html) · **Previous:** [Web Laboratory Manual](./web-laboratory.md) · **Next:** [Statistical Mechanics Theory](../theory/statistical-mechanics.md)

This guide walks through five scientific workflows using the **Julia Research Engine (`IsingPhaseSim.jl`)** in [`src/`](../../src/). All examples can be run directly from the repository root via `julia --project=. --threads=auto`.

> **Interpretation:** Consult [Algorithm and Results Limitations](../theory/limitations.md) before using these examples for quantitative conclusions, especially the Wang–Landau convergence and free-energy normalization caveats.

---

## Tutorial 1: Zero-Allocation Single-Temperature Sampling & Jackknife Error Bars

To eliminate inner-loop heap allocations, always instantiate a reusable [`MCWorkspace`](../../src/montecarlo.jl) once per lattice and pass it into `mc_sweep!`.

```julia
using IsingPhaseSim

# 1. Construct lattice, Hamiltonian, and reusable workspace
L     = 32
lat   = create_lattice("Square", L; bc=Periodic)
Tc    = critical_temperature(lat)          # 2.269185314213022
β     = 1.0 / Tc
model = IsingModel(J=1.0, h=0.0)
ws    = MCWorkspace(nsites(lat), coordination(lat))

# 2. Thermalize using Swendsen-Wang (eliminates critical slowing down)
for _ in 1:500
    mc_sweep!(lat, model, β, :swendsen_wang, ws)
end

# 3. Measure 2,000 samples into ObservableSet
obs = ObservableSet(Tc, nsites(lat); capacity=2000)
for _ in 1:2000
    mc_sweep!(lat, model, β, :swendsen_wang, ws)
    record!(obs, model, lat)
end

# 4. Compute point estimates & Delete-1 Block Jackknife standard errors
e_mean  = mean_energy(obs)
m_mean  = mean_abs_magnetization(obs)
Cv_val  = specific_heat(obs)
chi_val = susceptibility(obs)
U4_val  = binder_cumulant(obs)

# Non-linear Jackknife error for Binder cumulant U4 and Energy
e_err  = jackknife_error(samples -> sum(samples) / length(samples), obs.energy; n_blocks=20)
U4_err = jackknife_error(
    m_sub -> begin
        m2 = sum(x -> x^2, m_sub) / length(m_sub)
        m4 = sum(x -> x^4, m_sub) / length(m_sub)
        1.0 - m4 / (3.0 * m2^2)
    end,
    obs.magnetization;
    n_blocks=20
)

# Integrated autocorrelation time τ_int via Madras-Sokal automatic windowing
tau_m = integrated_autocorrelation_time(obs.abs_magnetization; c_window=5.0)

println("Square L=$L at Tc=$(round(Tc, digits=4)):")
println("  ⟨e⟩   = $(round(e_mean, digits=5)) ± $(round(e_err, digits=5))")
println("  ⟨|m|⟩ = $(round(m_mean, digits=5))")
println("  Cv    = $(round(Cv_val, digits=4))")
println("  χ     = $(round(chi_val, digits=4))")
println("  U₄    = $(round(U4_val, digits=5)) ± $(round(U4_err, digits=5))")
println("  τ_int(|m|) = $(round(tau_m, digits=3)) sweeps")
```

---

## Tutorial 2: Multi-Threaded Temperature Sweeps & Comparing Geometries

[`run_temperature_sweep`](../../src/montecarlo.jl) automatically distributes temperature points across all available Julia threads (`Threads.@threads`), allocating an isolated lattice and `MCWorkspace` per thread for thread safety with zero lock contention.

```julia
using IsingPhaseSim

model = IsingModel(J=1.0, h=0.0)

for lat_name in ["Square", "Triangular", "Honeycomb", "Kagome"]
    tc = critical_temperature(create_lattice(lat_name, 4))
    T_grid = range(0.65 * tc, 1.35 * tc, length=25)

    raw = run_temperature_sweep(
        lat_name, 24, model;
        bc=Periodic,
        algo=:swendsen_wang,
        T_range=T_grid,
        n_therm=300,
        n_measure=600,
        n_skip=1
    )
    res = compute_sweep_results(raw, 24, lat_name)
    idx_peak = argmax(res.Cv)

    println("$lat_name (exact Tc=$(round(tc, digits=4))): " *
            "Cv peak=$(round(res.Cv[idx_peak], digits=3)) at T=$(round(res.T[idx_peak], digits=4))")
end
```

---

## Tutorial 3: Multi-$L$ Finite-Size Scaling (FSS) & Universal Data Collapse

Extract $T_c^*$ via continuous interpolated Binder-cumulant crossings and critical exponent ratios $\beta/\nu$ and $\gamma/\nu$ via log-log regression at $T_c^*$:

```julia
using IsingPhaseSim

model = IsingModel(J=1.0, h=0.0)
sizes = [8, 16, 24, 32]
T_grid = range(2.05, 2.50, length=25)

sweeps = SweepResult[]
for L in sizes
    raw = run_temperature_sweep(
        "Square", L, model;
        algo=:swendsen_wang,
        T_range=T_grid,
        n_therm=400,
        n_measure=1000,
        n_skip=1
    )
    push!(sweeps, compute_sweep_results(raw, L, "Square"))
end

# 1. Extract Tc*, β/ν, γ/ν using continuous interpolation (no discrete argmax bias)
fss = finite_size_scaling(sweeps)
println("Estimated Tc*  = $(round(fss.Tc, digits=4))  (Exact Onsager: 2.2692)")
println("Estimated β/ν  = $(round(fss.beta_nu, digits=4))  (Exact 2D Ising: 0.1250)")
println("Estimated γ/ν  = $(round(fss.gamma_nu, digits=4))  (Exact 2D Ising: 1.7500)")

# 2. Generate rescaled data-collapse coordinates (x, y_m, y_chi)
collapsed = universal_data_collapse(
    sweeps;
    Tc=fss.Tc,
    beta_nu=0.125,
    gamma_nu=1.75,
    nu=1.0
)
for curve in collapsed
    println("L=$(curve.L): rescaled x ∈ [$(round(minimum(curve.x), digits=2)), $(round(maximum(curve.x), digits=2))]")
end
```

---

## Tutorial 4: Wang-Landau Density of States & Canonical Reweighting

Rather than simulating one temperature at a time, [`wang_landau_simulation`](../../src/montecarlo.jl) estimates the logarithmic bond-energy density of states $\ln g(E)$ and returns a closure `wl.reweight(T)` that estimates zero-field canonical energy and heat capacity using log-sum-exp stabilization. Accuracy depends on convergence and energy coverage; its free energy has an arbitrary normalization. See the [Wang–Landau limitations](../theory/limitations.md#24-wanglandau-different-target-and-restricted-energy-model).

```julia
using IsingPhaseSim

lat   = create_lattice("Square", 12; bc=Periodic)
model = IsingModel(J=1.0, h=0.0)

wl = wang_landau_simulation(
    lat, model;
    max_sweeps=6000,
    flatness_criterion=0.80,
    min_ln_f=1e-5
)

println("Visited energy bins: ", length(wl.E_values), " | Final ln(f): ", wl.ln_f_final)

# Reweight across a dense continuous temperature grid instantaneously
for T in [1.5, 2.0, 2.2692, 2.5, 3.5]
    th = wl.reweight(T)
    println("T=$(lpad(T, 6)): ⟨e⟩=$(round(th.E, digits=4)), Cv=$(round(th.Cv, digits=4)), F/N=$(round(th.F, digits=4))")
end
```

---

## Tutorial 5: Spectral Structure Factor $S(\mathbf{q})$, Block-Spin RG & Custom Web Presets

### 5.1 2D Structure Factor & Block-Spin RG Tower
```julia
using IsingPhaseSim

lat = create_lattice("Square", 64; bc=Periodic)
model = IsingModel(J=1.0, h=0.0)
ws = MCWorkspace(nsites(lat), coordination(lat))
Tc = critical_temperature(lat)

for _ in 1:300
    mc_sweep!(lat, model, 1.0 / Tc, :swendsen_wang, ws)
end

# 2D static structure factor centered at k=(0,0)
Sq = structure_factor_2d(lat)             # 64×64 Matrix{Float64}
G  = spatial_correlation(lat; connected=true)
xi = correlation_length(lat)

# Kadanoff 2×2 majority-rule decimation: 64 -> 32 -> 16 -> 8
rg = block_spin_rg(lat; max_steps=3)
for (k, g1) in enumerate(rg.nn_correlations)
    L_k = size(rg.levels[k], 1)
    println("RG step $(k-1) ($(L_k)×$(L_k)): G^(k)(1) = $(round(g1, digits=4))")
end
```

### 5.2 Parallel Tempering Across a Temperature Ladder
For frustrated systems (e.g., antiferromagnetic `Triangular` or `Kagome` with $J = -1.0$) where cluster algorithms cannot form unfrustrated Fortuin-Kasteleyn bonds:

```julia
using IsingPhaseSim

model = IsingModel(J=-1.0, h=0.0)
T_ladder = [0.4, 0.7, 1.1, 1.6, 2.3, 3.2]
betas    = 1.0 ./ T_ladder
replicas = [create_lattice("Kagome", 12; bc=Periodic) for _ in T_ladder]

total_swaps = 0
for step in 1:500
    total_swaps += parallel_tempering_step!(
        replicas, model, betas;
        base_algo=:metropolis,
        parity=step
    )
end
println("Total accepted replica exchanges: $total_swaps")
```

### 5.3 Exporting High-Precision Web Presets
Run [`scripts/generate_web_presets.jl`](../../scripts/generate_web_presets.jl) to regenerate the JSON curves consumed by the Web Laboratory's `Thermodynamics` and `FSS & Collapse` windows:

```bash
julia --project=. --threads=auto scripts/generate_web_presets.jl
```

---

## Related Documentation
- **Exact Formulas & Proofs:** [Statistical Mechanics Theory](../theory/statistical-mechanics.md) · [Algorithms & Estimators](../theory/algorithms-and-estimators.md)
- **Full Signatures:** [Complete Julia & TypeScript API Reference](../api/reference.md)
- **Adding Custom Kernels/Lattices:** [Developer Continuation Handbook](../contributing/developer-handbook.md)
