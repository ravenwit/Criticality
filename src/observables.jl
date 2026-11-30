# ============================================================================
# Observables (v2) — Physical Measurements, Derived Quantities, Jackknife
#                    Error Estimation, and Free Energy Landscape
# ============================================================================

"""
Container for time-series observable data from a simulation.
All values are per-spin (intensive quantities).
"""
mutable struct ObservableSet
    energy::Vector{Float64}
    magnetization::Vector{Float64}
    abs_magnetization::Vector{Float64}
    energy_sq::Vector{Float64}
    mag_sq::Vector{Float64}
    mag_fourth::Vector{Float64}
    temperature::Float64
    nsites::Int

    function ObservableSet(T::Float64, N::Int; capacity::Int=1000)
        new(
            sizehint!(Float64[], capacity),
            sizehint!(Float64[], capacity),
            sizehint!(Float64[], capacity),
            sizehint!(Float64[], capacity),
            sizehint!(Float64[], capacity),
            sizehint!(Float64[], capacity),
            T, N
        )
    end
end

"""Record a measurement from the current lattice state."""
function record!(obs::ObservableSet, model::IsingModel, lat::AbstractLattice)
    N = obs.nsites
    e = energy(model, lat) / N
    m = Float64(magnetization(lat)) / N
    push!(obs.energy, e)
    push!(obs.magnetization, m)
    push!(obs.abs_magnetization, abs(m))
    push!(obs.energy_sq, e^2)
    push!(obs.mag_sq, m^2)
    push!(obs.mag_fourth, m^4)
    nothing
end

"""Number of measurements taken."""
nsamples(obs::ObservableSet) = length(obs.energy)

# ── Derived thermodynamic quantities ────────────────────────────────────────

"""Mean energy per spin ⟨e⟩."""
mean_energy(obs::ObservableSet) = mean(obs.energy)

"""Mean absolute magnetization per spin ⟨|m|⟩."""
mean_abs_magnetization(obs::ObservableSet) = mean(obs.abs_magnetization)

"""Mean magnetization per spin ⟨m⟩."""
mean_magnetization(obs::ObservableSet) = mean(obs.magnetization)

"""
Specific heat per spin: Cᵥ = β²N(⟨e²⟩ - ⟨e⟩²)
"""
function specific_heat(obs::ObservableSet)
    β = 1.0 / obs.temperature
    N = obs.nsites
    e_mean = mean(obs.energy)
    e2_mean = mean(obs.energy_sq)
    return β^2 * N * max(0.0, e2_mean - e_mean^2)
end

"""
Magnetic susceptibility per spin: χ = βN(⟨m²⟩ - ⟨|m|⟩²)
"""
function susceptibility(obs::ObservableSet)
    β = 1.0 / obs.temperature
    N = obs.nsites
    m2_mean = mean(obs.mag_sq)
    absm_mean = mean(obs.abs_magnetization)
    return β * N * max(0.0, m2_mean - absm_mean^2)
end

"""
Binder cumulant: U₄ = 1 - ⟨m⁴⟩ / (3⟨m²⟩²)
"""
function binder_cumulant(obs::ObservableSet)
    m2 = mean(obs.mag_sq)
    m4 = mean(obs.mag_fourth)
    return m2 ≈ 0.0 ? 0.0 : 1.0 - m4 / (3.0 * m2^2)
end

# ── Statistical Error Analysis (Delete-1 Block Jackknife) ───────────────────

"""
Compute the delete-1 block Jackknife standard error for a non-linear estimator `estimator_fn`
acting on block averages of a time series `samples`.
`estimator_fn` receives a vector of sample values (or tuple of means) and returns a scalar.
"""
function jackknife_error(estimator_fn::Function, samples::Vector{Float64}; n_blocks::Int=20)
    M = length(samples)
    n_blocks = min(n_blocks, M)
    n_blocks < 2 && return 0.0
    block_size = M ÷ n_blocks
    block_size < 1 && return 0.0

    # Compute leave-one-block-out estimates
    jk_vals = zeros(Float64, n_blocks)
    total_sum = sum(@view samples[1:(n_blocks * block_size)])
    n_used = n_blocks * block_size

    for b in 1:n_blocks
        idx_start = (b - 1) * block_size + 1
        idx_end   = b * block_size
        # Construct leave-one-out view
        sub = vcat(@view(samples[1:idx_start-1]), @view(samples[idx_end+1:n_used]))
        jk_vals[b] = estimator_fn(sub)
    end

    jk_mean = mean(jk_vals)
    var_jk = ((n_blocks - 1) / n_blocks) * sum((jk_vals .- jk_mean) .^ 2)
    return sqrt(max(0.0, var_jk))
end

# ── Landau Free Energy Landscape F(m) = -k_B T ln P(m) ──────────────────────

"""
Compute the empirical order-parameter probability distribution `P(m)` and
Landau effective free energy landscape `F(m) / (k_B T) = -ln P(m) + const`
from recorded magnetization samples `m ∈ [-1, 1]`.
Returns `(m_centers, P_m, F_m)`.
"""
function free_energy_landscape(mag_samples::Vector{Float64}; n_bins::Int=41)
    edges = range(-1.0, 1.0, length=n_bins + 1)
    bin_width = step(edges)
    centers = collect(Float64, range(-1.0 + 0.5 * bin_width, 1.0 - 0.5 * bin_width, length=n_bins))
    counts = zeros(Float64, n_bins)

    for m in mag_samples
        b = clamp(Int(floor((m + 1.0) / bin_width)) + 1, 1, n_bins)
        counts[b] += 1.0
    end

    total = sum(counts)
    P_m = total > 0 ? counts ./ (total * bin_width) : counts
    # Laplace-smoothed log probability for continuous F(m) curve
    P_smooth = (counts .+ 0.5) ./ (total + 0.5 * n_bins)
    F_m = -log.(P_smooth)
    F_m .-= minimum(F_m)
    return (m_centers = centers, P_m = P_m, F_m = F_m)
end

free_energy_landscape(obs::ObservableSet; n_bins::Int=41) =
    free_energy_landscape(obs.magnetization; n_bins=n_bins)

# ── Summary Struct for Temperature Sweep Results ────────────────────────────

struct SweepResult
    T::Vector{Float64}
    E::Vector{Float64}       # ⟨e⟩ per spin
    absM::Vector{Float64}    # ⟨|m|⟩ per spin
    Cv::Vector{Float64}      # specific heat per spin
    chi::Vector{Float64}     # susceptibility per spin
    U4::Vector{Float64}      # Binder cumulant
    xi::Vector{Float64}      # Ensemble second-moment correlation length ξ_2nd
    L::Int
    lattice_name::String
end

# Backward-compatible constructor without `xi`
SweepResult(T, E, absM, Cv, chi, U4, L::Int, lattice_name::String) =
    SweepResult(T, E, absM, Cv, chi, U4, zeros(length(T)), L, lattice_name)

"""Compute derived quantities from raw temperature sweep data."""
function compute_sweep_results(raw, L::Int, lattice_name::String)
    n = length(raw.T)
    Cv  = zeros(n)
    chi = zeros(n)
    U4  = zeros(n)
    xi  = zeros(n)

    if lattice_name == "Honeycomb"
        N = 2 * L^2
    elseif lattice_name == "Kagome"
        N = 3 * L^2
    elseif lattice_name == "Cubic"
        N = L^3
    else
        N = L^2
    end

    has_sq = hasproperty(raw, :Sq)
    denom_xi = 2.0 * sin(π / L)

    for i in 1:n
        T = raw.T[i]
        β = 1.0 / T

        Cv[i]  = β^2 * N * max(0.0, raw.E2[i] - raw.E[i]^2)
        chi[i] = β * N * max(0.0, raw.M2[i] - raw.absM[i]^2)

        m2 = raw.M2[i]
        m4 = raw.M4[i]
        U4[i] = m2 ≈ 0.0 ? 0.0 : 1.0 - m4 / (3.0 * m2^2)

        if has_sq && raw.Sq[i] > 1e-12
            # Unsubtracted S(0) = N * ⟨m²⟩ vs connected S_conn(0) = N * (⟨m²⟩ - ⟨|m|⟩²)
            S0 = N * raw.M2[i]
            ratio = S0 / raw.Sq[i] - 1.0
            xi[i] = ratio > 0.0 ? sqrt(ratio) / denom_xi : 0.0
        end
    end

    SweepResult(raw.T, raw.E, raw.absM, Cv, chi, U4, xi, L, lattice_name)
end
