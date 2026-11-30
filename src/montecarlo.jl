# ============================================================================
# Monte Carlo Algorithms (v2) — Zero-Allocation Kernels, Cluster Identification,
#                               Parallel Tempering, and Wang-Landau Sampling
# ============================================================================

"""
Pre-allocated workspace for zero-allocation Monte Carlo updates and cluster labeling.
"""
mutable struct MCWorkspace
    bfs_stack::Vector{Int32}
    cluster_nodes::Vector{Int32}
    uf_parent::Vector{Int32}
    uf_size::Vector{Int32}
    cluster_ids::Vector{Int32}
    cluster_flip::Vector{Bool}
    boltzmann_lut::Vector{Float64}
    last_J::Float64
    last_β::Float64
end

function MCWorkspace(N::Int, z_max::Int=6)
    MCWorkspace(
        zeros(Int32, N),
        zeros(Int32, N),
        zeros(Int32, N),
        zeros(Int32, N),
        zeros(Int32, N),
         falses(N),
        zeros(Float64, 2 * z_max + 1),
        NaN,
        NaN
    )
end

@inline function _update_boltzmann_lut!(ws::MCWorkspace, z_max::Int, J::Float64, β::Float64)
    if ws.last_J != J || ws.last_β != β || length(ws.boltzmann_lut) < 2 * z_max + 1
        resize!(ws.boltzmann_lut, 2 * z_max + 1)
        @inbounds for p in -z_max:z_max
            # ΔE = 2 J p where p = s_i * Σ s_j
            ws.boltzmann_lut[p + z_max + 1] = exp(-2.0 * β * J * Float64(p))
        end
        ws.last_J = J
        ws.last_β = β
    end
    nothing
end

# ── 1. Metropolis Single-Spin-Flip ──────────────────────────────────────────

"""
Perform one Metropolis sweep (N random single-spin-flip attempts).
Uses precomputed Boltzmann lookup table when h == 0.
"""
function metropolis_sweep!(lat::AbstractLattice, model::IsingModel, β::Float64,
                           ws::Union{MCWorkspace, Nothing}=nothing)
    N = nsites(lat)
    s = spins(lat)
    z_max = coordination(lat)

    if model.h == 0.0 && ws !== nothing
        _update_boltzmann_lut!(ws, z_max, model.J, β)
        lut = ws.boltzmann_lut
        @inbounds for _ in 1:N
            i = rand(1:N)
            si = Int(s[i])
            nb_sum = neighbor_spin_sum(lat, i)
            p = si * nb_sum
            if (model.J * p) ≤ 0.0 || rand() < lut[p + z_max + 1]
                s[i] = Int8(-si)
            end
        end
    else
        @inbounds for _ in 1:N
            i = rand(1:N)
            dE = delta_energy(model, lat, i)
            if dE ≤ 0.0 || rand() < exp(-β * dE)
                s[i] = -s[i]
            end
        end
    end
    nothing
end

"""
Perform a single Metropolis step (one spin flip attempt).
"""
function metropolis_step!(lat::AbstractLattice, model::IsingModel, β::Float64)
    N = nsites(lat)
    s = spins(lat)
    i = rand(1:N)
    dE = delta_energy(model, lat, i)
    @inbounds if dE ≤ 0.0 || rand() < exp(-β * dE)
        s[i] = -s[i]
    end
    nothing
end

# ── 2. Glauber Dynamics ─────────────────────────────────────────────────────

"""
Perform one Glauber dynamics sweep (N random single-spin transition attempts)
with logistic transition probability P(s_i → -s_i) = 1 / (1 + exp(β ΔE)).
"""
function glauber_sweep!(lat::AbstractLattice, model::IsingModel, β::Float64)
    N = nsites(lat)
    s = spins(lat)
    @inbounds for _ in 1:N
        i = rand(1:N)
        dE = delta_energy(model, lat, i)
        if rand() < 1.0 / (1.0 + exp(β * dE))
            s[i] = -s[i]
        end
    end
    nothing
end

# ── 3. Sublattice Checkerboard (Heat-Bath) Update ───────────────────────────

"""
Perform one chromatic sublattice Checkerboard (Heat-Bath) sweep.
Updates each independent sublattice color sequentially using exact conditional
probabilities P(s_i = +1 | ∂i) = 1 / (1 + exp(-2β (J Σ_{j∈∂i} s_j + h))).
"""
function checkerboard_sweep!(lat::AbstractLattice, model::IsingModel, β::Float64)
    s = spins(lat)
    n_colors = num_sublattices(lat)
    @inbounds for c in 1:n_colors
        sites_c = sublattice_sites(lat, c)
        for idx32 in sites_c
            i = Int(idx32)
            nb_sum = neighbor_spin_sum(lat, i)
            h_loc = model.J * Float64(nb_sum) + model.h
            p_up = 1.0 / (1.0 + exp(-2.0 * β * h_loc))
            s[i] = ifelse(rand() < p_up, Int8(1), Int8(-1))
        end
    end
    nothing
end

# ── 4. Zero-Allocation Wolff Single-Cluster Algorithm (Fixed BUG-02 & BUG-03) ─

"""
Perform one Wolff cluster update in strict O(|C|) time without full-lattice scans.
Correctly enforces detailed balance when external field `h ≠ 0` and handles
antiferromagnetic coupling `J < 0` safely.
Returns the number of flipped spins (0 if cluster flip was rejected by external field).
"""
function wolff_step!(lat::AbstractLattice, model::IsingModel, β::Float64,
                     ws::Union{MCWorkspace, Nothing}=nothing)
    N = nsites(lat)
    # Guard for J == 0 or frustrated antiferromagnet (J < 0 on non-bipartite lattice)
    if model.J == 0.0 || (model.J < 0.0 && !is_bipartite(lat))
        metropolis_step!(lat, model, β)
        return 1
    end

    s = spins(lat)
    nb_tab = neighbors_table(lat)
    P_add = 1.0 - exp(-2.0 * β * abs(model.J))

    stack = ws !== nothing ? ws.bfs_stack : Vector{Int32}(undef, N)
    cluster_nodes = ws !== nothing ? ws.cluster_nodes : Vector{Int32}(undef, N)

    seed = rand(1:N)
    @inbounds s_seed = s[seed]
    # Flip seed immediately! Its flipped value acts as the visited marker.
    @inbounds s[seed] = -s_seed

    stack_top = 1
    cluster_len = 1
    @inbounds stack[1] = Int32(seed)
    @inbounds cluster_nodes[1] = Int32(seed)

    ferro = model.J > 0.0
    # Net magnetization change ΔM = Σ_{i ∈ C} (s_i^new - s_i^old) = -2 Σ_{i ∈ C} s_i^old
    delta_M = Int64(-2 * Int(s_seed))

    @inbounds while stack_top > 0
        u = Int(stack[stack_top])
        stack_top -= 1
        # Note: s[u] is already flipped, so u's original spin was -s[u]
        s_u_orig = -s[u]
        target_spin = ferro ? s_u_orig : -s_u_orig

        d = degree(lat, u)
        for k in 1:d
            v = Int(nb_tab[k, u])
            if s[v] == target_spin && rand() < P_add
                s_v_orig = s[v]
                s[v] = -s_v_orig    # Flip on discovery in O(1)!
                delta_M -= 2 * Int64(s_v_orig)
                stack_top += 1
                cluster_len += 1
                stack[stack_top] = Int32(v)
                cluster_nodes[cluster_len] = Int32(v)
            end
        end
    end

    # Enforce Detailed Balance for External Field h ≠ 0:
    # ΔE_h = -h * ΔM
    if model.h != 0.0
        dE_h = -model.h * Float64(delta_M)
        if dE_h > 0.0 && rand() ≥ exp(-β * dE_h)
            # Reject flip: revert spins in cluster_nodes in O(|C|) time
            @inbounds for m in 1:cluster_len
                idx = Int(cluster_nodes[m])
                s[idx] = -s[idx]
            end
            return cluster_len
        end
    end

    return cluster_len
end

"""
Perform one Wolff cluster update sweep.
Note: In the Wolff algorithm, each single-cluster update is one Markov transition step
because selecting a random seed already weights clusters by `|C|/N`; looping until
`Σ|C| ≥ N` introduces a stopping-time bias toward small-cluster states!
"""
function wolff_sweep!(lat::AbstractLattice, model::IsingModel, β::Float64,
                      ws::Union{MCWorkspace, Nothing}=nothing)
    ws_local = ws !== nothing ? ws : MCWorkspace(nsites(lat), coordination(lat))
    wolff_step!(lat, model, β, ws_local)
    nothing
end

# ── Union-Find Helper Functions (Hoshen-Kopelman) ───────────────────────────

@inline function _uf_find!(parent::Vector{Int32}, i::Int)::Int
    root = i
    @inbounds while parent[root] != root
        root = Int(parent[root])
    end
    curr = i
    @inbounds while curr != root
        nxt = Int(parent[curr])
        parent[curr] = Int32(root)
        curr = nxt
    end
    return root
end

@inline function _uf_union!(parent::Vector{Int32}, sz::Vector{Int32}, i::Int, j::Int)
    ri = _uf_find!(parent, i)
    rj = _uf_find!(parent, j)
    if ri != rj
        @inbounds if sz[ri] < sz[rj]
            parent[ri] = Int32(rj)
            sz[rj] += sz[ri]
        else
            parent[rj] = Int32(ri)
            sz[ri] += sz[rj]
        end
    end
    nothing
end

# ── 5. Swendsen-Wang Multi-Cluster Algorithm ────────────────────────────────

"""
Perform one Swendsen-Wang multi-cluster sweep in O(N α(N)) time using Union-Find.
Supports external magnetic field `h` via exact cluster Heat-Bath probabilities.
"""
function swendsen_wang_sweep!(lat::AbstractLattice, model::IsingModel, β::Float64,
                              ws::Union{MCWorkspace, Nothing}=nothing)
    N = nsites(lat)
    if model.J == 0.0 || (model.J < 0.0 && !is_bipartite(lat))
        metropolis_sweep!(lat, model, β, ws)
        return nothing
    end

    ws_local = ws !== nothing ? ws : MCWorkspace(N, coordination(lat))
    parent = ws_local.uf_parent
    sz = ws_local.uf_size
    flip_flag = ws_local.cluster_flip

    s = spins(lat)
    nb_tab = neighbors_table(lat)
    P_add = 1.0 - exp(-2.0 * β * abs(model.J))
    ferro = model.J > 0.0

    @inbounds for i in 1:N
        parent[i] = Int32(i)
        sz[i] = Int32(1)
    end

    # Bond activation pass
    @inbounds for i in 1:N
        si = s[i]
        d = degree(lat, i)
        for k in 1:d
            j = Int(nb_tab[k, i])
            if j > i
                aligned = ferro ? (si == s[j]) : (si == -s[j])
                if aligned && rand() < P_add
                    _uf_union!(parent, sz, i, j)
                end
            end
        end
    end

    # Decide orientation flip for each root cluster
    if model.h == 0.0 || !ferro
        @inbounds for i in 1:N
            if parent[i] == i
                flip_flag[i] = rand(Bool)
            end
        end
    else
        # Exact conditional Heat-Bath probability for ferromagnetic cluster r of size sz[r]:
        # P(s_r^new = +1) = 1 / (1 + exp(-2 β h |C_r|))
        @inbounds for i in 1:N
            if parent[i] == i
                p_up = 1.0 / (1.0 + exp(-2.0 * β * model.h * Float64(sz[i])))
                new_spin = ifelse(rand() < p_up, Int8(1), Int8(-1))
                flip_flag[i] = (new_spin != s[i])
            end
        end
    end

    # Apply cluster flips
    @inbounds for i in 1:N
        r = _uf_find!(parent, i)
        if flip_flag[r]
            s[i] = -s[i]
        end
    end
    nothing
end

"""
Identify connected clusters on the lattice using Hoshen-Kopelman Union-Find.
If `fk_bonds=true` (and β > 0), uses Fortuin-Kasteleyn bond probability `1 - exp(-2β|J|)`;
otherwise connects all geometric nearest-neighbor aligned spins (`s_i == s_j`).
Returns `(cluster_ids, cluster_sizes, max_cluster_size, spanning_cluster_id)`.
"""
function identify_clusters(lat::AbstractLattice; β::Float64=0.0, J::Float64=1.0, fk_bonds::Bool=false)
    N = nsites(lat)
    parent = Vector{Int32}(undef, N)
    sz = Vector{Int32}(undef, N)
    @inbounds for i in 1:N
        parent[i] = Int32(i)
        sz[i] = Int32(1)
    end

    s = spins(lat)
    nb_tab = neighbors_table(lat)
    P_add = (fk_bonds && β > 0.0) ? (1.0 - exp(-2.0 * β * abs(J))) : 1.0

    @inbounds for i in 1:N
        si = s[i]
        d = degree(lat, i)
        for k in 1:d
            j = Int(nb_tab[k, i])
            if j > i && si == s[j]
                if P_add ≥ 1.0 || rand() < P_add
                    _uf_union!(parent, sz, i, j)
                end
            end
        end
    end

    cluster_ids = zeros(Int32, N)
    cluster_sizes = zeros(Int32, N)
    root_to_id = Dict{Int, Int32}()
    next_id = Int32(0)
    max_sz = Int32(0)

    L = lat.L
    min_i = fill(Int32(L + 1), N)
    max_i = fill(Int32(0), N)
    min_j = fill(Int32(L + 1), N)
    max_j = fill(Int32(0), N)

    @inbounds for i in 1:N
        r = _uf_find!(parent, i)
        cid = get!(root_to_id, r) do
            next_id += Int32(1)
            next_id
        end
        cluster_ids[i] = cid
        c_size = sz[r]
        cluster_sizes[i] = c_size
        if c_size > max_sz
            max_sz = c_size
        end
        ui, uj, _ = unit_cell_coords(lat, i)
        min_i[cid] = min(min_i[cid], Int32(ui))
        max_i[cid] = max(max_i[cid], Int32(ui))
        min_j[cid] = min(min_j[cid], Int32(uj))
        max_j[cid] = max(max_j[cid], Int32(uj))
    end

    spanning_id = Int32(0)
    best_span_sz = Int32(0)
    for (r, cid) in root_to_id
        spans = (max_i[cid] - min_i[cid] == L - 1) || (max_j[cid] - min_j[cid] == L - 1)
        if spans && sz[r] > best_span_sz
            best_span_sz = sz[r]
            spanning_id = cid
        end
    end

    return (
        cluster_ids = cluster_ids,
        cluster_sizes = cluster_sizes,
        n_clusters = Int(next_id),
        max_cluster_size = Int(max_sz),
        spanning_cluster_id = Int(spanning_id)
    )
end

# ── 6. Parallel Tempering (Replica Exchange MCMC) ───────────────────────────

"""
Perform one Parallel Tempering step across a vector of lattice `replicas` at inverse
temperatures `betas`. Performs one sweep with `base_algo` on each replica, then
attempts adjacent configuration swaps using the exact Metropolis replica-exchange rule:
  P_swap(k ↔ k+1) = min(1, exp((β_k - β_{k+1}) * (E_k - E_{k+1})))
"""
function parallel_tempering_step!(replicas::Vector{<:AbstractLattice}, model::IsingModel,
                                  betas::Vector{Float64}; base_algo::Symbol=:metropolis,
                                  parity::Int=1)
    R = length(replicas)
    @assert R == length(betas) "Number of replicas must match number of betas"

    for r in 1:R
        mc_sweep!(replicas[r], model, betas[r], base_algo)
    end

    start_idx = (parity % 2 == 1) ? 1 : 2
    swaps_accepted = 0
    for r in start_idx:2:(R - 1)
        E_r  = energy(model, replicas[r])
        E_r1 = energy(model, replicas[r + 1])
        delta = (betas[r] - betas[r + 1]) * (E_r - E_r1)
        if delta ≥ 0.0 || rand() < exp(delta)
            # Swap spin vectors in-place
            s1 = spins(replicas[r])
            s2 = spins(replicas[r + 1])
            @inbounds for i in eachindex(s1)
                s1[i], s2[i] = s2[i], s1[i]
            end
            swaps_accepted += 1
        end
    end
    return swaps_accepted
end

# ── 7. Wang-Landau Flat-Histogram Density of States Sampler ─────────────────

"""
Run the Wang-Landau flat-histogram algorithm to estimate the logarithmic density of states `ln_g(E)`
as a function of integer bond energy `E_bond = Σ_{⟨ij⟩} s_i s_j`.

Returns a NamedTuple `(E_values, ln_g, thermodynamics_fn)` where `thermodynamics_fn(T)`
evaluates exact canonical reweighted `(E_per_spin, Cv_per_spin, F_per_spin)` at any temperature `T`.
"""
function wang_landau_simulation(lat::AbstractLattice, model::IsingModel;
                                max_sweeps::Int=2000,
                                flatness_criterion::Float64=0.80,
                                min_ln_f::Float64=1e-5)
    N = nsites(lat)
    s = spins(lat)
    z_max = coordination(lat)
    max_bonds = (z_max * N) ÷ 2

    # Map integer bond sum E_bond ∈ [-max_bonds, max_bonds] to 1-based bin index
    n_bins = 2 * max_bonds + 1
    @inline bin_idx(eb::Int64) = Int(eb + max_bonds + 1)

    ln_g = zeros(Float64, n_bins)
    hist = zeros(Int64, n_bins)
    visited = falses(n_bins)

    eb_curr = bond_energy_sum(lat)
    b_curr = bin_idx(eb_curr)
    visited[b_curr] = true

    ln_f = 1.0
    sweeps_done = 0

    while ln_f > min_ln_f && sweeps_done < max_sweeps
        for _ in 1:N
            i = rand(1:N)
            @inbounds si = Int64(s[i])
            nb_sum = Int64(neighbor_spin_sum(lat, i))
            d_eb = -2 * si * nb_sum
            eb_new = eb_curr + d_eb
            b_new = bin_idx(eb_new)

            if 1 ≤ b_new ≤ n_bins
                diff_g = ln_g[b_curr] - ln_g[b_new]
                if diff_g ≥ 0.0 || rand() < exp(diff_g)
                    @inbounds s[i] = Int8(-si)
                    eb_curr = eb_new
                    b_curr = b_new
                end
            end

            @inbounds ln_g[b_curr] += ln_f
            @inbounds hist[b_curr] += 1
            @inbounds visited[b_curr] = true
        end
        sweeps_done += 1

        if sweeps_done % 50 == 0
            vis_counts = [hist[k] for k in 1:n_bins if visited[k]]
            if length(vis_counts) > 1
                mean_h = mean(vis_counts)
                min_h  = minimum(vis_counts)
                if mean_h > 10.0 && min_h ≥ flatness_criterion * mean_h
                    fill!(hist, 0)
                    ln_f *= 0.5
                end
            end
        end
    end

    # Extract visited energy levels H = -J * E_bond
    valid_indices = findall(visited)
    E_vals = [-model.J * Float64(k - max_bonds - 1) for k in valid_indices]
    ln_g_vals = ln_g[valid_indices] .- minimum(ln_g[valid_indices])

    function reweight_at_T(T::Float64)
        β = 1.0 / T
        log_weights = ln_g_vals .- β .* E_vals
        max_lw = maximum(log_weights)
        w = exp.(log_weights .- max_lw)
        Z_rel = sum(w)
        E_mean = sum(E_vals .* w) / Z_rel
        E2_mean = sum((E_vals .^ 2) .* w) / Z_rel
        Cv = (β^2 / N) * (E2_mean - E_mean^2)
        F_rel = -T * (log(Z_rel) + max_lw) / N
        return (E = E_mean / N, Cv = Cv, F = F_rel)
    end

    return (E_values = E_vals ./ N, ln_g = ln_g_vals, reweight = reweight_at_T, ln_f_final = ln_f)
end

# ── Unified Sweep Dispatcher ────────────────────────────────────────────────

"""
Perform one Monte Carlo sweep using the specified algorithm:
`:metropolis`, `:glauber`, `:checkerboard`, `:wolff`, or `:swendsen_wang`.
"""
function mc_sweep!(lat::AbstractLattice, model::IsingModel, β::Float64, algo::Symbol,
                   ws::Union{MCWorkspace, Nothing}=nothing)
    if algo == :metropolis
        metropolis_sweep!(lat, model, β, ws)
    elseif algo == :glauber
        glauber_sweep!(lat, model, β)
    elseif algo == :checkerboard
        checkerboard_sweep!(lat, model, β)
    elseif algo == :wolff
        wolff_sweep!(lat, model, β, ws)
    elseif algo == :swendsen_wang
        swendsen_wang_sweep!(lat, model, β, ws)
    else
        error("Unknown algorithm: $algo. Use :metropolis, :glauber, :checkerboard, :wolff, or :swendsen_wang")
    end
    nothing
end

# ── Structure factor q_min helper for temperature sweeps ────────────────────

function _measure_qmin_mode(lat::AbstractLattice)::Float64
    L = lat.L
    N = nsites(lat)
    s = spins(lat)
    q = 2.0 * π / L
    re_x = 0.0; im_x = 0.0
    re_y = 0.0; im_y = 0.0
    @inbounds for idx in 1:N
        sv = Float64(s[idx])
        ui, uj, _ = unit_cell_coords(lat, idx)
        ang_x = q * Float64(uj - 1)
        ang_y = q * Float64(ui - 1)
        re_x += sv * cos(ang_x); im_x += sv * sin(ang_x)
        re_y += sv * cos(ang_y); im_y += sv * sin(ang_y)
    end
    Sq_x = (re_x^2 + im_x^2) / N
    Sq_y = (re_y^2 + im_y^2) / N
    return 0.5 * (Sq_x + Sq_y)
end

# ── Simulation Runner ───────────────────────────────────────────────────────

"""
Run a full temperature sweep simulation loop collecting observables (multi-threaded across T).
Returns a NamedTuple with vectors of measured quantities per temperature.
"""
function run_temperature_sweep(
    lattice_name::String, L::Int, model::IsingModel;
    bc::BoundaryCondition = Periodic,
    algo::Symbol = :metropolis,
    T_range = range(1.0, 4.0, length=50),
    n_therm::Int = 2000,
    n_measure::Int = 2000,
    n_skip::Int = 2
)
    T_vec = collect(Float64, T_range)
    n_temps = length(T_vec)
    results = (
        T    = T_vec,
        E    = zeros(n_temps),
        E2   = zeros(n_temps),
        M    = zeros(n_temps),
        M2   = zeros(n_temps),
        M4   = zeros(n_temps),
        absM = zeros(n_temps),
        Sq   = zeros(n_temps),
    )

    Threads.@threads for ti in 1:n_temps
        T = T_vec[ti]
        β = 1.0 / T
        lat = create_lattice(lattice_name, L; bc=bc)
        ws = MCWorkspace(nsites(lat), coordination(lat))

        # Thermalization
        for _ in 1:n_therm
            mc_sweep!(lat, model, β, algo, ws)
        end

        N = nsites(lat)
        e_sum = 0.0; e2_sum = 0.0
        m_sum = 0.0; m2_sum = 0.0; m4_sum = 0.0; absm_sum = 0.0
        sq_sum = 0.0

        for _ in 1:n_measure
            for _ in 1:n_skip
                mc_sweep!(lat, model, β, algo, ws)
            end
            e = energy(model, lat) / N
            m = Float64(magnetization(lat)) / N
            e_sum    += e
            e2_sum   += e^2
            m_sum    += m
            m2_sum   += m^2
            m4_sum   += m^4
            absm_sum += abs(m)
            sq_sum   += _measure_qmin_mode(lat)
        end

        results.E[ti]    = e_sum / n_measure
        results.E2[ti]   = e2_sum / n_measure
        results.M[ti]    = m_sum / n_measure
        results.M2[ti]   = m2_sum / n_measure
        results.M4[ti]   = m4_sum / n_measure
        results.absM[ti] = absm_sum / n_measure
        results.Sq[ti]   = sq_sum / n_measure
    end

    return results
end
