# ============================================================================
# Lattice Module (v2) — Contiguous Flat Neighbor Tables, Chromatic Sublattices,
#                       and Exact Euclidean Embeddings
# ============================================================================

# ── Boundary condition enum ──────────────────────────────────────────────────
@enum BoundaryCondition Periodic Open

# ── Abstract type ────────────────────────────────────────────────────────────
abstract type AbstractLattice end

# Common interface:
#   nsites(lat)                  → Int
#   neighbors(lat, i)            → SubArray / view of valid neighbors of site i
#   neighbors_table(lat)         → Matrix{Int32} of size (z_max, N)
#   degree(lat, i)               → Int (number of neighbors of site i)
#   coordination(lat)            → Int (maximum coordination number z_max)
#   is_bipartite(lat)            → Bool
#   num_sublattices(lat)         → Int
#   sublattice_sites(lat, color) → Vector{Int32}
#   site_position(lat, i)        → Tuple{Float64, Float64}
#   unit_cell_coords(lat, i)     → Tuple{Int, Int, Int} (u_i, u_j, basis)
#   critical_temperature(lat)    → Float64

nsites(lat::AbstractLattice)                = length(lat.spins)
boundary(lat::AbstractLattice)              = lat.bc
spins(lat::AbstractLattice)                 = lat.spins
neighbors_table(lat::AbstractLattice)       = lat.neighbors_table
@inline degree(lat::AbstractLattice, i::Int)= Int(@inbounds lat.degrees[i])
num_sublattices(lat::AbstractLattice)       = length(lat.sublattice_lists)
sublattice_sites(lat::AbstractLattice, c::Int) = @inbounds lat.sublattice_lists[c]
@inline site_position(lat::AbstractLattice, i::Int) = (@inbounds lat.coords_x[i], @inbounds lat.coords_y[i])
@inline unit_cell_coords(lat::AbstractLattice, i::Int) = (Int(@inbounds lat.cell_i[i]), Int(@inbounds lat.cell_j[i]), Int(@inbounds lat.basis_id[i]))

"""
Return a zero-allocation view of the valid neighbor indices for site `i`.
"""
@inline function neighbors(lat::AbstractLattice, i::Int)
    d = Int(@inbounds lat.degrees[i])
    return @inbounds view(lat.neighbors_table, 1:d, i)
end

function randomize!(lat::AbstractLattice)
    @inbounds for i in eachindex(lat.spins)
        lat.spins[i] = ifelse(rand(Bool), Int8(1), Int8(-1))
    end
    nothing
end

function all_up!(lat::AbstractLattice)
    fill!(lat.spins, Int8(1))
    nothing
end

function all_down!(lat::AbstractLattice)
    fill!(lat.spins, Int8(-1))
    nothing
end

# ── Helper: PBC wrapping & bounds checks ────────────────────────────────────
@inline wrap(i, L) = mod1(i, L)
@inline inbounds(i, j, L) = (1 ≤ i ≤ L) && (1 ≤ j ≤ L)
@inline inbounds3d(i, j, k, L) = (1 ≤ i ≤ L) && (1 ≤ j ≤ L) && (1 ≤ k ≤ L)

"""
Internal helper to pack a deduplicated neighbor list into column `site` of `nb_table`.
Prevents self-loops (`nb != site`) and duplicate bonds (e.g. when `L == 2` under PBC).
"""
function _pack_neighbors!(nb_table::Matrix{Int32}, degrees::Vector{Int8}, site::Int, candidates::Vector{Int})
    count = 0
    for c in candidates
        if c != site
            duplicate = false
            for k in 1:count
                if nb_table[k, site] == c
                    duplicate = true
                    break
                end
            end
            if !duplicate
                count += 1
                nb_table[count, site] = Int32(c)
            end
        end
    end
    degrees[site] = Int8(count)
    nothing
end

# ────────────────────────────────────────────────────────────────────────────
#  1. SQUARE LATTICE  (2D, z = 4, Bipartite χ_c = 2)
# ────────────────────────────────────────────────────────────────────────────
struct SquareLattice <: AbstractLattice
    L::Int
    spins::Vector{Int8}
    neighbors_table::Matrix{Int32}
    degrees::Vector{Int8}
    sublattice_lists::Vector{Vector{Int32}}
    coords_x::Vector{Float64}
    coords_y::Vector{Float64}
    cell_i::Vector{Int32}
    cell_j::Vector{Int32}
    basis_id::Vector{Int8}
    bc::BoundaryCondition
end

coordination(::SquareLattice) = 4
lattice_name(::SquareLattice) = "Square"
is_bipartite(lat::SquareLattice) = (lat.bc == Open) || iseven(lat.L)
critical_temperature(::SquareLattice) = 2.0 / log(1.0 + sqrt(2.0)) # ≈ 2.269185314213022

function SquareLattice(L::Int; bc::BoundaryCondition=Periodic)
    L ≥ 2 || throw(ArgumentError("Lattice size L must be ≥ 2 (got L=$L)"))
    N = L * L
    sp = rand((Int8(-1), Int8(1)), N)
    nb_table = zeros(Int32, 4, N)
    degrees = zeros(Int8, N)
    sub_lists = [Int32[], Int32[]]
    cx = zeros(Float64, N)
    cy = zeros(Float64, N)
    ci = zeros(Int32, N)
    cj = zeros(Int32, N)
    bid = ones(Int8, N)

    @inline idx(i, j) = (i - 1) * L + j
    cands = Int[]
    sizehint!(cands, 4)

    for i in 1:L, j in 1:L
        site = idx(i, j)
        empty!(cands)
        if bc == Periodic
            push!(cands, idx(wrap(i-1, L), j))
            push!(cands, idx(wrap(i+1, L), j))
            push!(cands, idx(i, wrap(j-1, L)))
            push!(cands, idx(i, wrap(j+1, L)))
        else
            (i > 1) && push!(cands, idx(i-1, j))
            (i < L) && push!(cands, idx(i+1, j))
            (j > 1) && push!(cands, idx(i, j-1))
            (j < L) && push!(cands, idx(i, j+1))
        end
        _pack_neighbors!(nb_table, degrees, site, cands)

        color = mod(i + j, 2) + 1
        push!(sub_lists[color], Int32(site))

        cx[site] = Float64(j - 1)
        cy[site] = Float64(i - 1)
        ci[site] = Int32(i)
        cj[site] = Int32(j)
    end
    SquareLattice(L, sp, nb_table, degrees, sub_lists, cx, cy, ci, cj, bid, bc)
end

"""Return 2D coordinates (row, col) for a site index on a square lattice."""
function site_coords(lat::SquareLattice, idx::Int)
    i = div(idx - 1, lat.L) + 1
    j = mod(idx - 1, lat.L) + 1
    return (i, j)
end

"""Return a 2D matrix view of spins for visualization."""
function spin_matrix(lat::SquareLattice)
    reshape(lat.spins, lat.L, lat.L)
end

# ────────────────────────────────────────────────────────────────────────────
#  2. TRIANGULAR LATTICE  (2D, z = 6, Tripartite χ_c = 3)
# ────────────────────────────────────────────────────────────────────────────
struct TriangularLattice <: AbstractLattice
    L::Int
    spins::Vector{Int8}
    neighbors_table::Matrix{Int32}
    degrees::Vector{Int8}
    sublattice_lists::Vector{Vector{Int32}}
    coords_x::Vector{Float64}
    coords_y::Vector{Float64}
    cell_i::Vector{Int32}
    cell_j::Vector{Int32}
    basis_id::Vector{Int8}
    bc::BoundaryCondition
end

coordination(::TriangularLattice) = 6
lattice_name(::TriangularLattice) = "Triangular"
is_bipartite(::TriangularLattice) = false
critical_temperature(::TriangularLattice) = 4.0 / log(3.0) # ≈ 3.640956906507206

function TriangularLattice(L::Int; bc::BoundaryCondition=Periodic)
    L ≥ 2 || throw(ArgumentError("Lattice size L must be ≥ 2 (got L=$L)"))
    N = L * L
    sp = rand((Int8(-1), Int8(1)), N)
    nb_table = zeros(Int32, 6, N)
    degrees = zeros(Int8, N)
    sub_lists = [Int32[], Int32[], Int32[]]
    cx = zeros(Float64, N)
    cy = zeros(Float64, N)
    ci = zeros(Int32, N)
    cj = zeros(Int32, N)
    bid = ones(Int8, N)

    @inline idx(i, j) = (i - 1) * L + j
    offsets = ((1,0), (-1,0), (0,1), (0,-1), (1,1), (-1,-1))
    cands = Int[]
    sizehint!(cands, 6)
    sqrt3_2 = 0.5 * sqrt(3.0)

    for i in 1:L, j in 1:L
        site = idx(i, j)
        empty!(cands)
        for (di, dj) in offsets
            ni, nj = i + di, j + dj
            if bc == Periodic
                push!(cands, idx(wrap(ni, L), wrap(nj, L)))
            else
                inbounds(ni, nj, L) && push!(cands, idx(ni, nj))
            end
        end
        _pack_neighbors!(nb_table, degrees, site, cands)

        # Tripartite coloring: c = mod(i + j, 3) + 1
        # Offsets (±1,0) shift i+j by ±1; (0,±1) shift by ±1; (±1,±1) shift by ±2 (all ≢ 0 mod 3)
        color = mod(i + j, 3) + 1
        push!(sub_lists[color], Int32(site))

        # Euclidean unit-distance embedding: a1 = (1, 0), a2 = (-1/2, √3/2)
        cx[site] = Float64(j - 1) - 0.5 * Float64(i - 1)
        cy[site] = sqrt3_2 * Float64(i - 1)
        ci[site] = Int32(i)
        cj[site] = Int32(j)
    end
    TriangularLattice(L, sp, nb_table, degrees, sub_lists, cx, cy, ci, cj, bid, bc)
end

function spin_matrix(lat::TriangularLattice)
    reshape(lat.spins, lat.L, lat.L)
end

# ────────────────────────────────────────────────────────────────────────────
#  3. HONEYCOMB LATTICE  (2D, z = 3, Bipartite χ_c = 2)
# ────────────────────────────────────────────────────────────────────────────
struct HoneycombLattice <: AbstractLattice
    L::Int
    spins::Vector{Int8}
    neighbors_table::Matrix{Int32}
    degrees::Vector{Int8}
    sublattice_lists::Vector{Vector{Int32}}
    coords_x::Vector{Float64}
    coords_y::Vector{Float64}
    cell_i::Vector{Int32}
    cell_j::Vector{Int32}
    basis_id::Vector{Int8}
    bc::BoundaryCondition
end

coordination(::HoneycombLattice) = 3
lattice_name(::HoneycombLattice) = "Honeycomb"
is_bipartite(::HoneycombLattice) = true
critical_temperature(::HoneycombLattice) = 2.0 / log(2.0 + sqrt(3.0)) # ≈ 1.518651477993862

function HoneycombLattice(L::Int; bc::BoundaryCondition=Periodic)
    L ≥ 2 || throw(ArgumentError("Lattice size L must be ≥ 2 (got L=$L)"))
    N = 2 * L * L
    sp = rand((Int8(-1), Int8(1)), N)
    nb_table = zeros(Int32, 3, N)
    degrees = zeros(Int8, N)
    sub_lists = [Int32[], Int32[]]
    cx = zeros(Float64, N)
    cy = zeros(Float64, N)
    ci = zeros(Int32, N)
    cj = zeros(Int32, N)
    bid = zeros(Int8, N)

    @inline idx(i, j, s) = 2 * ((i - 1) * L + (j - 1)) + s + 1
    cands = Int[]
    sizehint!(cands, 3)
    sqrt3_2 = 0.5 * sqrt(3.0)

    for i in 1:L, j in 1:L
        # Exact Euclidean coordinates with unit bond length 1.0:
        # Bravais vectors: a1 = (√3/2, 3/2), a2 = (-√3/2, 3/2), basis δ_B = (0, 1)
        ui = Float64(i - 1)
        uj = Float64(j - 1)
        rx = sqrt3_2 * (uj - ui)
        ry = 1.5 * (uj + ui)

        # Sublattice A (s=0)
        siteA = idx(i, j, 0)
        empty!(cands)
        push!(cands, idx(i, j, 1))
        if bc == Periodic
            push!(cands, idx(wrap(i-1, L), j, 1))
            push!(cands, idx(i, wrap(j-1, L), 1))
        else
            (i > 1) && push!(cands, idx(i-1, j, 1))
            (j > 1) && push!(cands, idx(i, j-1, 1))
        end
        _pack_neighbors!(nb_table, degrees, siteA, cands)
        push!(sub_lists[1], Int32(siteA))
        cx[siteA] = rx
        cy[siteA] = ry
        ci[siteA] = Int32(i)
        cj[siteA] = Int32(j)
        bid[siteA] = Int8(1)

        # Sublattice B (s=1)
        siteB = idx(i, j, 1)
        empty!(cands)
        push!(cands, idx(i, j, 0))
        if bc == Periodic
            push!(cands, idx(wrap(i+1, L), j, 0))
            push!(cands, idx(i, wrap(j+1, L), 0))
        else
            (i < L) && push!(cands, idx(i+1, j, 0))
            (j < L) && push!(cands, idx(i, j+1, 0))
        end
        _pack_neighbors!(nb_table, degrees, siteB, cands)
        push!(sub_lists[2], Int32(siteB))
        cx[siteB] = rx
        cy[siteB] = ry + 1.0
        ci[siteB] = Int32(i)
        cj[siteB] = Int32(j)
        bid[siteB] = Int8(2)
    end
    HoneycombLattice(L, sp, nb_table, degrees, sub_lists, cx, cy, ci, cj, bid, bc)
end

function spin_matrix(lat::HoneycombLattice)
    L = lat.L
    mat = zeros(Int8, 2L, L)
    @inbounds for i in 1:L, j in 1:L
        sA = 2 * ((i-1)*L + (j-1)) + 1
        sB = sA + 1
        mat[2i-1, j] = lat.spins[sA]
        mat[2i,   j] = lat.spins[sB]
    end
    mat
end

# ────────────────────────────────────────────────────────────────────────────
#  4. KAGOME LATTICE  (2D, z = 4, Tripartite χ_c = 3)
# ────────────────────────────────────────────────────────────────────────────
struct KagomeLattice <: AbstractLattice
    L::Int
    spins::Vector{Int8}
    neighbors_table::Matrix{Int32}
    degrees::Vector{Int8}
    sublattice_lists::Vector{Vector{Int32}}
    coords_x::Vector{Float64}
    coords_y::Vector{Float64}
    cell_i::Vector{Int32}
    cell_j::Vector{Int32}
    basis_id::Vector{Int8}
    bc::BoundaryCondition
end

coordination(::KagomeLattice) = 4
lattice_name(::KagomeLattice) = "Kagome"
is_bipartite(::KagomeLattice) = false
critical_temperature(::KagomeLattice) = 4.0 / log(3.0 + 2.0 * sqrt(3.0)) # ≈ 2.143319440328311

function KagomeLattice(L::Int; bc::BoundaryCondition=Periodic)
    L ≥ 2 || throw(ArgumentError("Lattice size L must be ≥ 2 (got L=$L)"))
    N = 3 * L * L
    sp = rand((Int8(-1), Int8(1)), N)
    nb_table = zeros(Int32, 4, N)
    degrees = zeros(Int8, N)
    sub_lists = [Int32[], Int32[], Int32[]]
    cx = zeros(Float64, N)
    cy = zeros(Float64, N)
    ci = zeros(Int32, N)
    cj = zeros(Int32, N)
    bid = zeros(Int8, N)

    @inline idx(i, j, s) = 3 * ((i - 1) * L + (j - 1)) + s + 1
    cands = Int[]
    sizehint!(cands, 4)
    sqrt3 = sqrt(3.0)
    sqrt3_2 = 0.5 * sqrt3

    for i in 1:L, j in 1:L
        # Bravais vectors: a1 = (2, 0) along i, a2 = (1, √3) along j
        # Basis: δ0 = (0,0), δ1 = (1,0), δ2 = (1/2, √3/2) -> all bonds have exact length 1.0
        ui = Float64(i - 1)
        uj = Float64(j - 1)
        bx = 2.0 * ui + 1.0 * uj
        by = sqrt3 * uj

        # Site 0
        s0 = idx(i, j, 0)
        empty!(cands)
        push!(cands, idx(i, j, 1))
        push!(cands, idx(i, j, 2))
        if bc == Periodic
            push!(cands, idx(i, wrap(j-1, L), 2))
            push!(cands, idx(wrap(i-1, L), j, 1))
        else
            (j > 1) && push!(cands, idx(i, j-1, 2))
            (i > 1) && push!(cands, idx(i-1, j, 1))
        end
        _pack_neighbors!(nb_table, degrees, s0, cands)
        push!(sub_lists[1], Int32(s0))
        cx[s0] = bx
        cy[s0] = by
        ci[s0] = Int32(i)
        cj[s0] = Int32(j)
        bid[s0] = Int8(1)

        # Site 1
        s1 = idx(i, j, 1)
        empty!(cands)
        push!(cands, idx(i, j, 0))
        push!(cands, idx(i, j, 2))
        if bc == Periodic
            push!(cands, idx(wrap(i+1, L), j, 0))
            push!(cands, idx(wrap(i+1, L), wrap(j-1, L), 2))
        else
            (i < L) && push!(cands, idx(i+1, j, 0))
            (i < L && j > 1) && push!(cands, idx(i+1, j-1, 2))
        end
        _pack_neighbors!(nb_table, degrees, s1, cands)
        push!(sub_lists[2], Int32(s1))
        cx[s1] = bx + 1.0
        cy[s1] = by
        ci[s1] = Int32(i)
        cj[s1] = Int32(j)
        bid[s1] = Int8(2)

        # Site 2
        s2 = idx(i, j, 2)
        empty!(cands)
        push!(cands, idx(i, j, 0))
        push!(cands, idx(i, j, 1))
        if bc == Periodic
            push!(cands, idx(i, wrap(j+1, L), 0))
            push!(cands, idx(wrap(i-1, L), wrap(j+1, L), 1))
        else
            (j < L) && push!(cands, idx(i, j+1, 0))
            (i > 1 && j < L) && push!(cands, idx(i-1, j+1, 1))
        end
        _pack_neighbors!(nb_table, degrees, s2, cands)
        push!(sub_lists[3], Int32(s2))
        cx[s2] = bx + 0.5
        cy[s2] = by + sqrt3_2
        ci[s2] = Int32(i)
        cj[s2] = Int32(j)
        bid[s2] = Int8(3)
    end
    KagomeLattice(L, sp, nb_table, degrees, sub_lists, cx, cy, ci, cj, bid, bc)
end

function spin_matrix(lat::KagomeLattice)
    L = lat.L
    mat = zeros(Int8, 3L, L)
    @inbounds for i in 1:L, j in 1:L
        base = 3 * ((i-1)*L + (j-1))
        mat[3i-2, j] = lat.spins[base+1]
        mat[3i-1, j] = lat.spins[base+2]
        mat[3i,   j] = lat.spins[base+3]
    end
    mat
end

# ────────────────────────────────────────────────────────────────────────────
#  5. CUBIC LATTICE  (3D, z = 6, Bipartite χ_c = 2)
# ────────────────────────────────────────────────────────────────────────────
struct CubicLattice <: AbstractLattice
    L::Int
    spins::Vector{Int8}
    neighbors_table::Matrix{Int32}
    degrees::Vector{Int8}
    sublattice_lists::Vector{Vector{Int32}}
    coords_x::Vector{Float64}
    coords_y::Vector{Float64}
    cell_i::Vector{Int32}
    cell_j::Vector{Int32}
    basis_id::Vector{Int8}
    bc::BoundaryCondition
end

coordination(::CubicLattice) = 6
lattice_name(::CubicLattice) = "Cubic"
is_bipartite(lat::CubicLattice) = (lat.bc == Open) || iseven(lat.L)
critical_temperature(::CubicLattice) = 4.5115248 # High-precision 3D Ising Tc

function CubicLattice(L::Int; bc::BoundaryCondition=Periodic)
    L ≥ 2 || throw(ArgumentError("Lattice size L must be ≥ 2 (got L=$L)"))
    N = L * L * L
    sp = rand((Int8(-1), Int8(1)), N)
    nb_table = zeros(Int32, 6, N)
    degrees = zeros(Int8, N)
    sub_lists = [Int32[], Int32[]]
    cx = zeros(Float64, N)
    cy = zeros(Float64, N)
    ci = zeros(Int32, N)
    cj = zeros(Int32, N)
    bid = zeros(Int8, N)

    @inline idx(i, j, k) = (i - 1) * L * L + (j - 1) * L + k
    offsets = ((1,0,0), (-1,0,0), (0,1,0), (0,-1,0), (0,0,1), (0,0,-1))
    cands = Int[]
    sizehint!(cands, 6)

    for i in 1:L, j in 1:L, k in 1:L
        site = idx(i, j, k)
        empty!(cands)
        for (di, dj, dk) in offsets
            ni, nj, nk = i + di, j + dj, k + dk
            if bc == Periodic
                push!(cands, idx(wrap(ni, L), wrap(nj, L), wrap(nk, L)))
            else
                inbounds3d(ni, nj, nk, L) && push!(cands, idx(ni, nj, nk))
            end
        end
        _pack_neighbors!(nb_table, degrees, site, cands)

        color = mod(i + j + k, 2) + 1
        push!(sub_lists[color], Int32(site))

        cx[site] = Float64(j - 1)
        cy[site] = Float64(i - 1)
        ci[site] = Int32(i)
        cj[site] = Int32(j)
        bid[site] = Int8(k)
    end
    CubicLattice(L, sp, nb_table, degrees, sub_lists, cx, cy, ci, cj, bid, bc)
end

function spin_matrix(lat::CubicLattice)
    L = lat.L
    k_slice = max(1, L ÷ 2)
    mat = zeros(Int8, L, L)
    @inbounds for i in 1:L, j in 1:L
        idx_val = (i - 1) * L * L + (j - 1) * L + k_slice
        mat[i, j] = lat.spins[idx_val]
    end
    mat
end

# ── Factory function ────────────────────────────────────────────────────────
function create_lattice(name::String, L::Int; bc::BoundaryCondition=Periodic)
    if name == "Square"
        SquareLattice(L; bc=bc)
    elseif name == "Triangular"
        TriangularLattice(L; bc=bc)
    elseif name == "Honeycomb"
        HoneycombLattice(L; bc=bc)
    elseif name == "Kagome"
        KagomeLattice(L; bc=bc)
    elseif name == "Cubic"
        CubicLattice(L; bc=bc)
    else
        error("Unknown lattice type: $name")
    end
end

const LATTICE_NAMES = ["Square", "Triangular", "Honeycomb", "Kagome", "Cubic"]
