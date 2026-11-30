# ============================================================================
# Ising Model (v2) — Hamiltonian, Fast Flat-Table Local Energy, Magnetization
# ============================================================================

struct IsingModel
    J::Float64    # coupling constant (positive = ferromagnetic, negative = antiferromagnetic)
    h::Float64    # external longitudinal magnetic field
end

IsingModel(; J=1.0, h=0.0) = IsingModel(Float64(J), Float64(h))

"""
Compute integer bond sum Σ_{⟨ij⟩} sᵢsⱼ (each bond counted once).
Runs in O(zN) with zero heap allocations using flat `neighbors_table`.
"""
function bond_energy_sum(lat::AbstractLattice)::Int64
    E_bond = Int64(0)
    N = nsites(lat)
    s = spins(lat)
    nb_tab = neighbors_table(lat)
    @inbounds for i in 1:N
        si = Int64(s[i])
        d = degree(lat, i)
        for k in 1:d
            j = Int(nb_tab[k, i])
            if j > i
                E_bond += si * Int64(s[j])
            end
        end
    end
    return E_bond
end

"""
Total energy: H = -J Σ_{⟨ij⟩} sᵢsⱼ - h Σᵢ sᵢ
Each bond counted once.
"""
function energy(model::IsingModel, lat::AbstractLattice)::Float64
    E_bond = bond_energy_sum(lat)
    M_tot  = magnetization(lat)
    return -model.J * Float64(E_bond) - model.h * Float64(M_tot)
end

"""Energy per spin."""
energy_per_spin(model::IsingModel, lat::AbstractLattice) = energy(model, lat) / nsites(lat)

"""
Sum of neighbor spins Σ_{j ∈ ∂i} sⱼ for site `i`.
"""
@inline function neighbor_spin_sum(lat::AbstractLattice, i::Int)::Int
    s = spins(lat)
    nb_tab = neighbors_table(lat)
    d = degree(lat, i)
    nb_sum = 0
    @inbounds for k in 1:d
        nb_sum += Int(s[nb_tab[k, i]])
    end
    return nb_sum
end

"""
Local energy contribution of site `i`:
  eᵢ = -J sᵢ Σ_{j ∈ ∂i} sⱼ - h sᵢ
"""
@inline function local_energy(model::IsingModel, lat::AbstractLattice, i::Int)::Float64
    @inbounds si = Float64(spins(lat)[i])
    nb_sum = Float64(neighbor_spin_sum(lat, i))
    return -si * (model.J * nb_sum + model.h)
end

"""
Local energy change ΔE for flipping spin at site `i` (sᵢ → -sᵢ):
  ΔE = 2 sᵢ (J Σⱼ sⱼ + h)
"""
@inline function delta_energy(model::IsingModel, lat::AbstractLattice, i::Int)::Float64
    @inbounds si = Float64(spins(lat)[i])
    nb_sum = Float64(neighbor_spin_sum(lat, i))
    return 2.0 * si * (model.J * nb_sum + model.h)
end

"""Total magnetization M = Σᵢ sᵢ."""
function magnetization(lat::AbstractLattice)::Int64
    s = spins(lat)
    m = Int64(0)
    @inbounds @simd for i in eachindex(s)
        m += Int64(s[i])
    end
    return m
end

"""Magnetization per spin."""
magnetization_per_spin(lat::AbstractLattice) = Float64(magnetization(lat)) / nsites(lat)

"""Absolute magnetization per spin."""
abs_magnetization_per_spin(lat::AbstractLattice) = abs(Float64(magnetization(lat))) / nsites(lat)
