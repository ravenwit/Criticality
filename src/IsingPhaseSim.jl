module IsingPhaseSim

using Statistics
using Random
using LinearAlgebra
using Markdown

# ── Core simulation modules ──────────────────────────────────────────────────
include("lattices.jl")
include("ising.jl")
include("montecarlo.jl")
include("observables.jl")
include("analysis.jl")

# Optional WGLMakie GUI loader (loads WGLMakie lazily when launch_gui is called)
function launch_gui(; port=8080)
    @eval Main begin
        using WGLMakie, Observables
    end
    include(joinpath(@__DIR__, "gui.jl"))
    Base.invokelatest(_launch_gui_impl; port=port)
end

# ── Public API (v2) ──────────────────────────────────────────────────────────
export
    # Lattice types & constructors
    AbstractLattice, BoundaryCondition, Periodic, Open,
    SquareLattice, TriangularLattice, HoneycombLattice, KagomeLattice, CubicLattice,
    create_lattice, LATTICE_NAMES,
    # Lattice interface
    nsites, neighbors, neighbors_table, degree, coordination, is_bipartite,
    num_sublattices, sublattice_sites, site_position, unit_cell_coords,
    critical_temperature, randomize!, all_up!, all_down!, boundary, spins,
    spin_matrix, lattice_name,
    # Ising model
    IsingModel, bond_energy_sum, neighbor_spin_sum, local_energy,
    energy, energy_per_spin, delta_energy,
    magnetization, magnetization_per_spin, abs_magnetization_per_spin,
    # Monte Carlo & Cluster Algorithms
    MCWorkspace,
    metropolis_sweep!, metropolis_step!, glauber_sweep!, checkerboard_sweep!,
    wolff_step!, wolff_sweep!, swendsen_wang_sweep!, identify_clusters,
    parallel_tempering_step!, wang_landau_simulation,
    mc_sweep!, run_temperature_sweep,
    # Observables & Error Analysis
    ObservableSet, record!, nsamples,
    mean_energy, mean_abs_magnetization, mean_magnetization,
    specific_heat, susceptibility, binder_cumulant,
    jackknife_error, free_energy_landscape,
    SweepResult, compute_sweep_results,
    # Critical Analysis & Renormalization Group
    autocorrelation, integrated_autocorrelation_time,
    structure_factor_2d, spatial_correlation, correlation_length,
    block_spin_rg, finite_size_scaling, universal_data_collapse,
    # GUI
    launch_gui

end # module
