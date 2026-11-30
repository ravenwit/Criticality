using Test
using Statistics

if !isdefined(@__MODULE__, :IsingPhaseSim)
    push!(LOAD_PATH, joinpath(@__DIR__, "..", "src"))
    include(joinpath(@__DIR__, "..", "src", "IsingPhaseSim.jl"))
    using .IsingPhaseSim
end

@testset "Analysis, Exact Partition Function & v2 Algorithms" begin

    # ── 1. Exact 2×2 Square Lattice Partition Function Benchmark ─────────
    @testset "Exact 2×2 Square Lattice Partition Function vs MCMC" begin
        # On L=2 with Periodic boundaries (and deduplicated neighbors), each of the N=4 sites
        # has 2 neighbors (4 unique undirected bonds: (1,2), (3,4), (1,3), (2,4)).
        lat = SquareLattice(2; bc=Periodic)
        model = IsingModel(J=1.0, h=0.4)
        T = 2.5
        β = 1.0 / T

        # Enumerate all 2^4 = 16 states exactly
        Z = 0.0
        E_exact = 0.0
        M_exact = 0.0
        absM_exact = 0.0
        for mask in 0:15
            for k in 1:4
                spins(lat)[k] = ((mask >> (k - 1)) & 1) == 1 ? Int8(1) : Int8(-1)
            end
            e = energy(model, lat)
            m = Float64(magnetization(lat))
            w = exp(-β * e)
            Z += w
            E_exact += (e / 4.0) * w
            M_exact += (m / 4.0) * w
            absM_exact += (abs(m) / 4.0) * w
        end
        E_exact /= Z
        M_exact /= Z
        absM_exact /= Z

        # Test Metropolis, Glauber, Checkerboard, Wolff (with h != 0!), and Swendsen-Wang (with h != 0!)
        for algo in (:metropolis, :glauber, :checkerboard, :wolff, :swendsen_wang)
            randomize!(lat)
            ws = MCWorkspace(nsites(lat), coordination(lat))
            for _ in 1:2000
                mc_sweep!(lat, model, β, algo, ws)
            end
            e_acc = 0.0
            m_acc = 0.0
            n_samp = 15000
            for _ in 1:n_samp
                mc_sweep!(lat, model, β, algo, ws)
                e_acc += energy_per_spin(model, lat)
                m_acc += magnetization_per_spin(lat)
            end
            @test isapprox(e_acc / n_samp, E_exact, atol=0.04)
            @test isapprox(m_acc / n_samp, M_exact, atol=0.04)
        end
    end

    # ── 2. Cluster Identification & Percolation ──────────────────────────
    @testset "Cluster Identification (Hoshen-Kopelman)" begin
        lat = SquareLattice(8; bc=Periodic)
        all_up!(lat)
        cl = identify_clusters(lat; fk_bonds=false)
        @test cl.n_clusters == 1
        @test cl.max_cluster_size == 64
        @test cl.spanning_cluster_id == 1
    end

    # ── 3. Parallel Tempering & Wang-Landau ──────────────────────────────
    @testset "Parallel Tempering & Wang-Landau" begin
        replicas = [TriangularLattice(6; bc=Periodic) for _ in 1:4]
        betas = [1.0 / T for T in [1.5, 2.2, 3.0, 4.5]]
        model = IsingModel(J=-1.0, h=0.0) # Frustrated antiferromagnet!
        for p in 1:10
            parallel_tempering_step!(replicas, model, betas; base_algo=:metropolis, parity=p)
        end
        @test all(r -> all(s -> s ∈ (-1, 1), spins(r)), replicas)

        # Wang-Landau on L=4 Square Lattice
        lat_wl = SquareLattice(4; bc=Periodic)
        wl_res = wang_landau_simulation(lat_wl, IsingModel(J=1.0, h=0.0); max_sweeps=600)
        @test length(wl_res.E_values) > 2
        thermo_low  = wl_res.reweight(0.5)
        thermo_high = wl_res.reweight(10.0)
        @test thermo_low.E < thermo_high.E
        @test thermo_low.Cv ≥ 0.0
    end

    # ── 4. Unbiased Autocorrelation & Madras-Sokal τ_int (BUG-05 Fix) ────
    @testset "Autocorrelation & Madras-Sokal τ_int" begin
        # Synthetic AR(1) process: x_{t} = φ x_{t-1} + ε_t with φ = 0.7
        # Analytical τ_int = 0.5 + φ / (1 - φ) = 0.5 + 0.7 / 0.3 = 2.8333...
        φ = 0.7
        N_ts = 20000
        x = zeros(Float64, N_ts)
        for t in 2:N_ts
            x[t] = φ * x[t - 1] + randn()
        end
        C = autocorrelation(x; max_lag=50)
        @test C[1] ≈ 1.0
        @test isapprox(C[2], φ, atol=0.05)

        tau = integrated_autocorrelation_time(x; max_lag=100)
        tau_exact = 0.5 + φ / (1.0 - φ)
        @test isapprox(tau, tau_exact, atol=0.45)
    end

    # ── 5. 2D Structure Factor S(q) & Second-Moment ξ_2nd (BUG-01 Fix) ───
    @testset "Structure Factor S(q) & Correlation Length ξ" begin
        lat = SquareLattice(16; bc=Periodic)
        all_up!(lat)
        Sq = structure_factor_2d(lat)
        @test size(Sq) == (16, 16)
        @test maximum(Sq) ≈ 256.0

        # Random paramagnetic configuration should have small correlation length
        randomize!(lat)
        xi_rand = correlation_length(lat)
        @test 0.0 ≤ xi_rand < 8.0
    end

    # ── 6. Block-Spin Renormalization Group Tower ────────────────────────
    @testset "Block-Spin Renormalization Group" begin
        lat = SquareLattice(16; bc=Periodic)
        all_up!(lat)
        rg = block_spin_rg(lat; max_steps=3)
        @test length(rg.levels) == 4
        @test size(rg.levels[1]) == (16, 16)
        @test size(rg.levels[2]) == (8, 8)
        @test size(rg.levels[3]) == (4, 4)
        @test size(rg.levels[4]) == (2, 2)
        @test all(c -> c ≈ 1.0, rg.nn_correlations)
    end

    # ── 7. Interpolated Finite-Size Scaling & Data Collapse (BUG-04 Fix) ─
    @testset "Interpolated Finite-Size Scaling & Universal Collapse" begin
        # Construct synthetic scaling curves with known Tc = 2.269, β/ν = 0.125, γ/ν = 1.75
        Tc_true = 2.269185
        beta_nu_true = 0.125
        gamma_nu_true = 1.75
        Ts = collect(range(2.0, 2.5, length=26))

        sweeps = SweepResult[]
        for L in (8, 16, 32)
            # U4 crossing exactly at Tc_true with slope proportional to L
            u4 = [0.61 - 0.15 * L * (t - Tc_true) for t in Ts]
            absm = [L^(-beta_nu_true) * exp(-0.2 * L * (t - Tc_true)) for t in Ts]
            chi = [L^(gamma_nu_true) * exp(-0.5 * (L * (t - Tc_true))^2) for t in Ts]
            push!(sweeps, SweepResult(Ts, zeros(length(Ts)), absm, zeros(length(Ts)), chi, u4, L, "Square"))
        end

        fss = finite_size_scaling(sweeps)
        @test isapprox(fss.Tc, Tc_true, atol=1e-4)
        @test isapprox(fss.beta_nu, beta_nu_true, atol=1e-3)
        @test isapprox(fss.gamma_nu, gamma_nu_true, atol=0.04)

        collapsed = universal_data_collapse(sweeps; Tc=Tc_true, beta_nu=beta_nu_true, gamma_nu=gamma_nu_true, nu=1.0)
        @test length(collapsed) == 3
    end

    # ── 8. Jackknife Error & Free Energy Landscape ───────────────────────
    @testset "Jackknife & Free Energy Landscape" begin
        samples = randn(1000) .+ 5.0
        err = jackknife_error(mean, samples; n_blocks=20)
        @test isapprox(err, std(samples) / sqrt(1000), atol=0.02)

        fe = free_energy_landscape(clamp.(randn(500) .* 0.3, -1.0, 1.0); n_bins=21)
        @test length(fe.m_centers) == 21
        @test minimum(fe.F_m) ≈ 0.0
    end
end
