using Test

push!(LOAD_PATH, joinpath(@__DIR__, "..", "src"))
include(joinpath(@__DIR__, "..", "src", "IsingPhaseSim.jl"))
using .IsingPhaseSim

@testset "Lattice Tests (v2)" begin

    # ── Square Lattice ───────────────────────────────────────────────────
    @testset "Square Lattice PBC & Euclidean Coords" begin
        L = 8
        lat = SquareLattice(L; bc=Periodic)
        @test nsites(lat) == L^2
        @test coordination(lat) == 4
        @test boundary(lat) == Periodic
        @test lattice_name(lat) == "Square"
        @test is_bipartite(lat) == true
        @test critical_temperature(lat) ≈ 2.0 / log(1.0 + sqrt(2.0))

        for i in 1:nsites(lat)
            @test length(neighbors(lat, i)) == 4
            @test i ∉ neighbors(lat, i)
            for j in neighbors(lat, i)
                @test i ∈ neighbors(lat, Int(j))
            end
        end

        # Chromatic sublattice partition validity: no two sites in same sublattice are neighbors
        for c in 1:num_sublattices(lat)
            s_set = Set(Int.(sublattice_sites(lat, c)))
            for u in s_set
                for v in neighbors(lat, u)
                    @test Int(v) ∉ s_set
                end
            end
        end

        mat = spin_matrix(lat)
        @test size(mat) == (L, L)
    end

    @testset "Square Lattice OBC & L=2 Deduplication (BUG-06 Fix)" begin
        L = 8
        lat = SquareLattice(L; bc=Open)
        @test nsites(lat) == L^2
        @test boundary(lat) == Open
        @test length(neighbors(lat, 1)) == 2
        @test length(neighbors(lat, 2)) == 3
        interior_idx = (L ÷ 2 - 1) * L + L ÷ 2
        @test length(neighbors(lat, interior_idx)) == 4

        for i in 1:nsites(lat)
            for j in neighbors(lat, i)
                @test i ∈ neighbors(lat, Int(j))
            end
        end

        # L=2 Periodic deduplication test (BUG-06)
        lat2 = SquareLattice(2; bc=Periodic)
        for i in 1:nsites(lat2)
            nbs = collect(neighbors(lat2, i))
            @test length(nbs) == length(unique(nbs)) == 2
        end
    end

    # ── Triangular Lattice ───────────────────────────────────────────────
    @testset "Triangular Lattice PBC, OBC & Unit Bond Lengths" begin
        L = 6
        lat = TriangularLattice(L; bc=Periodic)
        @test nsites(lat) == L^2
        @test coordination(lat) == 6
        @test is_bipartite(lat) == false
        @test critical_temperature(lat) ≈ 4.0 / log(3.0)

        for i in 1:nsites(lat)
            @test length(neighbors(lat, i)) == 6
            for j in neighbors(lat, i)
                @test i ∈ neighbors(lat, Int(j))
            end
        end

        # Tripartite coloring check (L=6 is divisible by 3)
        for c in 1:num_sublattices(lat)
            s_set = Set(Int.(sublattice_sites(lat, c)))
            for u in s_set
                for v in neighbors(lat, u)
                    @test Int(v) ∉ s_set
                end
            end
        end

        # Check interior Euclidean bond lengths == 1.0 under OBC
        lat_obc = TriangularLattice(L; bc=Open)
        mid = (L ÷ 2 - 1) * L + L ÷ 2
        @test length(neighbors(lat_obc, mid)) == 6
        x0, y0 = site_position(lat_obc, mid)
        for j in neighbors(lat_obc, mid)
            xj, yj = site_position(lat_obc, Int(j))
            @test hypot(xj - x0, yj - y0) ≈ 1.0 atol=1e-12
        end
    end

    # ── Honeycomb Lattice ────────────────────────────────────────────────
    @testset "Honeycomb Lattice PBC, OBC & Unit Bond Lengths" begin
        L = 6
        lat = HoneycombLattice(L; bc=Periodic)
        @test nsites(lat) == 2 * L^2
        @test coordination(lat) == 3
        @test is_bipartite(lat) == true
        @test critical_temperature(lat) ≈ 2.0 / log(2.0 + sqrt(3.0))

        for i in 1:nsites(lat)
            @test length(neighbors(lat, i)) == 3
            for j in neighbors(lat, i)
                @test i ∈ neighbors(lat, Int(j))
            end
        end

        # Bipartite check
        for c in 1:num_sublattices(lat)
            s_set = Set(Int.(sublattice_sites(lat, c)))
            for u in s_set
                for v in neighbors(lat, u)
                    @test Int(v) ∉ s_set
                end
            end
        end

        # OBC symmetry & Euclidean bond length check
        lat_obc = HoneycombLattice(L; bc=Open)
        for i in 1:nsites(lat_obc)
            xi, yi = site_position(lat_obc, i)
            for j in neighbors(lat_obc, i)
                @test i ∈ neighbors(lat_obc, Int(j))
                xj, yj = site_position(lat_obc, Int(j))
                @test hypot(xj - xi, yj - yi) ≈ 1.0 atol=1e-12
            end
        end
    end

    # ── Kagome Lattice ───────────────────────────────────────────────────
    @testset "Kagome Lattice PBC, OBC & Unit Bond Lengths" begin
        L = 6
        lat = KagomeLattice(L; bc=Periodic)
        @test nsites(lat) == 3 * L^2
        @test coordination(lat) == 4
        @test is_bipartite(lat) == false
        @test critical_temperature(lat) ≈ 4.0 / log(3.0 + 2.0 * sqrt(3.0))

        for i in 1:nsites(lat)
            @test length(neighbors(lat, i)) == 4
            for j in neighbors(lat, i)
                @test i ∈ neighbors(lat, Int(j))
            end
        end

        # Tripartite basis coloring check
        for c in 1:num_sublattices(lat)
            s_set = Set(Int.(sublattice_sites(lat, c)))
            for u in s_set
                for v in neighbors(lat, u)
                    @test Int(v) ∉ s_set
                end
            end
        end

        # OBC symmetry & Euclidean bond length check
        lat_obc = KagomeLattice(L; bc=Open)
        for i in 1:nsites(lat_obc)
            xi, yi = site_position(lat_obc, i)
            for j in neighbors(lat_obc, i)
                @test i ∈ neighbors(lat_obc, Int(j))
                xj, yj = site_position(lat_obc, Int(j))
                @test hypot(xj - xi, yj - yi) ≈ 1.0 atol=1e-12
            end
        end
    end

    # ── Cubic Lattice ────────────────────────────────────────────────────
    @testset "Cubic Lattice PBC & OBC" begin
        L = 4
        lat = CubicLattice(L; bc=Periodic)
        @test nsites(lat) == L^3
        @test coordination(lat) == 6
        for i in 1:nsites(lat)
            @test length(neighbors(lat, i)) == 6
            for j in neighbors(lat, i)
                @test i ∈ neighbors(lat, Int(j))
            end
        end

        lat_obc = CubicLattice(L; bc=Open)
        @test length(neighbors(lat_obc, 1)) == 3
        for i in 1:nsites(lat_obc)
            for j in neighbors(lat_obc, i)
                @test i ∈ neighbors(lat_obc, Int(j))
            end
        end
    end

    # ── Spin operations & Factory ────────────────────────────────────────
    @testset "Spin operations & Factory" begin
        lat = SquareLattice(4; bc=Periodic)
        all_up!(lat)
        @test all(spins(lat) .== 1)
        all_down!(lat)
        @test all(spins(lat) .== -1)
        randomize!(lat)
        @test all(s -> s ∈ (-1, 1), spins(lat))

        for name in LATTICE_NAMES
            l = create_lattice(name, 4; bc=Periodic)
            @test l isa AbstractLattice
            @test lattice_name(l) == name
        end
    end
end
