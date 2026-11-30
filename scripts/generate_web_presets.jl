# ============================================================================
# CLI Generator: Exports High-Precision Multi-Size Sweep Presets for Web App
# Usage: julia scripts/generate_web_presets.jl
# ============================================================================

push!(LOAD_PATH, joinpath(@__DIR__, "..", "src"))
include(joinpath(@__DIR__, "..", "src", "IsingPhaseSim.jl"))
using .IsingPhaseSim

function format_json_float(x::Float64)
    if isnan(x) || isinf(x)
        return "0.0"
    end
    return string(round(x, digits=5))
end

function generate_presets()
    lattices = ["Square", "Triangular", "Honeycomb", "Kagome"]
    sizes = [8, 16, 24, 32]
    model = IsingModel(J=1.0, h=0.0)

    out_path = joinpath(@__DIR__, "..", "web", "public", "data", "presets", "presets.json")
    mkpath(dirname(out_path))

    io = IOBuffer()
    println(io, "{")

    for (li, lat_name) in enumerate(lattices)
        dummy_lat = create_lattice(lat_name, 4; bc=Periodic)
        tc = critical_temperature(dummy_lat)
        t_min = round(tc * 0.65, digits=3)
        t_max = round(tc * 1.38, digits=3)
        t_range = range(t_min, t_max, length=22)

        println("Generating preset sweeps for $lat_name (Tc ≈ $(round(tc, digits=4)))...")
        println(io, "  \"$lat_name\": [")

        for (si, L) in enumerate(sizes)
            # Use Swendsen-Wang multi-cluster updates for unbiased rapid equilibration near Tc
            raw = run_temperature_sweep(
                lat_name, L, model;
                bc=Periodic,
                algo=:swendsen_wang,
                T_range=t_range,
                n_therm=220,
                n_measure=450,
                n_skip=1
            )
            res = compute_sweep_results(raw, L, lat_name)

            println(io, "    {")
            println(io, "      \"lattice\": \"$lat_name\",")
            println(io, "      \"L\": $L,")
            println(io, "      \"Tc\": $(format_json_float(tc)),")
            println(io, "      \"points\": [")

            n_pts = length(res.T)
            for pi in 1:n_pts
                comma_pt = pi < n_pts ? "," : ""
                println(io,
                    "        {\"T\": $(format_json_float(res.T[pi])), " *
                    "\"E\": $(format_json_float(res.E[pi])), " *
                    "\"absM\": $(format_json_float(res.absM[pi])), " *
                    "\"Cv\": $(format_json_float(res.Cv[pi])), " *
                    "\"chi\": $(format_json_float(res.chi[pi])), " *
                    "\"U4\": $(format_json_float(res.U4[pi])), " *
                    "\"xi\": $(format_json_float(res.xi[pi]))}$comma_pt"
                )
            end

            comma_sz = si < length(sizes) ? "," : ""
            println(io, "      ]")
            println(io, "    }$comma_sz")
        end

        comma_lat = li < length(lattices) ? "," : ""
        println(io, "  ]$comma_lat")
    end

    println(io, "}")
    write(out_path, take!(io))
    println("Wrote high-precision preset curves to $out_path")
end

generate_presets()
