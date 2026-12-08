#!/usr/bin/env julia
# Verify saved nodal profiles without running the optimizer again.
using ELES, JSON, LinearAlgebra, Printf, SHA
include(joinpath(@__DIR__, "dns_upper_boundary.jl"))

length(ARGS) == 1 || error("Usage: julia --project=paper_reproducibility/shared paper_reproducibility/chapter_5_dns/check_table9_replay.jl DNS_SOURCE_DIR")
saved = JSON.parsefile(joinpath(@__DIR__, "table9_julia.json"))
fits = saved["fits"]
length(fits) == 18 || error("Expected 18 saved fits; got $(length(fits))")
all(f["converged"] for f in fits) || error("At least one saved fit was not converged")
seen = Set{Tuple{String,String}}()
maxerrors = Dict(k => 0.0 for k in ("wind_percent", "stress_percent", "bottom_percent", "top_flux_magnitude"))
for f in fits
    path = joinpath(ARGS[1], f["source_file"])
    bytes2hex(sha256(read(path))) == f["source_sha256"] || error("Input hash mismatch: $path")
    key = (f["source_file"], f["boundary"])
    key ∉ seen || error("Duplicate fit $key")
    push!(seen, key)
    ref = load_case(path)
    label = f["boundary"]
    case, top = if label == "reference"
        (ref, :wind)
    elseif label == "full-top wind"
        (load_case(path; zmax=99.0), :wind)
    elseif label == "zero-top flux"
        (ref, :flux)
    else
        error("Unrecognized boundary condition $label")
    end
    theta = log.(f["nodal_viscosity"])
    sol = boundary_solve(case, theta, top)
    wind = wind_at(sol, ref.x)
    q = flux_at(sol, ref.x)
    test = [j for j in 2:length(ref.x)-1 if (j-1)%4 == 3]
    actual = Dict("wind_percent" => 100*sqrt(sum(abs2, wind[test]-ref.W[test])/length(test)),
                  "stress_percent" => 100*norm(q-ref.Q)/norm(ref.Q),
                  "bottom_percent" => 100*abs(q[1]-ref.Q[1])/abs(ref.Q[1]),
                  "top_flux_magnitude" => abs(flux_at(sol,[case.x[end]])[1]))
    for (name, value) in actual
        difference = abs(value-f[name])
        maxerrors[name] = max(maxerrors[name], difference)
        tolerance = name == "top_flux_magnitude" ? 1e-12 : 1e-9
        difference <= tolerance || error("Replay failed for $key $name: stored=$(f[name]), replay=$value, difference=$difference")
    end
end
length(unique(first(k) for k in seen)) == 6 || error("Expected six distinct source cases")
for name in ("wind_percent", "stress_percent", "bottom_percent", "top_flux_magnitude")
    @printf("maximum absolute discrepancy in %s: %.12g\n", name, maxerrors[name])
end
println("All 18 saved fits replayed successfully; no optimization was run.")
