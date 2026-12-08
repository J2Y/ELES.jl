# Evaluate the published optimum coefficients with the Julia kernel. The CSV
# transcribes results.json/results_1600.json, including reference amplitudes.
# This tests model evaluation, not optimizer trajectory or global optimality.
using DelimitedFiles, Test
include(joinpath(@__DIR__, "..", "WallStudy.jl"))
using .WallStudy
const WE = WallStudy.WallEkman

rows, header = readdlm(joinpath(@__DIR__, "wall_extrema_reference.csv"), ',', Any, '\n'; header=true)
names = vec(string.(header))
ix = Dict(name => i for (i,name) in enumerate(names))
maxabs = Dict{String,Float64}()
maxrelative = Dict{String,Float64}()
for row in eachrow(rows)
    lvl=Int(row[ix["level"]]); label=string(row[ix["case"]]); mode=startswith(label,"W") ? :W : :F
    A0=Float64(row[ix["baseline_A"]]); v=Float64[row[ix[name]] for name in ("A","a1","a2","a3","a4","a5","a6")]
    ex=WE.Experiment(level=lvl,A0_override=A0)
    d=diagnostics(ex,v,mode)
    values=Dict("qreal"=>real(d.q0), "qimag"=>imag(d.q0),
                "flux_change_percent"=>d.flux_change_percent,
                "veer_change_deg"=>d.veer_change_deg, "wind_rms"=>d.wind_rms,
                "integral"=>d.integral, "l2"=>d.l2, "h1"=>d.h1,
                "self"=>d.self, "maxk"=>d.maxk)
    for (name, value) in values
        ref=Float64(row[ix[name]]); err=abs(value-ref)
        maxabs[name]=max(get(maxabs,name,0.0),err)
        if abs(ref) > 1e-6
            maxrelative[name]=max(get(maxrelative,name,0.0),err/abs(ref))
        end
        @test err < 2e-10
    end
    @test maximum(abs,d.equal)<2e-7
    @test minimum(d.ineq)>-2e-7
    println("$label, $(length(ex.grid)-1) layers: absolute objective error = ",
            abs((mode===:W ? d.flux_change_percent : d.veer_change_deg)-
                Float64(row[ix[mode===:W ? "flux_change_percent" : "veer_change_deg"]])))
end
println("Maximum absolute errors by metric:")
for name in sort(collect(keys(maxabs)))
    println("  ",name,": ",maxabs[name],"; relative (where |reference| > 1e-6): ",get(maxrelative,name,NaN))
end
