# New local searches from the reference profile, compared with the original
# 800-layer W/F endpoints. NLopt native SLSQP is called through Julia; these
# runs use the Julia kernel and do not reproduce original optimizer iterations.
using DelimitedFiles, Test
include(joinpath(@__DIR__,"..","WallSLSQP.jl"))
using .WallSLSQP
const WE=WallSLSQP.WallStudy.WallEkman
rows, header=readdlm(joinpath(@__DIR__,"wall_extrema_reference.csv"),',',Any,'\n';header=true)
cols=Dict(string(v)=>i for (i,v) in enumerate(vec(header)))
ex=WE.Experiment(level=2)
for row in eachrow(rows)
    Int(row[cols["level"]])==2 || continue
    label=string(row[cols["case"]]); mode=startswith(label,"W") ? :W : :F
    sign=endswith(label,"min") ? 1.0 : -1.0
    refname=mode===:W ? "flux_change_percent" : "veer_change_deg"
    ref=Float64(row[cols[refname]])
    t=@elapsed sol=optimize_slsqp(ex,mode;sign)
    actual=mode===:W ? sol.diagnostics.flux_change_percent : sol.diagnostics.veer_change_deg
    @test sol.feasible
    @test sol.status in (:XTOL_REACHED,:FTOL_REACHED,:SUCCESS,:STOPVAL_REACHED)
    @test abs(actual-ref)<1e-6
    println(label, ": Julia=",actual,", archived=",ref,", absolute difference=",abs(actual-ref),
            ", constraint violation=",sol.violation,", status=",sol.status,
            ", evaluations=",sol.evaluations,", seconds=",t)
end
