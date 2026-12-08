# Exercise the Julia sampler from fresh seeds, independently of the archived
# NumPy samples. Small counts make this a smoke test rather than a statistical
# study; random streams and samples are intentionally different from NumPy's.
using Test
include(joinpath(@__DIR__, "..", "WallStudy.jl"))
using .WallStudy
const WE = WallStudy.WallEkman
ex=WE.Experiment(level=2)
for mode in (:W,:F)
    a=sample(ex,mode,2; seed=17)
    b=sample(ex,mode,2; seed=17)
    @test a.coefficients == b.coefficients
    for v in eachrow(a.coefficients)
        d=diagnostics(ex,v,mode)
        @test maximum(abs,d.equal) < 1e-8
        @test minimum(d.ineq)>-1e-8
        mode === :W && @test d.wind_rms <= .0098
    end
    println(mode, ": ", size(a.coefficients,1), " accepted in ", a.attempts,
            " attempts; rerunning the same Julia seed reproduced the vectors")
end
