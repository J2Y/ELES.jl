# Compare against a 256-bit calculation for archived viscosity/grid inputs.
using DelimitedFiles, Test, Printf
include(joinpath(@__DIR__, "WallEkman.jl"))
using .WallEkman

refdir = joinpath(@__DIR__, "reference")
ins = readdlm(joinpath(refdir,"inputs.csv"),',',Any,'\n';skipstart=1)
out = readdlm(joinpath(refdir,"outputs.csv"),',',Any,'\n';skipstart=1)
interior = Float64[]; allinterior = Float64[]; topq = Float64[]; oldtopw = Float64[]; oldtopq = Float64[]
for name in ("baseline", "W_max"), level in (1,2,4)
    ii = ins[(ins[:,1] .== name) .& (ins[:,2] .== level),:]
    oo = out[(out[:,1] .== name) .& (out[:,2] .== level),:]
    z = Float64.(ii[:,4]); k = Float64.(ii[:,5]); x = Float64.(oo[:,4])
    wc = complex.(Float64.(oo[:,5]),Float64.(oo[:,6]))
    qc = complex.(Float64.(oo[:,7]),Float64.(oo[:,8]))
    w,q = solve_profile(z,k,x)
    wb,qb = setprecision(BigFloat,256) do
        solve_profile(BigFloat.(z),BigFloat.(k),BigFloat.(x))
    end
    idx = findall(x .<= 2.0)
    push!(interior,Float64(maximum(abs.(vcat(w[idx]-wb[idx],q[idx]-qb[idx])))))
    idxall = findall(x .< 4.0)
    push!(allinterior,Float64(maximum(abs.(vcat(w[idxall]-wb[idxall],q[idxall]-qb[idxall])))))
    push!(topq,Float64(abs(q[end]-qb[end])))
    push!(oldtopw,Float64(abs(wc[end]-wb[end])))
    push!(oldtopq,Float64(abs(qc[end]-qb[end])))
    @test w[end] == 0
end
@printf("Julia max error x<=2 vs 256-bit: %.17g\n",maximum(interior))
@printf("Julia max error x<4 vs 256-bit: %.17g\n",maximum(allinterior))
@printf("Julia max top flux error vs 256-bit: %.17g\n",maximum(topq))
@printf("C historical max top wind error vs 256-bit: %.17g\n",maximum(oldtopw))
@printf("C historical max top flux error vs 256-bit: %.17g\n",maximum(oldtopq))
@test maximum(interior) < 1e-13
@test maximum(allinterior) < 1e-12
@test maximum(topq) < 1e-15
