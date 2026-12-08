# Compare every new DNS example with the unchanged Julia ELES package.
using ELES, DelimitedFiles, LinearAlgebra, Printf
BLAS.set_num_threads(1)
root=dirname(@__DIR__);out=joinpath(root,"results_v2")
files=filter(f->endswith(f,"_evaluation_layers.csv"),readdir(out))
open(joinpath(out,"julia_eles_check.csv"),"w") do io
    println(io,"case,max_velocity_difference,max_flux_difference,series_tail")
    for file in files
        stem=replace(file,"_evaluation_layers.csv"=>"")
        a=readdlm(joinpath(out,file),',',Float64;skipstart=1)
        b=readdlm(joinpath(out,stem*"_prediction.csv"),',',Float64;skipstart=1)
        W=b[:,2]+im*b[:,3];Q=b[:,4]+im*b[:,5]
        model=LayerModel(a[:,1];kind=:linear)
        sol=solve_layered(model,a[:,2],.1im,W[1],W[end];order=64)
        ew=maximum(abs.(field(sol,b[:,1]).-W));eq=maximum(abs.(flux(sol,b[:,1]).-Q))
        tail=series_tail(sol)
        @assert ew<1e-10 && eq<1e-11 && tail<1e-12
        println(io,join((stem,ew,eq,tail),','))
        @printf("%s W %.2e Q %.2e\n",stem,ew,eq)
    end
end
