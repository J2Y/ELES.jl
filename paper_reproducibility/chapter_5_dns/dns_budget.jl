#!/usr/bin/env julia
# Recompute the Figure 6 flux-error budget and pointwise percentiles in Julia.
# Inputs may be the archived wind-conditioned ensemble or new Julia samples.
using NPZ, Statistics, LinearAlgebra, DelimitedFiles, Printf
include(joinpath(@__DIR__,"dns_verify.jl"))

function integrate_pchip(x, y)
    dr=pchip_slopes(x,real.(y)); di=pchip_slopes(x,imag.(y))
    d=complex.(dr,di); out=zeros(ComplexF64,length(x))
    for i in 1:length(x)-1
        h=x[i+1]-x[i]
        out[i+1]=out[i]+h*((y[i]+y[i+1])/2+h*(d[i]-d[i+1])/12)
    end
    out
end

function budget(dns_csv, archive_file, out_file)
    d=readdlm(dns_csv,',',Float64;skipstart=1)
    x=d[:,1]; z=d[:,2]; wd=complex.(d[:,3],d[:,4]).-1
    qd=complex.(d[:,5],d[:,6]); source=npzread(archive_file)
    all(x .== vec(source["x"])) && all(z .== vec(source["z"])) || error("Ensemble grid differs from DNS grid")
    wm=source["wind"].-1; qm=source["stress"]
    size(wm)==size(qm) && size(wm,2)==length(x) || error("Unexpected ensemble dimensions")
    n=size(wm,1); gamma=.1im
    idns=integrate_pchip(x,wd)
    model_integral=zeros(ComplexF64,size(wm))
    for i in 1:n
        model_integral[i,:]=integrate_pchip(x,view(wm,i,:))
    end
    err=qm .- permutedims(qd)
    off=repeat(err[:,1],1,length(x))
    wind=gamma .* (model_integral .- permutedims(idns))
    dns=-(qd .- qd[1] .- gamma.*idns)
    model_residual=qm .- qm[:,1] .- gamma.*model_integral
    residual=maximum(abs.(err .- off .- wind .- permutedims(dns) .- model_residual))
    residual <= 1e-14 || error("Flux budget identity residual $residual")
    edges=exp.(range(log(x[1]),log(x[end]);length=7));edges[1]=x[1];edges[end]=x[end]
    ex,k=refined_linear_layers(edges,vec(source["baseline"]))
    sol=solve_layered(LayerModel(ex;kind=:linear),k,gamma,wd[1],wd[end];order=40)
    wb=field(sol,x); qb=flux(sol,x); ib=integrate_pchip(x,wb)
    result=Dict{String,Any}("x"=>x,"z"=>z,"quantiles"=>[5,50,95],"dns_term"=>dns,
        "baseline_error"=>qb-qd,"baseline_offset"=>fill(qb[1]-qd[1],length(x)),
        "baseline_wind"=>gamma.*(ib-idns),"baseline_model_residual"=>qb.-qb[1].-gamma.*ib)
    for (name,arr) in (("error",err),("offset",off),("wind",wind),("model_residual",model_residual))
        for (label,part) in (("real",real),("imag",imag))
            qq=Matrix{Float64}(undef,3,length(x))
            for j in eachindex(x)
                qq[:,j]=quantile(part.(view(arr,:,j)),[.05,.5,.95])
            end
            result[name*"_"*label]=qq
        end
    end
    mkpath(dirname(out_file)); npzwrite(out_file,result)
    @printf("%d profiles; maximum budget identity residual %.3e; wrote %s\n",n,residual,out_file)
    result
end

function main(args=ARGS)
    length(args)==3 || error("Usage: julia --project=<Julia env> dns_budget.jl <DNS CSV> <wind samples.npz> <output.npz>")
    budget(args...)
end

if abspath(PROGRAM_FILE)==@__FILE__
    main()
end
