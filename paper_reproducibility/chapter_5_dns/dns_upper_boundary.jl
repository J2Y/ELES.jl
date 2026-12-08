#!/usr/bin/env julia
# Recompute the DNS upper-boundary sensitivity using Julia/ELES.
# The original archived results saved scores, not nodal viscosities. New fits
# are independent local optimizations and are not same-parameter replay tests.
using ELES, Optim, LinearAlgebra, JSON, Printf, SHA
include(joinpath(@__DIR__,"dns_fit.jl"))

function boundary_solve(case,theta,top::Symbol; order=40)
    x=case.x
    edges=exp.(range(log(x[1]),log(x[end]);length=7)); edges[1]=x[1]; edges[end]=x[end]
    ex,kv=refined_linear_layers(edges,exp.(theta)); model=LayerModel(ex;kind=:linear)
    if top===:wind
        return solve_layered(model,kv,case.gamma,case.W[1],case.W[end];order)
    elseif top===:flux
        # ELES currently imposes endpoint values. A linear combination of two
        # Dirichlet solves imposes the zero-flux top without altering ELES.
        a=solve_layered(model,kv,case.gamma,case.W[1],0im;order)
        b=solve_layered(model,kv,case.gamma,0im,1+0im;order)
        coeff=-flux(a,[x[end]])[1]/flux(b,[x[end]])[1]
        return (a,b,coeff)
    end
    throw(ArgumentError("top must be :wind or :flux"))
end
wind_at(sol,x)=sol isa Tuple ? field(sol[1],x)+sol[3]*field(sol[2],x) : field(sol,x)
flux_at(sol,x)=sol isa Tuple ? flux(sol[1],x)+sol[3]*flux(sol[2],x) : flux(sol,x)

function fit_upper(case,ref;top=:wind,iterations=500)
    n=7; coord=range(0.,1.;length=n)
    starts=[log.(fill(.003,n)),log.(case.nu .+ .008 .* sin.(pi.*(coord.*.85 .+ .03)).^2)]
    lo=fill(log(case.nu),n);hi=fill(log(.05),n)
    train=[j for j in 2:length(case.x)-1 if iseven(j-1)]
    wnorm=sqrt(sum(abs2,case.W[train]))
    function objective(theta)
        try
            sol=boundary_solve(case,theta,top)
            wind=(wind_at(sol,case.x[train])-case.W[train])/wnorm
            d=diff(theta); penalty=sqrt(1e-7)*(n-1)^1.5 .* diff(d)
            return sum(abs2,wind)+sum(abs2,penalty)
        catch e
            e isa ArgumentError || rethrow()
            return Inf
        end
    end
    fits=map(starts) do start
        Optim.optimize(objective,lo,hi,start,Optim.Fminbox(Optim.LBFGS()),
          Optim.Options(iterations=iterations,outer_iterations=12,g_abstol=1e-8,show_trace=false))
    end
    best=fits[argmin(Optim.minimum.(fits))]; theta=Optim.minimizer(best)
    sol=boundary_solve(case,theta,top); wind=wind_at(sol,ref.x); q=flux_at(sol,ref.x)
    test=[j for j in 2:length(ref.x)-1 if (j-1)%4==3]
    (converged=Optim.converged(best),objective=Optim.minimum(best),values=exp.(theta),
     wind=100*sqrt(sum(abs2,wind[test]-ref.W[test])/length(test)),
     stress=100*norm(q-ref.Q)/norm(ref.Q),
     bottom=100*abs(q[1]-ref.Q[1])/abs(ref.Q[1]),
     topq=abs(flux_at(sol,[case.x[end]])[1]))
end

function main_upper(args=ARGS)
    args=copy(args)
    json_index=findfirst(==("--json"),args)
    output=nothing
    if !isnothing(json_index)
        json_index < length(args) || error("--json requires an output path")
        output=args[json_index+1]
        deleteat!(args,json_index:json_index+1)
    end
    isempty(args) && error("Usage: julia --project=paper_reproducibility/shared dns_upper_boundary.jl DNS_SOURCE_DIR [CASE ...] [--json OUTPUT]")
    names=length(args)>1 ? args[2:end] : [c[1] for c in CASES]
    filehash(path)=bytes2hex(sha256(read(path)))
    project=Base.active_project()
    manifest=isnothing(project) ? nothing : joinpath(dirname(project),"Manifest.toml")
    results=Dict("schema_version"=>1, "julia_version"=>string(VERSION),
        "script_sha256"=>filehash(@__FILE__),
        "fit_script_sha256"=>filehash(joinpath(@__DIR__,"dns_fit.jl")),
        "project_sha256"=>isnothing(project) ? nothing : filehash(project),
        "manifest_sha256"=>isnothing(manifest) || !isfile(manifest) ? nothing : filehash(manifest),
        "settings"=>Dict("layers"=>6,"polynomial_order"=>40,
            "optimizer"=>"Optim.Fminbox(Optim.LBFGS())", "iterations"=>500,
            "outer_iterations"=>12, "g_abstol"=>1e-8,
            "initializations"=>2,"log_viscosity_upper_bound"=>log(0.05),
            "curvature_penalty_coefficient"=>1e-7),
        "fits"=>Any[])
    function save_results()
        isnothing(output) && return
        open(output,"w") do io
            JSON.print(io,results,2)
            println(io)
        end
    end
    for name in names
        file=endswith(name,".dat") ? name : name*".dat"
        path=joinpath(args[1],file); ref=load_case(path); full=load_case(path;zmax=99.)
        archive_path=joinpath(@__DIR__,"boundary_reference",replace(file,".dat"=>".json"))
        archive=JSON.parsefile(archive_path)
        for (label,case,top,saved) in (("reference",ref,:wind,archive["U"][1]),
                                       ("full-top wind",full,:wind,archive["U"][end]),
                                       ("zero-top flux",ref,:flux,archive["F"][1]))
            fit=fit_upper(case,ref;top)
            push!(results["fits"],Dict("case"=>name,"boundary"=>label,
                "source_file"=>file,"source_sha256"=>filehash(path),
                "reference_sha256"=>filehash(archive_path),
                "converged"=>fit.converged,"objective"=>fit.objective,
                "nodal_viscosity"=>fit.values,"wind_percent"=>fit.wind,
                "stress_percent"=>fit.stress,"bottom_percent"=>fit.bottom,
                "top_flux_magnitude"=>fit.topq,"historical_scores"=>saved))
            save_results()
            @printf("%s %s: converged=%s objective=%.12g wind=%.8f%% stress=%.8f%% bottom=%.8f%% topq=%.3e (original wind=%.8f%% stress=%.8f%%)\n",
              name,label,string(fit.converged),fit.objective,fit.wind,fit.stress,fit.bottom,fit.topq,
              saved["test_wind_percent"],saved["stress_percent"])
            flush(stdout)
        end
    end
    save_results()
end
if abspath(PROGRAM_FILE)==@__FILE__;main_upper();end
