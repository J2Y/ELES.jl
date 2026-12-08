#!/usr/bin/env julia
# Julia wind-only / wind-plus-stress fitting for the six TUS DNS cases.
# It uses the archived study's objective and physical bounds. Optim's method
# differs from the historical SciPy least-squares routine, so convergence paths
# and fitted parameters need not be bitwise identical.
using ELES, Optim, LinearAlgebra, Printf
include(joinpath(@__DIR__,"dns_verify.jl"))

function load_case(path; zmin=0.02,zmax=1.0)
    text=read(path,String)
    scalar(r) = parse(Float64,match(r,text).captures[1])
    Re=scalar(r"\n\s*Re = ([0-9.eE+\-]+)")
    Ro=scalar(r"\n\s*Ro = ([0-9.eE+\-]+)")
    ratio=scalar(r"\(delta_tau\)/h = ([0-9.eE+\-]+)")
    mean=readtable(text,"j   y/delta_tau      u_mean/G")
    stress=readtable(text,"j   y/delta_tau    total_x/(G^2)")
    fullx=mean[:,2].*ratio; zd=mean[:,2]
    U=complex.(mean[:,3],-mean[:,4]); xf=stress[:,2].*ratio
    Q=complex.(-stress[:,3],stress[:,4])
    sel=(zd .>= zmin) .& (zd .<= zmax); x=fullx[sel]
    q=complex.(pchip(xf,real.(Q),x),pchip(xf,imag.(Q),x))
    (name=splitext(basename(path))[1],Re=Int(Re),x=x,zd=zd[sel],
     W=U[sel].-1,Q=q,nu=1/Re,gamma=1im/Ro)
end

function solution_for(case, theta; order=40)
    x=case.x
    edges=exp.(range(log(x[1]),log(x[end]);length=7)); edges[1]=x[1];edges[end]=x[end]
    ex,kv=refined_linear_layers(edges,exp.(theta))
    solve_layered(LayerModel(ex;kind=:linear),kv,case.gamma,case.W[1],case.W[end];order)
end

function residual(case,theta; stress_index=nothing,lam=1.)
    x=case.x; obs=case.W
    # Historical indices are zero-based; Julia index j corresponds to j-1.
    train=[j for j in 2:length(x)-1 if iseven(j-1)]
    wnorm=sqrt(sum(abs2,obs[train]))
    sol=solution_for(case,theta)
    r=(field(sol,x[train])-obs[train])./wnorm
    penalty=sqrt(1e-7)*(length(theta)-1)^1.5 .* diff(theta;dims=1)[2:end] .-
            sqrt(1e-7)*(length(theta)-1)^1.5 .* diff(theta;dims=1)[1:end-1]
    out=vcat(real.(r),imag.(r),penalty)
    if stress_index !== nothing
        rq=sqrt(lam)*(flux(sol,x[stress_index])-case.Q[stress_index])/abs(case.Q[stress_index])
        append!(out,[real(rq),imag(rq)])
    end
    out
end

function fit_case(case; stress_index=nothing, lam=1., iterations=500, extra_starts=[])
    n=7; coord=range(0.,1.;length=n)
    starts=[log.(fill(.003,n)),log.(case.nu .+ .008 .* sin.(pi.*(coord.*.85 .+ .03)).^2)]
    lo=fill(log(case.nu),n); hi=fill(log(.05),n)
    for values in extra_starts
        # Fminbox requires strict interior initial values.
        push!(starts,clamp.(log.(values),lo .+ 1e-10,hi .- 1e-10))
    end
    function objective(theta)
        try
            return sum(abs2,residual(case,theta;stress_index,lam))
        catch e
            e isa ArgumentError || rethrow()
            return Inf
        end
    end
    fits=map(starts) do start
        # Finite numerical derivatives reproduce the original study's use of
        # numerical sensitivities for these fits; ELES additionally supports AD.
        Optim.optimize(objective,lo,hi,start,Optim.Fminbox(Optim.LBFGS()),
                       Optim.Options(iterations=iterations,outer_iterations=12,
                                     g_abstol=1e-8,show_trace=false))
    end
    best=fits[argmin(Optim.minimum.(fits))]
    theta=Optim.minimizer(best); sol=solution_for(case,theta)
    wind=field(sol,case.x); q=flux(sol,case.x)
    test=[j for j in 2:length(case.x)-1 if (j-1)%4==3]
    err=q-case.Q
    (case=case.name, success=Optim.converged(best), values=exp.(theta),
     objective=Optim.minimum(best), test_wind_percent=100*sqrt(sum(abs2,wind[test]-case.W[test])/length(test)),
     stress_percent=100*norm(err)/norm(case.Q),
     stress_excluded_percent=100*norm(err[2:end])/norm(case.Q[2:end]),
     observations=length(case.x))
end

function main(args=ARGS)
    isempty(args) && error("Usage: julia --project=<ELES project> dns_fit.jl DNS_SOURCE_DIR [CASE ...]")
    names=length(args)>1 ? args[2:end] : [c[1] for c in CASES]
    for name in names
        file=endswith(name,".dat") ? name : name*".dat"
        case=load_case(joinpath(args[1],file))
        wind_start=nothing
        for (label,index) in (("wind-only",nothing),("wind+lowest-stress",1))
            extras=wind_start===nothing ? [] : [wind_start]
            result=fit_case(case;stress_index=index,extra_starts=extras)
            index === nothing && (wind_start=result.values)
            @printf("%s %s: success=%s loss=%.12g test_wind=%.9g%% stress=%.9g%% excluded=%.9g%%\n",
                    case.name,label,result.success,result.objective,result.test_wind_percent,
                    result.stress_percent,result.stress_excluded_percent)
            println("nodal K: ",join(result.values,", "))
        end
    end
end

if abspath(PROGRAM_FILE)==@__FILE__
    main()
end
