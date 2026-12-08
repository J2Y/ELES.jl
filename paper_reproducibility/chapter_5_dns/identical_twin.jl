#!/usr/bin/env julia
# Table 7: phase-randomized, calibrated identical-twin controls. This Julia
# implementation uses the original model and score definitions but a different
# optimizer and random-number generator. It generates new surrogate samples;
# it cannot reproduce the original NumPy samples from the same integer seed.
using Random, Statistics, LinearAlgebra, JSON, Printf
include(joinpath(@__DIR__,"dns_fit.jl"))

function phase_surrogate(residual,rng)
    inner=residual[2:end-1]; n=length(inner)
    # Direct discrete Fourier transforms avoid a separate FFT dependency.
    spectrum=[sum(inner[j]*cis(-2pi*(j-1)*(k-1)/n) for j in 1:n) for k in 1:n]
    randomized=abs.(spectrum).*cis.(2pi.*rand(rng,n))
    inverse=[sum(randomized[k]*cis(2pi*(j-1)*(k-1)/n) for k in 1:n)/n for j in 1:n]
    out=vcat(0im,inverse,0im)
    out .* sqrt(sum(abs2,residual)/sum(abs2,out))
end

function twin_case(case; seed=20261206,ncal=10,nmain=100,nalt=50,iterations=500)
    all(>(0),(ncal,nmain,nalt)) || error("all sample counts must be positive")
    rows=JSON.parsefile(joinpath(@__DIR__,"results","workflow_comparison_v2.json"))["rows"]
    row=only(filter(r->r["case"]==case.name && r["degree"]==1 && r["layers"]==6,rows))
    kstar=Float64.(row["stress_based_values"])
    dnsfit=fit_case(case;iterations)
    dnsfit.success || @warn "DNS wind fit did not meet optimizer convergence criteria" case=case.name
    original=solution_for(case,log.(dnsfit.values))
    residual=case.W-field(original,case.x); residual[1]=residual[end]=0im
    target=dnsfit.test_wind_percent
    target>0 || error("zero reference residual")
    function truth(k)
        s=solution_for(case,log.(k)); (field(s,case.x),flux(s,case.x))
    end
    function twin(w,q,r)
        input=merge(case,(W=w+r,Q=q))
        fit=fit_case(input;iterations)
        s=solution_for(input,log.(fit.values)); dq=flux(s,input.x)-q
        (success=fit.success,stress_percent=fit.stress_percent,
         offset_bottom_percent=100abs(dq[1])/abs(q[1]),test_wind_percent=fit.test_wind_percent)
    end
    rng=MersenneTwister(seed); Wstar,Qstar=truth(kstar)
    calibration=[phase_surrogate(residual,rng) for _ in 1:ncal]
    amplitude=1.0; history=[]
    for _ in 1:3
        results=[twin(Wstar,Qstar,amplitude*s) for s in calibration]
        all(r->r.success,results) || @warn "A calibration fit did not converge"
        med=median(getproperty.(results,:test_wind_percent))
        push!(history,Dict("amplitude"=>amplitude,"median_test_wind"=>med))
        abs(med/target-1)<.03 && break
        med>0 || error("calibration produced zero median wind error")
        amplitude*=target/med
    end
    result=Dict{String,Any}("case"=>case.name,"seed"=>seed,"amplitude"=>amplitude,
        "calibration"=>history,"dns"=>Dict("stress_percent"=>dnsfit.stress_percent,"test_wind_percent"=>target))
    for (tag,k,n) in (("kstar",kstar,nmain),("kwind",dnsfit.values,nalt))
        w,q=truth(k)
        actual=twin(w,q,residual); flipped=twin(w,q,-residual)
        samples=[twin(w,q,amplitude*phase_surrogate(residual,rng)) for _ in 1:n]
        all(r->r.success,samples) || @warn "A twin fit did not converge" tag=tag
        stress=getproperty.(samples,:stress_percent); offset=getproperty.(samples,:offset_bottom_percent)
        winds=getproperty.(samples,:test_wind_percent)
        result[tag]=Dict("actual"=>actual,"flipped"=>flipped,"surrogate"=>samples,
            "summary"=>Dict("n"=>n,"stress_median"=>median(stress),"stress_p95"=>quantile(stress,.95),
                "stress_max"=>maximum(stress),"offset_median"=>median(offset),"offset_max"=>maximum(offset),
                "test_wind_median"=>median(winds),"dns_exceeds_all"=>dnsfit.stress_percent>maximum(stress)))
        @printf("%s %s: amplitude %.5f; median stress %.5f%%; max %.5f%%\n",
                case.name,tag,amplitude,median(stress),maximum(stress));flush(stdout)
    end
    result
end

function main_twin(args=ARGS)
    length(args)>=2 || error("Usage: identical_twin.jl DNS_SOURCE_DIR CASE [ncal nmain nalt seed output.json]")
    path=joinpath(args[1],endswith(args[2],".dat") ? args[2] : args[2]*".dat")
    counts=length(args)>=5 ? parse.(Int,args[3:5]) : [10,100,50]
    seed=length(args)>=6 ? parse(Int,args[6]) : 20261206
    output=length(args)>=7 ? args[7] : joinpath(@__DIR__,"output",splitext(basename(path))[1]*"_twin.json")
    result=twin_case(load_case(path);seed,ncal=counts[1],nmain=counts[2],nalt=counts[3])
    mkpath(dirname(output));open(io->JSON.print(io,result,2),output,"w")
    println("Wrote ",output)
end
if abspath(PROGRAM_FILE)==@__FILE__;main_twin();end
