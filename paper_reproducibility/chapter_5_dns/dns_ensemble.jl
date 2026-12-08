#!/usr/bin/env julia
# Draw new, conditional DNS reconstruction ensembles in Julia. The Julia RNG
# is distinct from NumPy's historical generator; these samples do not claim
# bitwise identity with the archived samples used in the manuscript.
using Random, Statistics, NPZ, Printf
include(joinpath(@__DIR__,"dns_fit.jl"))

function sample_dns(case, mode::Symbol; count=10000, seed=mode == :wind ? 20261204 : 20261205,
                    sigma=.25, output_dir=joinpath(@__DIR__,"output","dns_ensemble"))
    mode in (:wind,:stress) || error("mode must be wind or stress")
    count>0 || error("count must be positive")
    name=String(mode)
    archive=npzread(joinpath(ROOT,"chapter_5_dns","ensemble","fig6_$(name)","samples.npz"))
    baseline=vec(archive["baseline"])
    rng=MersenneTwister(seed); low=case.nu; high=.05
    x=case.x; train=[j for j in 2:length(x)-1 if iseven(j-1)]
    test=[j for j in 2:length(x)-1 if (j-1)%4==3]
    U=case.W.+1; Q=case.Q
    values=Matrix{Float64}(undef,count,7)
    wind=Matrix{ComplexF64}(undef,count,length(x)); stress=similar(wind)
    trainerr=zeros(count);testerr=zeros(count);stresserr=zeros(count)
    accepted=0; proposed=0
    while accepted<count
        proposed += 1
        proposed <= 100000count || error("No sufficient accepted samples; check bounds and tolerance")
        v=exp.(log.(baseline) .+ sigma.*randn(rng,7))
        all(low .<= v .<= high) || continue
        sol=solution_for(case,log.(v)); w=field(sol,x).+1; q=flux(sol,x)
        we=sqrt(sum(abs2,w[train]-U[train])/length(train))
        se=norm(q-Q)/norm(Q)
        (mode==:wind ? we<=.015 : se<=.12) || continue
        accepted+=1;values[accepted,:]=v;wind[accepted,:]=w;stress[accepted,:]=q
        trainerr[accepted]=we;testerr[accepted]=sqrt(sum(abs2,w[test]-U[test])/length(test));stresserr[accepted]=se
        accepted % 1000 == 0 && println("$name: $accepted/$count accepted; $proposed proposals")
    end
    mkpath(output_dir)
    file=joinpath(output_dir,"$(name)_samples.npz")
    npzwrite(file,Dict("values"=>values,"wind"=>wind,"stress"=>stress,"x"=>x,"z"=>case.zd,
        "baseline"=>baseline,"train_error"=>trainerr,"test_error"=>testerr,"stress_relative_error"=>stresserr))
    @printf("%s: %d accepted / %d proposals; saved %s\n",name,count,proposed,file)
    (;values,wind,stress,trainerr,testerr,stresserr,proposed,file)
end

function main(args=ARGS)
    length(args)>=2 || error("Usage: julia --project=<julia project> dns_ensemble.jl <wind|stress> <DNS_SOURCE_DIR> [count] [seed] [output_dir]")
    mode=Symbol(args[1]); source=args[2]; count=length(args)>=3 ? parse(Int,args[3]) : 10000
    seed=length(args)>=4 ? parse(Int,args[4]) : (mode==:wind ? 20261204 : 20261205)
    out=length(args)>=5 ? args[5] : joinpath(@__DIR__,"output","dns_ensemble")
    case=load_case(joinpath(source,"Ek10re08k_rev1.dat"))
    sample_dns(case,mode;count,seed,output_dir=out)
end

if abspath(PROGRAM_FILE)==@__FILE__
    main()
end
