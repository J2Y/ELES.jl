#!/usr/bin/env julia
# Re-evaluate the twelve saved DNS fits with ELES.jl. DNS inputs are produced by
# fetch_dns.jl. This does not re-optimize the stored parameters.
using ELES, DelimitedFiles, LinearAlgebra, Printf
include(joinpath(@__DIR__, "fetch_dns.jl"))

function saved_values(path)
    text = read(path,String)
    hits = collect(eachmatch(r"\"values\"\s*:\s*\[([^\]]+)\]"s,text))
    length(hits) >= 2 || error("Missing saved fits: $path")
    [parse.(Float64,strip.(split(h.captures[1],','))) for h in hits[1:2]]
end

function refined_linear_layers(edges, values)
    newedges = [edges[1]]; newvalues = [values[1]]
    for j in eachindex(edges)[1:end-1]
        ratio = max(values[j],values[j+1])/min(values[j],values[j+1])
        count = max(4,4*ceil(Int,log(ratio)/log(2)))
        for i in 1:count
            t=i/count
            push!(newedges,edges[j]+t*(edges[j+1]-edges[j]))
            push!(newvalues,values[j]+t*(values[j+1]-values[j]))
        end
    end
    newedges[end] = edges[end]
    newedges,newvalues
end

function verify_case(case, source_dir, dns_dir)
    name = replace(case,r"\.dat$"=>"")
    table = readdlm(joinpath(dns_dir,name*".csv"),',',Float64;skipstart=1)
    original = read(joinpath(source_dir,case),String)
    ro = parse(Float64, match(r"\n\s*Ro = ([0-9.eE+\-]+)",original).captures[1])
    x=table[:,1]; wind=complex.(table[:,3],table[:,4]) .- 1
    measured=complex.(table[:,5],table[:,6])
    edges = exp.(range(log(x[1]),log(x[end]),length=7)); edges[1]=x[1]; edges[end]=x[end]
    fits = saved_values(joinpath(ROOT,"chapter_5_dns","fits",name*".json"))
    scores = Float64[]
    for vals in fits
        ex,kv=refined_linear_layers(edges,vals)
        sol=solve_layered(LayerModel(ex;kind=:linear),kv,1im/ro,wind[1],wind[end];order=40)
        q=flux(sol,x)
        push!(scores,100*norm(q[2:end]-measured[2:end])/norm(measured[2:end]))
    end
    scores
end

function main(args=ARGS)
    length(args)==2 || error("Usage: julia --project=<ELES project> dns_verify.jl <DNS source dir> <converted CSV dir>")
    # Archived C/Python analysis, in percentage points, with the lowest
    # observation excluded. These are aggregate model scores, not raw DNS data.
    expected = [[22.426291849558176,9.1004600876719177],
                [21.907240420208669,8.9366659338164638],
                [16.655694327661166,8.2451718059171295],
                [13.140713579303865,7.3305801886769446],
                [11.041172709063272,7.2981847298145306],
                [12.870625111421081,8.5362182714000756]]
    errors = Float64[]
    for ((name,_), reference) in zip(CASES,expected)
        v=verify_case(name,args[1],args[2])
        append!(errors,abs.(v-reference))
        @printf("%s: wind-only %.12f%%, wind+stress %.12f%%\n",name,v[1],v[2])
    end
    @printf("Maximum absolute discrepancy: %.3e percentage points\n",maximum(errors))
    maximum(errors) <= 1e-10 || error("DNS saved-fit reproduction failed")
end

if abspath(PROGRAM_FILE)==@__FILE__
    main()
end
