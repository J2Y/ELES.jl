#!/usr/bin/env julia
# Re-evaluate the original zero-upper-flux candidates, then optionally search.
using JSON, LinearAlgebra, Printf, Test
include(joinpath(@__DIR__,"..","WallZeroFlux.jl"))
const Z=WallZeroFlux
const WS=Z.WS
const SL=Z.WallSLSQP
archive=JSON.parsefile(joinpath(@__DIR__,"..","experiments","top_boundary.json"))
ex=Z.Experiment(level=archive["level"])
complexvalue(x)=complex(x[1],x[2])
@test abs(ex.A0-archive["baseline"]["A"])<1e-9
@test abs(ex.q0-complexvalue(archive["baseline"]["q0"]))<1e-10
maxq=0.0;maxflux=0.0;maxveer=0.0
for name in ("W_min","W_max","F_min","F_max")
    entry=archive["searches"][name]["best"]
    v=[entry["A"];entry["a"]]
    mode=startswith(name,"W") ? :W : :F
    d=WS.diagnostics(ex,v,mode)
    global maxq=max(maxq,abs(d.q0-complexvalue(entry["q0"])))
    global maxflux=max(maxflux,abs(d.flux_change_percent-entry["flux_change_percent"]))
    global maxveer=max(maxveer,abs(d.veer_change_deg-entry["veer_change_deg"]))
    @printf("%s: flux %.10f%% veer %.10f° wind %.10f%%\n",name,d.flux_change_percent,d.veer_change_deg,100d.wind_rms)
    @test abs(d.q0-complexvalue(entry["q0"]))<1e-10
    @test abs(d.flux_change_percent-entry["flux_change_percent"])<1e-8
    @test abs(d.veer_change_deg-entry["veer_change_deg"])<1e-7
    if "--search" in ARGS
        # Warm starts verify a new local solve but are not independent multistarts.
        sign=endswith(name,"min") ? 1.0 : -1.0
        fit=SL.optimize_slsqp(ex,mode;sign,initial=v,maxeval=1200)
        @printf("  search status %s feasible=%s violation=%.3e flux %.10f%% veer %.10f°\n",string(fit.status),string(fit.feasible),fit.violation,fit.diagnostics.flux_change_percent,fit.diagnostics.veer_change_deg)
        @test fit.feasible
    end
end
@printf("largest archived discrepancies: complex q0 %.3e, flux percentage points %.3e, veer degrees %.3e\n",maxq,maxflux,maxveer)
