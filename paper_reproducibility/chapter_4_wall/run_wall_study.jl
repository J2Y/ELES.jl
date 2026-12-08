# Julia-only W/F numerical experiments. Run from any directory with:
# julia --project=/path/to/paper/julia/plotting run_wall_study.jl sample W 100 20261207 /tmp/wall
# julia --project=/path/to/paper/julia/plotting run_wall_study.jl optimize W min 2 /tmp/wall
using DelimitedFiles, TOML
include(joinpath(@__DIR__, "WallSLSQP.jl"))
using .WallSLSQP
using .WallSLSQP.WallStudy
const WE = WallSLSQP.WallStudy.WallEkman

length(ARGS) >= 5 || error("usage: sample <W|F> <count> <seed> <output-dir> [level] [workers] | optimize <W|F> <min|max> <level> <output-dir>")
action, mode = ARGS[1], Symbol(ARGS[2])
mode in (:W,:F) || error("mode must be W or F")
outdir = abspath(ARGS[5]); mkpath(outdir)
if action == "sample"
    count=parse(Int,ARGS[3]); seed=parse(Int,ARGS[4]); level=length(ARGS)>=6 ? parse(Int,ARGS[6]) : 2
    workers=length(ARGS)>=7 ? parse(Int,ARGS[7]) : 1
    ex=WE.Experiment(level=level)
    result=sample_parallel(ex,mode,count;seed=seed,workers=workers)
    prefix=joinpath(outdir,"sample_"*String(mode))
    writedlm(prefix*"_coefficients.csv", result.coefficients, ',')
    writedlm(prefix*"_metrics.csv", result.metrics, ',')
    info=Dict("mode"=>String(mode), "count"=>count, "seed"=>seed,
        "rng"=>"Julia MersenneTwister", "layers"=>length(ex.grid)-1,
        "workers"=>workers,"worker_seeds"=>result.worker_seeds,
        "attempts"=>result.attempts, "radius"=>result.radius, "kmax"=>result.kmax,
        "rejects"=>Dict(string(k)=>v for (k,v) in result.rejects),
        "metrics_columns"=>["wind_rms","wall_flux","veer_change_deg","integral","l2","h1","self","kmax","fixed_flux_residual"],
        "interpretation"=>"conditional proposal-induced sample, not a probability distribution or global bound")
    open(prefix*"_metadata.toml","w") do io; TOML.print(io,info) end
    println("Saved ",count," accepted ",mode," samples to ",prefix,"_{coefficients,metrics}.csv")
elseif action == "optimize"
    direction=ARGS[3]; direction in ("min","max") || error("direction must be min or max")
    level=parse(Int,ARGS[4]); ex=WE.Experiment(level=level)
    result=optimize_slsqp(ex,mode;sign=direction=="min" ? 1.0 : -1.0)
    d=result.diagnostics; prefix=joinpath(outdir,"opt_"*String(mode)*"_"*direction)
    writedlm(prefix*"_parameters.csv",permutedims(result.parameters),',')
    info=Dict("mode"=>String(mode),"direction"=>direction,"layers"=>length(ex.grid)-1,
        "method"=>result.method,"feasible"=>result.feasible,"constraint_violation"=>result.violation,
        "optimizer_status"=>string(result.status),"evaluations"=>result.evaluations,
        "flux_change_percent"=>d.flux_change_percent,"veer_change_deg"=>d.veer_change_deg,
        "wind_rms"=>d.wind_rms,"integral"=>d.integral,"l2"=>d.l2,"h1"=>d.h1,
        "self"=>d.self,"maxk"=>d.maxk)
    open(prefix*"_metadata.toml","w") do io; TOML.print(io,info) end
    println("Saved local optimization result to ",prefix,"; feasible=",result.feasible,
            ", optimizer_status=",result.status)
else
    error("action must be sample or optimize")
end
