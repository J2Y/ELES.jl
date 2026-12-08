# Summarize the archived original study results; this does not rerun the solver.
using JSON, Printf, Statistics
file = joinpath(@__DIR__, "convergence_orders_original.json")
results = JSON.parsefile(file)
for name in ("cubic", "sine"), d in 0:2
    rows = filter(r -> r["d"] == d && r["N"] in (64, 128, 256), results[name]["rows"])
    length(rows) == 3 || error("Missing reference rows for $name, degree $d")
    x = log.([r["N"] for r in rows]); x0 = x .- mean(x)
    order(key) = -sum(x0 .* (log.([r[key] for r in rows]) .- mean(log.([r[key] for r in rows])))) / sum(abs2, x0)
    @printf("%s d=%d: K error 64/256 = %.3g / %.3g; orders K/velocity/flux = %.2f / %.2f / %.2f\n", name, d, rows[1]["K_err"], rows[3]["K_err"], order("K_err"), order("vel_err"), order("flux_err"))
end
