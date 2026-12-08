# Replay the 10,000 stored coefficients in each W/F family through the Julia
# implementation. This checks archived samples; it does not recreate the
# original proposals or their unrecorded random state. Run with NPZ installed.
using NPZ, Statistics, Printf
include(joinpath(@__DIR__, "WallEkman.jl"))
using .WallEkman

const ensemble = normpath(joinpath(@__DIR__, "..", "..", "chapter_4_wall", "ensemble"))
const names = ("wind_rms", "wall_flux", "veer_change_deg", "integral", "l2", "h1", "self", "kmax", "fixed_flux_residual")
const reference_A0 = 5.705456222467894
ex = Experiment(level=2, A0_override=reference_A0)

for mode in ("W", "F")
    # metric_names is a NumPy unicode array, unsupported by NPZ.jl. Load only
    # the two numeric arrays; the column mapping is documented above.
    saved = npzread(joinpath(ensemble,"sample_$(mode).npz"), ["coefficients", "metrics"])
    coeff = saved["coefficients"]
    old = saved["metrics"]
    size(coeff) == (10000,7) || error("unexpected coefficient dimensions $(size(coeff))")
    size(old) == (10000,9) || error("unexpected metric dimensions $(size(old))")
    delta = zeros(size(old))
    start = time()
    for j in axes(coeff,1)
        d = evaluate(ex,vec(coeff[j,:]))
        new = (d.wind_rms, abs(d.q[1]), rad2deg(d.veer-ex.veer0),
               d.integral, d.l2, d.h1, d.self, maximum(d.k), abs(d.q[1]-ex.q0))
        for k in 1:9
            delta[j,k] = abs(new[k]-old[j,k])
        end
        if j % 2500 == 0
            @printf("%s %d/10000: %.1f s\n",mode,j,time()-start); flush(stdout)
        end
    end
    println("mode ",mode," metric max_abs p95_abs p99_abs max_abs_over_metric_peak")
    for k in 1:9
        maxabs=maximum(delta[:,k])
        # Relative scaling by each metric's maximum magnitude avoids dividing
        # by constraint residuals that are supposed to be zero.
        peak=maximum(abs.(old[:,k]))
        @printf("%-20s %.17g %.17g %.17g %.17g\n",names[k],maxabs,
                quantile(delta[:,k],.95),quantile(delta[:,k],.99),maxabs/max(peak,1e-300))
    end
end
