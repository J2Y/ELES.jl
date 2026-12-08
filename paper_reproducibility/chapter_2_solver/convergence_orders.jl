# Reproduce Table 1 using interpolated layers and a 64-layer Taylor reference.
# Run from the repository root with:
# OPENBLAS_NUM_THREADS=1 julia --project=paper_reproducibility/shared paper_reproducibility/chapter_2_solver/convergence_orders.jl
using ELES, LinearAlgebra, Printf, DelimitedFiles

const HERE = @__DIR__
const SAMPLE_K = range(0.0, 1.0; length=20001)
const SAMPLE_W = collect(range(0.0, 1.0; length=201))
const COUNTS = (8, 16, 32, 64, 128, 256)

cubic(z) = 0.025 + 0.72z*(1-z) + 0.15z^3
sine(z) = 0.03 + 0.5z*(1-z) + 0.1sin(2π*z)

function cubic_taylor(m, h)
    [cubic(m), (0.72*(1-2m)+0.45m^2)*h, (-0.72+0.45m)*h^2, 0.15h^3]
end
function sine_taylor(m, h)
    c = zeros(31)
    c[1] = 0.03 + 0.5m*(1-m); c[2] = 0.5*(1-2m)*h; c[3] = -0.5h^2
    b = 2π*h
    for n in 0:30
        c[n+1] += 0.1*b^n/Float64(factorial(big(n)))*sin(2π*m+n*π/2)
    end
    c
end
function interp_coeffs(K, lo, hi, d)
    kl, km, kr = K(lo), K((lo+hi)/2), K(hi)
    d == 0 && return [km]
    d == 1 && return [(kl+kr)/2, (kr-kl)/2]
    d == 2 && return [km, (kr-kl)/2, (kr+kl)/2-km]
    error("degree must be 0, 1 or 2")
end
solve_profile(edges, co) = solve_poly_layers(edges, co, 1im, -1im, 0im; order=160)
function reference(taylor)
    edges = collect(range(0.0, 1.0; length=65))
    co = [taylor((edges[k]+edges[k+1])/2, (edges[k+1]-edges[k])/2) for k in 1:64]
    sol = solve_profile(edges, co)
    field(sol, SAMPLE_W), flux(sol, 0.0)
end

function main()
    BLAS.set_num_threads(1)
    archived, _ = readdlm(joinpath(HERE,"convergence_archived.csv"), ',', header=true)
    refdata = Dict((String(row[1]), Int(row[2]), Int(row[3])) => Float64.(row[4:7]) for row in eachrow(archived))
    rows = NamedTuple[]
    for (name, K, taylor) in (("cubic", cubic, cubic_taylor), ("sine", sine, sine_taylor))
        wref, qref = reference(taylor)
        for degree in 0:2, N in COUNTS
            edges = collect(range(0.0, 1.0; length=N+1))
            co = [interp_coeffs(K, edges[k], edges[k+1], degree) for k in 1:N]
            sol = solve_profile(edges, co)
            interpolated = viscosity(sol, collect(SAMPLE_K))
            values = (maximum(abs.(K.(SAMPLE_K).-interpolated)), minimum(interpolated),
                      maximum(abs.(field(sol,SAMPLE_W).-wref)), abs(flux(sol,0.0)-qref))
            ref = refdata[(name,degree,N)]
            # Roundoff in field differences is magnified at the smallest interpolation errors.
            for (v,r) in zip(values,ref)
                isapprox(v,r; rtol=5e-5, atol=3e-13) || error("archive mismatch $name degree=$degree N=$N: computed=$v archived=$r")
            end
            push!(rows, (profile=name, degree=degree, N=N, K_err=values[1], min_Kh=values[2], vel_err=values[3], flux_err=values[4]))
            @printf("%-5s d=%d N=%3d  K=%9.3e  vel=%9.3e  q0=%9.3e\n", name,degree,N,values[1],values[3],values[4])
        end
    end
    outdir = joinpath(HERE,"output"); mkpath(outdir)
    open(joinpath(outdir,"convergence_orders.csv"),"w") do io
        println(io,"profile,degree,N,K_err,min_Kh,vel_err,flux_err")
        for r in rows
            @printf(io,"%s,%d,%d,%.17g,%.17g,%.17g,%.17g\n",r.profile,r.degree,r.N,r.K_err,r.min_Kh,r.vel_err,r.flux_err)
        end
    end
    open(joinpath(outdir,"table_1.csv"),"w") do io
        println(io,"profile,degree,K_err_N64,K_err_N256,K_order,velocity_order,flux_order")
        for name in ("cubic","sine"), degree in 0:2
            fit = [r for r in rows if r.profile == name && r.degree == degree && r.N in (64,128,256)]
            # The three log N values are equally spaced, so the regression slope
            # uses only the first and last error values.
            order(key) = log(getproperty(fit[1],key)/getproperty(fit[3],key))/log(4)
            @printf(io,"%s,%d,%.17g,%.17g,%.10g,%.10g,%.10g\n",name,degree,fit[1].K_err,fit[3].K_err,order(:K_err),order(:vel_err),order(:flux_err))
        end
    end
    println("Verified all ",length(rows)," rows against convergence_archived.csv; output in ",outdir)
end
main()
