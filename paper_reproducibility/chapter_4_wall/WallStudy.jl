"""
W/F experiment constraints, local searches and conditional sampling.

The flux kernel and wall family are implemented in WallEkman.jl.  Original
published results used SciPy SLSQP and NumPy RNG; these Julia routines solve
the same mathematical problem but are distinct numerical implementations.
Therefore an equal random seed does not imply identical samples and no
multi-start run proves a global optimum.
"""
module WallStudy

using LinearAlgebra, Random, Statistics, Optim
include(joinpath(@__DIR__, "..", "chapter_3_setup", "solver", "WallEkman.jl"))
using .WallEkman

export diagnostics, optimize_local, sample, sample_parallel, profiles, constraint_jacobians

"""Evaluate the paper's W or F objective and every constraint at `v=[A;a]`.

All equality constraints use the same scaling as the published optimization;
inequalities are nonnegative on the admissible side, in the same order as
the original script. `flux_change_percent` and `veer_change_deg` are relative
to the 800/1600-layer reference associated with `ex`.
"""
function diagnostics(ex, v, mode::Symbol; sign=1.0, h1_budget=0.5, kmax=2.0)
    mode in (:W, :F) || throw(ArgumentError("mode must be :W or :F"))
    length(v) == 7 || throw(ArgumentError("expected seven parameters [A;a1…a6]"))
    r = WallEkman.evaluate(ex, v)
    flux_percent = 100 * (abs(r.q[1]) / abs(ex.q0) - 1)
    veer_deg = rad2deg(r.veer - ex.veer0)
    objective = sign * (mode === :W ? flux_percent / 100 + 1 : veer_deg)
    equal = [r.self / 5, r.integral]
    if mode === :F
        dq = (r.q[1] - ex.q0) / abs(ex.q0)
        append!(equal, [real(dq), imag(dq)])
    end
    ineq = [1-r.l2/0.1, 1-r.h1/h1_budget]
    mode === :W && push!(ineq, 1-(r.wind_rms/ex.tol)^2)
    push!(ineq, kmax-1e-5-maximum(r.k))
    (; objective, equal, ineq, flux_change_percent=flux_percent,
       veer_change_deg=veer_deg, q0=r.q[1], wind_rms=r.wind_rms,
       integral=r.integral, l2=r.l2, h1=r.h1, self=r.self,
       maxk=maximum(r.k))
end

function central_jacobian(fun, x; h=2e-5)
    f0 = fun(x)
    mat = Matrix{Float64}(undef, length(f0), length(x))
    for j in eachindex(x)
        xp, xm = copy(x), copy(x)
        xp[j] += h; xm[j] -= h
        mat[:,j] = (fun(xp) .- fun(xm)) ./ (2h)
    end
    mat
end

"""Finite-difference Jacobians of the W/F proposal constraints at reference."""
function constraint_jacobians(ex)
    integral_w(a) = begin
        A = WallEkman.consistent_A(a; grid=ex.grid)
        [WallEkman.evaluate(ex, [A; a]).integral]
    end
    constraints_f(a) = begin
        r = WallEkman.evaluate(ex, [ex.A0; a]); dq = r.q[1]-ex.q0
        [r.integral, real(dq), imag(dq)]
    end
    central_jacobian(integral_w, zeros(6)), central_jacobian(constraints_f, zeros(6))
end

"""Solve `fun(y)=0` using a damped Newton method and centered differences."""
function correct_root(fun, y0; tol=1e-9, maxiter=24)
    y = copy(y0)
    for iteration in 1:maxiter
        f = fun(y); all(isfinite, f) || return (y=y, success=false, iterations=iteration)
        norm(f) < tol && return (y=y, success=true, iterations=iteration)
        J = central_jacobian(fun, y; h=1e-6)
        dy = try -(J \ f) catch; return (y=y, success=false, iterations=iteration) end
        accepted = false
        for step in (1.0, 0.5, 0.25, 0.125, 0.0625, 0.03125)
            trial = y + step*dy
            ft = try fun(trial) catch; fill(Inf, length(f)) end
            if all(isfinite, ft) && norm(ft) < norm(f)
                y = trial; accepted = true; break
            end
        end
        accepted || return (y=y, success=false, iterations=iteration)
    end
    (y=y, success=norm(fun(y)) < tol, iterations=maxiter)
end

"""Draw conditional W/F profiles. Random sequences differ from the historical Python run."""
function sample(ex, mode::Symbol, count::Integer; seed=20261207, radius=0.3,
                max_attempt_factor=100, kmax=2.0)
    mode in (:W, :F) || throw(ArgumentError("mode must be :W or :F"))
    count > 0 || throw(ArgumentError("count must be positive"))
    jw, jf = constraint_jacobians(ex)
    J = mode === :W ? jw : jf
    Z = nullspace(J)
    M = J' * inv(J * J')
    rng = MersenneTwister(seed)
    values = Vector{Vector{Float64}}()
    metrics = Vector{Vector{Float64}}()
    rejects = Dict(:root=>0, :bounds=>0, :wind=>0)
    attempts = 0
    while length(values) < count && attempts < max_attempt_factor*count
        attempts += 1
        direction = randn(rng, size(Z,2)); direction ./= norm(direction)
        a0 = Z * (radius * rand(rng)^(1/size(Z,2)) * direction)
        function equations(y)
            A = mode === :W ? y[1] : ex.A0
            t = mode === :W ? y[2:end] : y
            A > 0 || return fill(1e6, mode === :W ? 2 : 3)
            a = a0 + M*t
            r = try WallEkman.evaluate(ex, [A; a]) catch; return fill(1e6, mode === :W ? 2 : 3) end
            if mode === :W
                return [r.self, r.integral]
            end
            dq = r.q[1]-ex.q0
            [r.integral, real(dq), imag(dq)]
        end
        root = correct_root(equations, mode === :W ? [ex.A0, 0.0] : zeros(3))
        if !root.success || norm(equations(root.y)) > 1e-8
            rejects[:root] += 1; continue
        end
        A = mode === :W ? root.y[1] : ex.A0
        t = mode === :W ? root.y[2:end] : root.y
        v = [A; a0+M*t]; d = diagnostics(ex, v, mode; kmax)
        if A <= 0 || d.l2 > .1 || d.h1 > .5 || d.maxk > kmax-1e-5
            rejects[:bounds] += 1; continue
        end
        if mode === :W && d.wind_rms > .0098
            rejects[:wind] += 1; continue
        end
        push!(values, v)
        push!(metrics, [d.wind_rms, abs(d.q0), d.veer_change_deg, d.integral,
                        d.l2, d.h1, d.self, d.maxk, abs(d.q0-ex.q0)])
    end
    length(values) == count || error("accepted $(length(values)) of $count after $attempts attempts")
    (coefficients=reduce(vcat, permutedims.(values)),
     metrics=reduce(vcat, permutedims.(metrics)), seed=seed, mode=mode,
     attempts=attempts, rejects=rejects, radius=radius, kmax=kmax)
end

"""Parallel batches with explicit per-worker seeds; ordering is deterministic.

Set JULIA_NUM_THREADS before launching Julia. The number of worker tasks is
independent of the available thread count, but extra tasks cannot run in
parallel without extra Julia threads. A different worker count produces a
different designed ensemble even with the same base seed.
"""
function sample_parallel(ex, mode::Symbol, count::Integer; workers=Threads.nthreads(),
                         seed=20261207, radius=0.3, max_attempt_factor=100, kmax=2.0)
    1 <= workers <= count || throw(ArgumentError("workers must be in 1:count"))
    counts=fill(div(count,workers),workers)
    counts[1:rem(count,workers)] .+= 1
    tasks=[Threads.@spawn sample(ex,mode,counts[i];seed=seed+i-1,radius,max_attempt_factor,kmax)
           for i in 1:workers]
    parts=fetch.(tasks)
    (coefficients=reduce(vcat,[p.coefficients for p in parts]),
     metrics=reduce(vcat,[p.metrics for p in parts]), seed=seed, mode=mode,
     attempts=sum(p.attempts for p in parts), workers=workers,
     worker_seeds=[p.seed for p in parts],
     rejects=Dict(k=>sum(p.rejects[k] for p in parts) for k in (:root,:bounds,:wind)),
     radius=radius,kmax=kmax)
end

"""Calculate k, complex wind and flux for parameter rows at the requested heights."""
function profiles(ex, coefficients::AbstractMatrix, x::AbstractVector)
    size(coefficients,2) == 7 || throw(ArgumentError("coefficient matrix needs seven columns"))
    n, m = size(coefficients,1), length(x)
    k = Matrix{Float64}(undef,n,m); w = Matrix{ComplexF64}(undef,n,m); q = similar(w)
    for i in 1:n
        v = coefficients[i,:]
        k[i,:] = WallEkman.profile(x,v[1],v[2:end])
        w[i,:], q[i,:] = WallEkman.forward(v[1],v[2:end]; grid=ex.grid,xs=x)
    end
    (; x, k, w, q)
end

"""Augmented-Lagrangian local search using Julia's Optim LBFGS.

This is not a port of SLSQP; convergence and feasibility are reported
independently. Multiple starts and continuous-profile cross-checks remain
necessary for scientific conclusions.
"""
function optimize_local(ex, mode::Symbol; sign=1.0, initial=WallEkman.initial(ex),
                        h1_budget=0.5, kmax=2.0, max_outer=16, max_inner=250,
                        ftol=2e-7, verbose=false, estimate_multipliers=false)
    v = Float64.(initial); lower = [0.1; fill(-2.0,6)]; upper = [15.0; fill(2.0,6)]
    d = diagnostics(ex,v,mode; sign,h1_budget,kmax)
    λ = zeros(length(d.equal)); η = zeros(length(d.ineq)); μ = 10.0
    if estimate_multipliers
        # Estimate KKT multipliers for a supplied, approximately feasible warm
        # start; do not interpret the warm start as an independent search.
        cfun(x) = begin
            z=diagnostics(ex,x,mode;sign,h1_budget,kmax)
            [z.equal;z.ineq]
        end
        grad=vec(central_jacobian(x->[diagnostics(ex,x,mode;sign,h1_budget,kmax).objective],v;h=2e-6))
        J=central_jacobian(cfun,v;h=2e-6)
        active=findall(x->x<1e-5,d.ineq)
        n=length(d.equal); system=hcat(J[1:n,:]',-J[n .+ active,:]')
        multipliers=system \ (-grad)
        λ .= multipliers[1:n]
        η[active] .= max.(0.0,multipliers[n+1:end])
    end
    last = nothing; outer=0
    for iteration in 1:max_outer
        outer=iteration
        function penalty(x)
            c = diagnostics(ex,x,mode; sign,h1_budget,kmax)
            t = max.(0.0, η .- μ .* c.ineq)
            c.objective + dot(λ,c.equal) + μ/2*dot(c.equal,c.equal) +
                (dot(t,t)-dot(η,η))/(2μ)
        end
        function grad!(g,x)
            h = 2e-6
            for j in eachindex(x)
                xp=copy(x); xm=copy(x); xp[j]+=h; xm[j]-=h
                g[j]=(penalty(xp)-penalty(xm))/(2h)
            end
        end
        last = Optim.optimize(penalty,grad!,lower,upper,v,Optim.Fminbox(Optim.LBFGS()),
                              Optim.Options(iterations=max_inner, outer_iterations=5, show_trace=false))
        v = Optim.minimizer(last)
        d = diagnostics(ex,v,mode; sign,h1_budget,kmax)
        λ .+= μ .* d.equal
        η .= max.(0.0, η .- μ .* d.ineq)
        violation=max(maximum(abs,d.equal), maximum(max.(0.0,-d.ineq)))
        if verbose
            println("outer=$iteration objective=$(d.objective) violation=$violation inner_converged=$(Optim.converged(last))")
            flush(stdout)
        end
        violation < ftol && Optim.converged(last) && break
        μ = min(μ*5, 1e9)
    end
    d=diagnostics(ex,v,mode; sign,h1_budget,kmax)
    violation=max(maximum(abs,d.equal), maximum(max.(0.0,-d.ineq)))
    (parameters=v, diagnostics=d, feasible=violation<ftol, violation=violation,
     outer_iterations=outer, optimizer_converged=Optim.converged(last),
     method="Julia Optim augmented Lagrangian + bound-constrained LBFGS")
end

end
