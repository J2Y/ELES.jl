"""Julia interface to NLopt's native SLSQP optimizer for the W/F study.

The model and flux kernel are evaluated in Julia; the optimizer is NLopt's
native library. This is independent of the historical SciPy SLSQP workflow.
"""
module WallSLSQP

using NLopt
include(joinpath(@__DIR__,"WallStudy.jl"))
using .WallStudy
export optimize_slsqp

function optimize_slsqp(ex,mode::Symbol;sign=1.0,initial=WallStudy.WallEkman.initial(ex),
                        h1_budget=0.5,kmax=2.0,maxeval=3000,xtol=1e-10,ftol=1e-12)
    mode in (:W,:F) || throw(ArgumentError("mode must be :W or :F"))
    first = diagnostics(ex,initial,mode;sign,h1_budget,kmax)
    ne,ni=length(first.equal),length(first.ineq)
    cache_x=Float64[]; cache_values=Float64[]; cache_jac=Ref{Union{Nothing,Matrix{Float64}}}(nothing)
    function values(x)
        d=diagnostics(ex,x,mode;sign,h1_budget,kmax)
        [d.objective;d.equal;d.ineq]
    end
    function cached(x,needgrad)
        if length(cache_x)!=length(x) || !all(cache_x.==x)
            empty!(cache_x);append!(cache_x,x)
            empty!(cache_values);append!(cache_values,values(x));cache_jac[]=nothing
        end
        if needgrad && cache_jac[]===nothing
            cache_jac[]=WallStudy.central_jacobian(values,x;h=2e-6)
        end
        cache_values,cache_jac[]
    end
    opt=NLopt.Opt(:LD_SLSQP,7)
    NLopt.lower_bounds!(opt,[.1;fill(-2.,6)])
    NLopt.upper_bounds!(opt,[15.;fill(2.,6)])
    NLopt.xtol_rel!(opt,xtol); NLopt.ftol_abs!(opt,ftol); NLopt.maxeval!(opt,maxeval)
    NLopt.min_objective!(opt,function(x,grad)
        vals,J=cached(x,!isempty(grad));!isempty(grad) && (grad[:]=J[1,:]); vals[1]
    end)
    NLopt.equality_constraint!(opt,function(out,x,grad)
        vals,J=cached(x,!isempty(grad));out[:]=vals[2:1+ne]
        !isempty(grad) && (grad[:,:]=permutedims(J[2:1+ne,:]));nothing
    end,fill(1e-9,ne))
    # NLopt inequalities are <= 0; the manuscript convention is >= 0.
    NLopt.inequality_constraint!(opt,function(out,x,grad)
        vals,J=cached(x,!isempty(grad));out[:]=-vals[2+ne:1+ne+ni]
        !isempty(grad) && (grad[:,:]=-permutedims(J[2+ne:1+ne+ni,:]));nothing
    end,fill(1e-9,ni))
    minf,v,status=NLopt.optimize(opt,Float64.(initial))
    d=diagnostics(ex,v,mode;sign,h1_budget,kmax)
    violation=max(maximum(abs,d.equal),maximum(max.(0.,-d.ineq)))
    (parameters=v,diagnostics=d,feasible=violation<2e-7,violation=violation,
     status=status,objective=minf,evaluations=NLopt.numevals(opt),
     method="Julia model + NLopt native SLSQP (finite-difference derivatives)")
end

end
