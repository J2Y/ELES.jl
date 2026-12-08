"""Zero upper-flux variant of the archived wall-resolved W/F experiments.

Uses the same Julia flux-state recurrence and SLSQP driver as the Dirichlet
case. Numerical root finding and optimization are new Julia calculations;
archived candidates can also be re-evaluated without claiming a fresh search.
"""
module WallZeroFlux

using LinearAlgebra
include(joinpath(@__DIR__, "WallSLSQP.jl"))
const WS = WallSLSQP.WallStudy
const WE = WS.WallEkman

function zero_solve(edges, k, xs)
    length(edges)==length(k)>=2 || throw(DimensionMismatch("edge viscosity count"))
    all(diff(edges).>0) && all(k.>0) || throw(ArgumentError("invalid grid or viscosity"))
    issorted(xs) && all(x->edges[1]<=x<=edges[end],xs) || throw(ArgumentError("invalid heights"))
    P=(1.0+0im,0.0+0im,0.0+0im,1.0+0im)
    for j in 1:length(edges)-1
        P=WE._mul(WE._one(k[j],k[j+1],edges[j+1]-edges[j],1.0),P)
    end
    # [Wtop,qtop]=P[-1,q0]; qtop=0 => q0=P21/P22.
    w=-1.0+0im; q=P[3]/P[4]
    wout=Vector{ComplexF64}(undef,length(xs)); qout=similar(wout); idx=1
    while idx<=length(xs) && xs[idx]<=edges[1]
        wout[idx]=w; qout[idx]=q; idx+=1
    end
    for j in 1:length(edges)-1
        left=edges[j]; h=edges[j+1]-left; right=edges[j+1]
        while idx<=length(xs) && xs[idx]<=right+1e-14
            if xs[idx]==edges[end]
                # det(P)=1; Wtop=-1/P22. Avoid catastrophic cancellation.
                wout[idx]=-inv(P[4]); qout[idx]=0im
            else
                T=WE._one(k[j],k[j+1],h,clamp((xs[idx]-left)/h,0.0,1.0))
                wout[idx]=T[1]*w+T[2]*q; qout[idx]=T[3]*w+T[4]*q
            end
            idx+=1
        end
        T=WE._one(k[j],k[j+1],h,1.0)
        w,q=T[1]*w+T[2]*q,T[3]*w+T[4]*q
    end
    idx==length(xs)+1 || error("not all evaluation heights were reached")
    wout,qout
end

forward(A,a;grid=WE.mesh(),xs=[0.,.5,.75,1.,1.5,2.,4.]) =
    zero_solve(grid,WE.profile(grid,A,a),xs)

function consistent_A(a;grid=WE.mesh(),tol=1e-12)
    residual(A)=WE.consistent_residual(A,forward(A,a;grid,xs=[0.])[2][1])
    lo,hi=.05,30.; fl,fh=residual(lo),residual(hi)
    signbit(fl)!=signbit(fh) || error("root is not bracketed")
    for _ in 1:200
        c=lo-fl*(hi-lo)/(fh-fl)
        (lo<c<hi && isfinite(c)) || (c=(lo+hi)/2)
        fc=residual(c)
        (abs(fc)<tol || hi-lo<tol) && return c
        if signbit(fc)==signbit(fl); lo,fl=c,fc; else; hi,fh=c,fc; end
    end
    error("self-consistent amplitude did not converge")
end

struct Experiment
    base::WE.Experiment
    w0::Vector{ComplexF64}
    q0v::Vector{ComplexF64}
    q0::ComplexF64
    veer0::Float64
end
Base.getproperty(ex::Experiment,s::Symbol) = s in (:base,:w0,:q0v,:q0,:veer0) ? getfield(ex,s) : getproperty(getfield(ex,:base),s)
function Experiment(;level=2,heights=[.5,1.,1.5,2.],tol=.01)
    grid=WE.mesh(level); A=consistent_A(zeros(6);grid)
    base=WE.Experiment(;level,heights,tol,A0_override=A)
    w,q=forward(A,zeros(6);grid,xs=base.xs)
    veer=angle((w[base.ib[2]]+1)*conj(w[base.ib[1]]+1))
    Experiment(base,w,q,q[1],veer)
end
function WE.evaluate(ex::Experiment,v::AbstractVector)
    length(v)==7 || throw(DimensionMismatch("amplitude plus six coefficients"))
    A=v[1];a=v[2:end]; w,q=forward(A,a;grid=ex.grid,xs=ex.xs)
    k=WE.profile(ex.nx,A,a); ki,dki=WE.profile(ex.xint,A,a;derivative=true)
    d=ki-ex.k0int;dd=dki-ex.dk0int
    (;w,q,k,integral=dot(ex.wint,d),l2=dot(ex.wint,d.*d),h1=dot(ex.wint,dd.*dd),
      wind_rms=sqrt(sum(abs2,w[ex.iw]-ex.w0[ex.iw])/length(ex.iw)),
      self=WE.consistent_residual(A,q[1]),
      veer=angle((w[ex.ib[2]]+1)*conj(w[ex.ib[1]]+1)))
end

end
