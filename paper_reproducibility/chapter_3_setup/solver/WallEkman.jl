module WallEkman

using LinearAlgebra

export mesh, profile, solve_profile, forward, consistent_residual, consistent_A,
       Experiment, evaluate, initial

# Dimensional parameters and scalings used in the archived W/F experiments.
const NU = 1.5e-5
const KR = 5.0
const G = 10.0
const F = 1e-4
const KAPPA = 0.4
const APLUS = 17.406894230421
const L = 4.0
const DELTA = sqrt(2KR/F)
const EPS = NU/KR
const FREQ = collect(1.0:6.0) .* (pi/L)
const SCALE = KR*G/DELTA
const ORDER = 32

"""The original graded 400-, 800-, ... layer mesh."""
function mesh(level::Integer=1)
    level > 0 || throw(ArgumentError("level must be positive"))
    geometric = exp.(range(log(1e-9), log(0.2), length=200level))
    geometric[1] = 1e-9
    geometric[end] = 0.2
    return unique(vcat(0.0, geometric, range(0.2, L, length=200level+1)))
end

"""Total nondimensional viscosity, optionally with its x derivative."""
function profile(x::AbstractVector, A, a::AbstractVector; derivative::Bool=false)
    length(a) == 6 || throw(DimensionMismatch("six shape coefficients required"))
    A > 0 || throw(ArgumentError("A must be positive"))
    T = promote_type(eltype(x), typeof(A), eltype(a), Float64)
    k = Vector{T}(undef, length(x))
    grad = derivative ? similar(k) : nothing
    xv = APLUS*NU*KAPPA/(A*KR)
    for j in eachindex(x)
        z = x[j]
        d = -expm1(-z/xv)
        e = exp(-z/xv)
        s = sum(a[i]*sin(z*FREQ[i]) for i in 1:6)
        amp = exp(s)
        g = A*z*exp(-1.4z)*d*d
        k[j] = EPS + g*amp
        if derivative
            gp = A*exp(-1.4z)*((1-1.4z)*d*d + 2z*d*e/xv)
            grad[j] = amp*(gp + g*sum(a[i]*FREQ[i]*cos(z*FREQ[i]) for i in 1:6))
        end
    end
    derivative ? (k, grad) : k
end

# Fundamental flux-state transfer for a single affine layer. This translates
# the 32-term left-endpoint recurrence of forward.c, keeping the same order of
# floating-point operations and supporting real scalar types such as duals.
function _one(ka, kb, h, t)
    d = kb-ka
    R = promote_type(typeof(ka), typeof(kb), typeof(h), typeof(t))
    C = Complex{R}
    out = Vector{C}(undef, 4)
    for col in 1:2
        a = Vector{C}(undef, ORDER+1)
        a[1] = col == 1 ? one(C) : zero(C)
        a[2] = col == 1 ? zero(C) : h/ka
        for n in 0:ORDER-2
            a[n+3] = (2im*h*h*a[n+1] - d*(n+1)*(n+1)*a[n+2])/(ka*(n+1)*(n+2))
        end
        w = a[ORDER+1]
        v = ORDER*a[ORDER+1]
        for n in ORDER-1:-1:0
            w = w*t + a[n+1]
            if n >= 1
                v = v*t + n*a[n+1]
            end
        end
        out[col] = w
        out[2+col] = muladd(d,t,ka)*v/h
    end
    return (out[1], out[2], out[3], out[4])
end

@inline function _mul(a, b)
    (a[1]*b[1] + a[2]*b[3], a[1]*b[2] + a[2]*b[4],
     a[3]*b[1] + a[4]*b[3], a[3]*b[2] + a[4]*b[4])
end

"""Solve the W/F Dirichlet problem for nodal viscosity on a supplied grid.

The top boundary is W(L)=0 and the bottom boundary is W(0)=-1. Heights must
be sorted and lie within the grid. Returns complex `(W, q)` vectors, with
`q=K dW/dx`. The default enforces the exact upper Dirichlet condition. At
that endpoint it evaluates `q=1/P12`, using unit determinant of the exact
flux-state transfer, rather than subtracting two large shooting terms. Set
`historical=true` only to reproduce the finite-precision C endpoint residual.
"""
function solve_profile(edges::AbstractVector, k::AbstractVector, xs::AbstractVector; historical::Bool=false)
    length(edges) == length(k) >= 2 || throw(DimensionMismatch("one K value per edge required"))
    all(diff(edges) .> 0) || throw(ArgumentError("grid must be strictly increasing"))
    all(k .> 0) || throw(ArgumentError("viscosity must be positive"))
    issorted(xs) || throw(ArgumentError("evaluation heights must be sorted"))
    all(x -> edges[1] <= x <= edges[end], xs) || throw(ArgumentError("height outside grid"))
    R = promote_type(eltype(edges), eltype(k), eltype(xs), Float64)
    C = Complex{R}
    P = (one(C), zero(C), zero(C), one(C))
    for j in 1:length(edges)-1
        T = _one(k[j], k[j+1], edges[j+1]-edges[j], 1.0)
        P = _mul(T, P)
    end
    w = -one(C)
    q = P[1]/P[2]
    wout = Vector{C}(undef, length(xs))
    qout = similar(wout)
    idx = 1
    while idx <= length(xs) && xs[idx] <= edges[1]
        wout[idx] = w; qout[idx] = q; idx += 1
    end
    for j in 1:length(edges)-1
        l = edges[j]; h = edges[j+1]-l; r = edges[j+1]
        while idx <= length(xs) && xs[idx] <= r+1e-14
            if !historical && xs[idx] == edges[end]
                wout[idx] = zero(C)
                qout[idx] = inv(P[2])
            else
                t = clamp((xs[idx]-l)/h, 0.0, 1.0)
                T = _one(k[j], k[j+1], h, t)
                wout[idx] = T[1]*w + T[2]*q
                qout[idx] = T[3]*w + T[4]*q
            end
            idx += 1
        end
        T = _one(k[j], k[j+1], h, 1.0)
        w, q = T[1]*w + T[2]*q, T[3]*w + T[4]*q
    end
    idx == length(xs)+1 || error("not all evaluation heights were reached")
    return wout, qout
end

function forward(A, a::AbstractVector; grid=mesh(), xs=[0.,0.5,0.75,1.,1.5,2.,4.], historical::Bool=false)
    solve_profile(grid, profile(grid,A,a), xs; historical=historical)
end

consistent_residual(A, q) = A - KAPPA*DELTA/KR*sqrt(SCALE*abs(q))

"""Solve the self-consistent amplitude with a bracketed secant iteration."""
function consistent_A(a::AbstractVector; grid=mesh(), xtol=1e-12, maxiter=200)
    residual(A) = consistent_residual(A, forward(A, a; grid=grid, xs=[0.0])[2][1])
    lo, hi = 0.05, 30.0
    flo, fhi = residual(lo), residual(hi)
    signbit(flo) != signbit(fhi) || error("self-consistency root is not bracketed")
    for _ in 1:maxiter
        c = lo - flo*(hi-lo)/(fhi-flo)
        if !(lo < c < hi) || !isfinite(c)
            c = (lo+hi)/2
        end
        fc = residual(c)
        (abs(fc) <= xtol || hi-lo <= xtol) && return c
        if signbit(fc) == signbit(flo)
            lo, flo = c, fc
        else
            hi, fhi = c, fc
        end
    end
    error("self-consistency iteration did not converge")
end

function _leggauss(n::Integer)
    beta = [k/sqrt(4k*k-1) for k in 1:n-1]
    F = eigen(SymTridiagonal(zeros(n), beta))
    return F.values, 2 .* F.vectors[1,:].^2
end

struct Experiment
    grid::Vector{Float64}; heights::Vector{Float64}; tol::Float64
    nx::Vector{Float64}; freq::Vector{Float64}; A0::Float64; k0::Vector{Float64}
    xint::Vector{Float64}; wint::Vector{Float64}; k0int::Vector{Float64}; dk0int::Vector{Float64}
    xs::Vector{Float64}; w0::Vector{ComplexF64}; q0v::Vector{ComplexF64}
    iw::Vector{Int}; ib::Vector{Int}; q0::ComplexF64; veer0::Float64
end

function Experiment(; level=1, heights=[.5,1.,1.5,2.], tol=.01, A0_override=nothing)
    grid = mesh(level); heights = Float64.(collect(heights)); nx = collect(range(0., L, length=1601))
    A0 = A0_override === nothing ? consistent_A(zeros(6); grid=grid) : Float64(A0_override)
    k0 = profile(nx, A0, zeros(6))
    x1,w1 = _leggauss(120); x2,w2 = _leggauss(240)
    xint = vcat(.0005 .* (x1 .+ 1), .001 .+ (L-.001)*.5 .* (x2 .+ 1))
    wint = vcat(.0005 .* w1, (L-.001)*.5 .* w2)
    k0int,dk0int = profile(xint,A0,zeros(6); derivative=true)
    xs = sort(unique(vcat(0.,heights,.75,1.5,4.)))
    w0,q0v = forward(A0,zeros(6); grid=grid,xs=xs)
    iw = [searchsortedfirst(xs,x) for x in heights]; ib = [searchsortedfirst(xs,x) for x in (.75,1.5)]
    q0 = q0v[1]; veer0 = angle((w0[ib[2]]+1)*conj(w0[ib[1]]+1))
    return Experiment(grid,heights,tol,nx,copy(FREQ),A0,k0,xint,wint,k0int,dk0int,xs,w0,q0v,iw,ib,q0,veer0)
end

function evaluate(ex::Experiment,v::AbstractVector)
    length(v)==7 || throw(DimensionMismatch("amplitude plus six coefficients required"))
    A = v[1]; a = v[2:end]
    w,q = forward(A,a; grid=ex.grid,xs=ex.xs)
    k = profile(ex.nx,A,a)
    ki,dki = profile(ex.xint,A,a;derivative=true)
    d = ki-ex.k0int; dd = dki-ex.dk0int
    (; w,q,k,integral=dot(ex.wint,d),l2=dot(ex.wint,d.*d),h1=dot(ex.wint,dd.*dd),
       wind_rms=sqrt(sum(abs2,w[ex.iw]-ex.w0[ex.iw])/length(ex.iw)),
       self=consistent_residual(A,q[1]),
       veer=angle((w[ex.ib[2]]+1)*conj(w[ex.ib[1]]+1)))
end

initial(ex::Experiment) = vcat(ex.A0,zeros(6))

end # module
