#!/usr/bin/env julia
# Import the six publicly available TUS Ekman DNS files without Python.
# Cubic splines use not-a-knot end conditions (as in scipy CubicSpline);
# PCHIP uses the Fritsch-Butland monotonic slopes used in the original study.
using Downloads, SHA, DelimitedFiles, LinearAlgebra, Printf

const ROOT = normpath(joinpath(@__DIR__, ".."))
const CASES = [
    ("Ek10re08k_rev1.dat", "d0ef3d5f8bf51b064c8cb4157169d65083579e91fab80042290e227d0d9adab2"),
    ("Ek10re08kw_rev1.dat", "d8f0894cb45f4fdbd0864a1e20aac4fe9e45a4b01862029fb11a9fd42ad3ed0b"),
    ("Ek10re13k.dat", "9ac2c6ef8df7cc66a285706c2d971743c96606c1a345bbdc07b15c3e4c344235"),
    ("Ek10re18k.dat", "0701e4b3516aa8a8aa357dbfe9aee7705aefb2cc0cd372188bf45f1418071f79"),
    ("Ek10re30k.dat", "32ead0fbae446a915792ff53c51090619b69cb6a1ee635f789dfdef5276c2e46"),
    ("Ek10re65k.dat", "227aec582b7d3bdd3b256aa025695c83ee582b91268b7eb1f293653866712485"),
]

function readtable(text, heading)
    tail = split(text, heading; limit=2)
    length(tail) == 2 || error("Missing DNS table: $heading")
    rows = Vector{Vector{Float64}}()
    for line in split(tail[2], '\n')[2:end]
        tok = split(line)
        if isempty(tok) || tryparse(Int, tok[1]) === nothing
            isempty(rows) || break
            continue
        end
        push!(rows, parse.(Float64, tok))
    end
    isempty(rows) && error("Empty DNS table: $heading")
    reduce(vcat, permutedims.(rows))
end

function cubic_second(x, y)
    n = length(x); n >= 4 || error("Need at least four nodes")
    h = diff(x); slopes = diff(y) ./ h
    diagonal = 2 .* (h[1:end-1] .+ h[2:end])
    lower = copy(h[2:end-1]); upper = copy(lower)
    rhs = 6 .* diff(slopes)
    diagonal[1] += h[1] * (h[1]+h[2]) / h[2]
    upper[1] -= h[1]^2 / h[2]
    diagonal[end] += h[end] * (h[end]+h[end-1]) / h[end-1]
    lower[end] -= h[end]^2 / h[end-1]
    inner = Tridiagonal(lower, diagonal, upper) \ rhs
    m1 = ((h[1]+h[2])*inner[1] - h[1]*inner[2]) / h[2]
    mn = ((h[end]+h[end-1])*inner[end] - h[end]*inner[end-1]) / h[end-1]
    vcat(m1, inner, mn)
end

function cubic_derivative(x, y, xx)
    second = cubic_second(x, y)
    map(xx) do t
        i = clamp(searchsortedlast(x, t), 1, length(x)-1)
        h = x[i+1]-x[i]; a = (x[i+1]-t)/h; b = (t-x[i])/h
        (y[i+1]-y[i])/h + h*((1-3a^2)*second[i]+(3b^2-1)*second[i+1])/6
    end
end

function pchip_slopes(x, y)
    h = diff(x); delta = diff(y) ./ h; n = length(x)
    d = zeros(eltype(y), n)
    for i in 2:n-1
        a, b = delta[i-1], delta[i]
        if a != 0 && b != 0 && sign(a) == sign(b)
            w1 = 2h[i]+h[i-1]; w2 = h[i]+2h[i-1]
            d[i] = (w1+w2)/(w1/a+w2/b)
        end
    end
    function endpoint(h1,h2,m1,m2)
        q = ((2h1+h2)*m1-h1*m2)/(h1+h2)
        sign(q) != sign(m1) && return zero(q)
        sign(m1) != sign(m2) && abs(q) > 3abs(m1) && return 3m1
        q
    end
    d[1] = endpoint(h[1],h[2],delta[1],delta[2])
    d[end] = endpoint(h[end],h[end-1],delta[end],delta[end-1])
    d
end

function pchip(x, y, xx)
    d = pchip_slopes(x, y)
    map(xx) do v
        i = clamp(searchsortedlast(x,v), 1, length(x)-1)
        h=x[i+1]-x[i]; t=(v-x[i])/h
        (2t^3-3t^2+1)*y[i]+(t^3-2t^2+t)*h*d[i]+
        (-2t^3+3t^2)*y[i+1]+(t^3-t^2)*h*d[i+1]
    end
end

function convert_dns(source, dest)
    text = read(source, String)
    m = match(r"\(delta_tau\)/h = ([0-9.eE+\-]+)", text)
    m === nothing && error("Missing delta_tau/h in $source")
    ratio = parse(Float64, m.captures[1])
    mean = readtable(text, "j   y/delta_tau      u_mean/G")
    stress = readtable(text, "j   y/delta_tau    total_x/(G^2)")
    x = mean[:,2] .* ratio; zdelta = mean[:,2]
    U = complex.(mean[:,3], -mean[:,4]); xf = stress[:,2] .* ratio
    Q = complex.(-stress[:,3], stress[:,4])
    shear = cubic_derivative(x, U, xf)
    kproj = real.(Q .* conj.(shear)) ./ abs2.(shear)
    selected = (zdelta .>= 0.02) .& (zdelta .<= 1.0)
    xi=x[selected]; Ui=U[selected]
    qmean=complex.(pchip(xf,real.(Q),xi),pchip(xf,imag.(Q),xi))
    kd=pchip(xf,kproj,xi)
    open(dest,"w") do io
        println(io,"y_over_h,y_over_delta,U_over_G,V_over_G,Qx_over_G2,Qy_over_G2,Ktotal_over_Gh")
        for (xx,zz,uu,qq,kk) in zip(xi,zdelta[selected],Ui,qmean,kd)
            @printf(io,"%.17e,%.17e,%.17e,%.17e,%.17e,%.17e,%.17e\n",xx,zz,real(uu),imag(uu),real(qq),imag(qq),kk)
        end
    end
    dest
end

function main(args=ARGS)
    source_dir = nothing; out = joinpath(ROOT,"chapter_5_dns","data")
    i = 1
    while i <= length(args)
        flag = args[i]; i < length(args) || error("Missing value for $flag")
        flag == "--source-dir" ? (source_dir = args[i+1]) :
        flag == "--output-dir" ? (out = args[i+1]) : error("Unknown argument: $flag")
        i += 2
    end
    mkpath(out)
    source_out = joinpath(out,"source")
    mkpath(source_out)
    for (name, expected) in CASES
        file = source_dir === nothing ? Downloads.download("https://www.rs.tus.ac.jp/t2lab/db/ekm/text/"*name) : joinpath(source_dir,name)
        digest = bytes2hex(sha256(read(file)))
        digest == expected || error("$name: SHA-256 mismatch: $digest")
        stored = joinpath(source_out,name)
        abspath(file) == abspath(stored) || cp(file,stored;force=true)
        convert_dns(stored,joinpath(out, replace(name, r"\.dat$"=>".csv")))
        println(name, " ", digest)
        source_dir === nothing && rm(file)
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
