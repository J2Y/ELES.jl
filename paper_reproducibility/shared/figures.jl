#!/usr/bin/env julia
# Julia/GR redraw of the six manuscript figures, using archived results.
# Rendering differs from the historical Matplotlib figures; numerical inputs,
# meanings of bands, and lower legends are retained. No Python or C is called.
ENV["GKSwstype"] = get(ENV, "GKSwstype", "100")
using Plots, NPZ, JSON, LaTeXStrings, QuadGK, Statistics, DelimitedFiles, ELES

const ROOT = normpath(joinpath(@__DIR__, ".."))
const EXT = joinpath(ROOT, "chapter_5_dns", "ensemble")
const WALL = joinpath(ROOT, "chapter_4_wall")
include(joinpath(ROOT, "chapter_3_setup", "solver", "WallEkman.jl"))
using .WallEkman

const DEST = get(ENV, "EKMAN_FIGURE_DIR", joinpath(@__DIR__, "output"))
mkpath(DEST)
gr()
default(fontfamily="Times New Roman", guidefontsize=9, tickfontsize=8,
        legendfontsize=8, linewidth=1.2, framestyle=:box, gridalpha=0.14,
        legend_background_color=:transparent, legend_foreground_color=:transparent,
        left_margin=4Plots.mm, right_margin=2Plots.mm, bottom_margin=2Plots.mm,
        top_margin=2Plots.mm, size=(477, 288), dpi=280)
const SHADE = "#4b9bb3"
const BLUE = "#176981"
const RED = "#b64141"
const AMBER = "#9a681c"
const WIND = "#d55e00"
const STRESS = "#2166ac"
const GREEN = "#009e73"

function legendpanel(items; columns=length(items))
    p=plot(;axis=false,grid=false,framestyle=:none,legend=:bottom,
           legend_columns=columns,background_color=:white, margin=0Plots.mm)
    for (label,color,ls,lw,alpha) in items
        if label == "DNS"
            scatter!(p,[NaN],[NaN];label=label,markercolor=:white,
                     markerstrokecolor=:black,markersize=3)
        else
            plot!(p,[NaN],[NaN];label=label,c=color,ls=ls,lw=lw,alpha=alpha)
        end
    end
    return p
end

function savefigure(p, stem)
    for extension in ("pdf", "png")
        path = joinpath(DEST, "$(stem).$(extension)")
        savefig(p, path)
        isfile(path) && filesize(path) > 0 || error("GR produced an empty figure file: $path")
    end
    println("Wrote ", stem, " to ", DEST)
    return p
end

"""Shade an interval in x at each height y."""
function band!(p, y, lo, hi; color=SHADE, alpha=.3, label="")
    keep = findall(i -> isfinite(y[i]) && isfinite(lo[i]) && isfinite(hi[i]), eachindex(y))
    yy, left, right = y[keep], lo[keep], hi[keep]
    polygon = Shape(vcat(left, reverse(right)), vcat(yy, reverse(yy)))
    plot!(p, polygon; c=color, fillalpha=alpha, linealpha=0, label=label)
end

function bandpanel(y, q, ref; show_range=false, xlab="", ylab="", letter="")
    p = plot(; xlabel=xlab, ylabel=ylab, ylim=(0,4), title=letter,
             titlelocation=:left, titlefontsize=10, legend=false)
    if show_range
        band!(p, y, vec(q[1,:]), vec(q[5,:]); alpha=.14, label="Sample range")
    end
    band!(p, y, vec(q[2,:]), vec(q[4,:]); alpha=.32, label="5–95% of cases")
    plot!(p, vec(q[3,:]), y; c=BLUE, label="Sample median")
    plot!(p, ref, y; c=:black, ls=:dash, label="Reference")
    return p
end

function fig1()
    # Re-evaluate the Ekman reference with the Julia flux-state solver.
    grid = mesh(4)
    A = consistent_A(zeros(6); grid=grid)
    ustar = A * WallEkman.KR / (WallEkman.KAPPA * WallEkman.DELTA)
    yp = sort(unique(vcat(10 .^ range(-1, 5, length=400), [100., 1000., 100000.])))
    x = yp .* WallEkman.NU ./ (ustar * WallEkman.DELTA)
    w, q = forward(A, zeros(6); grid=grid, xs=x)
    _, qwall = forward(A, zeros(6); grid=grid, xs=[0.])
    up = real.(WallEkman.G .* (w .+ 1) .* conj(qwall[1]/abs(qwall[1]))) ./ ustar
    kt = (profile(x, A, zeros(6)) .- WallEkman.EPS) ./ WallEkman.EPS
    archived=JSON.parsefile(joinpath(ROOT,"chapter_3_setup","validation","walllaw.json"))
    isapprox(A,archived["reference"]["amplitude"];rtol=1e-7) || error("wall-law reference amplitude differs from archive")
    for height in (100.,1000.,100000.)
        i=only(findall(==(height),yp))
        expected=archived["height_checks"][string(height)]["uplus_parallel_ekman"]
        isapprox(up[i],expected;rtol=1e-7,atol=1e-8) || error("wall-law reference differs at z+=$height")
    end
    slope(s) = 1 / (1 + WallEkman.KAPPA*s*(-expm1(-s/WallEkman.APLUS))^2)
    constant_stress = [quadgk(slope, 0, z; rtol=1e-10, atol=1e-9)[1] for z in yp]
    p1 = plot(yp, up; xscale=:log10, xlim=(.1,1e5), ylim=(0,35), c=BLUE,
              xlabel=L"z^+=u_*z/\nu", ylabel=L"U_{\parallel}^+", xticks=[.1,10.,1000.,100000.], title="(a)",
              titlelocation=:left, legend=:outerbottom, label="Ekman solution")
    plot!(p1, yp, constant_stress; c="#b46b35", ls=:dashdot, label="Constant-stress model")
    plot!(p1, yp[yp .<= 20], yp[yp .<= 20]; c=:black, ls=:dot, label=L"U^+=z^+")
    sel = yp .>= 30
    plot!(p1, yp[sel], log.(yp[sel])/WallEkman.KAPPA .+ 5.2; c=:black, ls=:dash,
          label=L"\kappa^{-1}\ln z^++5.2")
    p2 = plot(yp, kt; xscale=:log10, yscale=:log10, xlim=(.1,1e5), c=BLUE,
              xlabel=L"z^+=u_*z/\nu", ylabel=L"K_t/\nu", xticks=[.1,10.,1000.,100000.], title="(b)",
              titlelocation=:left, legend=:outerbottom, label=L"K_t/\nu")
    sel = yp .<= 1
    plot!(p2, yp[sel], WallEkman.KAPPA .* yp[sel].^3 ./ WallEkman.APLUS^2;
          c=:black, ls=:dot, label=L"\kappa(z^+)^3/(A^+)^2")
    sel = yp .>= 100
    plot!(p2, yp[sel], WallEkman.KAPPA .* yp[sel]; c=:black, ls=:dash, label=L"\kappa z^+")
    savefigure(plot(p1,p2; layout=(1,2), size=(477,310)), "fig1_walllaw")
end

function fig2()
    d = npzread(joinpath(WALL,"ensemble","profiles_W.npz"))
    y = d["x"]; u0=d["u0"]; q0=d["q0"]
    fields = [d["k"],d["u"],d["v"],d["q"],d["du_pct"],d["dv_pct"],d["dq_pct"]]
    refs = [d["k0"],real.(u0),imag.(u0),abs.(q0),zeros(length(y)),zeros(length(y)),zeros(length(y))]
    labels = [L"k=K/K_r",L"U/G",L"V/G",L"|q|",L"100(U-U_0)/G",L"100(V-V_0)/G",L"100(|q|-|q_0|)/|q_0(0)|"]
    ps=[]
    xticks_all = [[0.,.75,1.5],[0.,.5,1.],[0.,.06,.12],[0.,.15,.3],[-1.,0.,1.],[-.5,0.,.5],[-2.,0.,2.]]
    for i in 1:7
        p=bandpanel(y, fields[i], refs[i]; xlab=labels[i], ylab=i in (1,5) ? L"x=z/\delta" : "", letter="($(Char(96+i)))")
        plot!(p; xticks=xticks_all[i])
        if !(i in (1,5)); plot!(p; yformatter=_ -> ""); end
        if i == 7; plot!(p; guidefontsize=8); end
        if i in (2,3,5,6)
            for h in (.5,1.,1.5,2.)
                hline!(p,[h]; c=:gray, alpha=.55, ls=:dot, label="")
            end
        end
        push!(ps,p)
    end
    leg=legendpanel([("5–95% of cases",SHADE,:solid,8,.32), ("Sample median",BLUE,:solid,2,1.),
                     ("Reference",:black,:dash,2,1.), ("Wind observation heights",:gray,:dot,2,.55)];columns=2)
    lay = @layout [grid(1,4); grid(1,3); a{0.15h}]
    savefigure(plot(ps...,leg; layout=lay, size=(477,396)), "fig2_wind")
end

function fig3()
    d=npzread(joinpath(WALL,"ensemble","profiles_F.npz"))
    # Read only numeric metrics; the historical archive also has a Unicode
    # labels array, which NPZ.jl does not need to decode for this figure.
    f=npzread(joinpath(WALL,"ensemble","sample_F.npz"),["metrics"])
    results=JSON.parsefile(joinpath(WALL,"experiments","results_1600.json"))["searches"]
    y=d["x"]
    p1=bandpanel(y,d["k"],d["k0"];xlab=L"k=K/K_r",ylab=L"x=z/\delta",letter="(a)")
    for (name,color,ls,label) in (("F_min",AMBER,:dash,"Local min."),("F_max",RED,:solid,"Local max."))
        b=results[name]["best"]
        plot!(p1,profile(y,b["A"],Float64.(b["a"])),y;c=color,ls=ls,label=label)
    end
    vals=Float64.(f["metrics"][:,3]); edges=range(minimum(vals),maximum(vals),length=41)
    counts=zeros(40)
    for v in vals
        counts[clamp(searchsortedlast(edges,v),1,40)] += 100/length(vals)
    end
    mid=(edges[1:end-1] .+ edges[2:end])./2
    p2=bar(mid,counts;bar_width=step(edges)*.98,c=SHADE,alpha=.58,linealpha=0,
           xlabel=L"\Delta(\Delta\theta)\;\mathrm{(degrees)}",ylabel="Sample fraction (%)",
           title="(b)",titlelocation=:left,legend=false,label="Cases")
    vline!(p2,[0.];c=:black,ls=:dash,label="Reference")
    for (name,color,ls,label) in (("F_min",AMBER,:dash,"Local min."),("F_max",RED,:solid,"Local max."))
        vline!(p2,[results[name]["best"]["veer_change_deg"]];c=color,ls=ls,label=label)
    end
    leg=legendpanel([("5–95% of cases",SHADE,:solid,8,.32), ("Sample median",BLUE,:solid,2,1.),
                     ("Reference",:black,:dash,2,1.), ("Local min.",AMBER,:dash,2,1.),
                     ("Local max.",RED,:solid,2,1.)]; columns=3)
    lay=@layout [grid(1,2); a{0.16h}]
    savefigure(plot(p1,p2,leg;layout=lay,size=(477,259)), "fig3_veer")
end

function fig4()
    d=npzread(joinpath(WALL,"ensemble","profiles_F.npz")); y=d["x"]
    qs=[d["k"],1000 .* d["speed"],d["angle_deg"],1000 .* d["qdelta"]]
    refs=[d["k0"],zeros(length(y)),zeros(length(y)),zeros(length(y))]
    labels=[L"k=K/K_r",L"10^3(|U|-|U_0|)/G",L"\theta-\theta_0\;\mathrm{(degrees)}",L"10^3(|q|-|q_0|)"]
    ps=[]
    xticks_all = [[0.,.75,1.5],[-4.,0.,4.],[-.2,0.,.2],[-5.,0.,5.]]
    for i in 1:4
        sel=i==3 ? findall(y .>= 1e-4) : eachindex(y)
        p=bandpanel(y[sel],qs[i][:,sel],refs[i][sel];show_range=true,xlab=labels[i],
                    ylab=i==1 ? L"x=z/\delta" : "",letter="($(Char(96+i)))")
        plot!(p; xticks=xticks_all[i])
        i != 1 && plot!(p; yformatter=_ -> "")
        push!(ps,p)
    end
    leg=legendpanel([("Sample range",SHADE,:solid,8,.14), ("5–95% of cases",SHADE,:solid,8,.32),
                     ("Sample median",BLUE,:solid,2,1.), ("Reference",:black,:dash,2,1.)];columns=2)
    lay=@layout [grid(1,4); a{0.19h}]
    savefigure(plot(ps...,leg;layout=lay,size=(477,231)), "fig4_veer_response")
end

function fig5()
    csv=joinpath(ROOT,"chapter_5_dns","data","Ek10re08k_rev1.csv")
    isfile(csv) || error("DNS CSV missing; run chapter_5_dns/fetch_dns.jl first")
    data=readdlm(csv,',',Float64;skipstart=1)
    x,y=data[:,1],data[:,2]
    u=complex.(data[:,3],data[:,4]); q=complex.(data[:,5],data[:,6])
    wind=npzread(joinpath(EXT,"fig6_wind","samples.npz"))
    stress=npzread(joinpath(EXT,"fig6_stress","samples.npz"))
    wrows=JSON.parsefile(joinpath(ROOT,"chapter_5_dns","results","reynolds_sweep_v2.json"))["rows"]
    srows=JSON.parsefile(joinpath(ROOT,"chapter_5_dns","results","workflow_comparison_v2.json"))["rows"]
    pick(r)=r["case"]=="Ek10re08k_rev1" && r["degree"]==1 && r["layers"]==6
    wf=only(filter(pick,wrows)); sf=only(filter(pick,srows))
    function baseline(row,key)
        model=LayerModel(Float64.(row["edges"]);kind=:linear)
        # The last fitted layer has radius ≈1.54; at order 40 the ELES
        # finite-order guard rejects it. Order 160 meets the guard without
        # changing the fitted piecewise-linear viscosity profile.
        solution=solve_layered(model,Float64.(row[key]),.1im,u[1]-1,u[end]-1;order=160)
        return 1 .+ field(solution,x), flux(solution,x)
    end
    uw,qw=baseline(wf,"values");us,qs=baseline(sf,"stress_based_values")
    labels=[L"U/G",L"V/G",L"10^3Q_x",L"10^3Q_y"]
    truth=[real.(u),imag.(u),real.(q),imag.(q)]
    line_s=[real.(us),imag.(us),real.(qs),imag.(qs)]
    line_w=[real.(uw),imag.(uw),real.(qw),imag.(qw)]
    samples_s=[real.(stress["wind"]),imag.(stress["wind"]),real.(stress["stress"]),imag.(stress["stress"])]
    samples_w=[real.(wind["wind"]),imag.(wind["wind"]),real.(wind["stress"]),imag.(wind["stress"])]
    ps=[]
    xticks_all = [[.5,1.],[0.,.1,.2],[0.,1.5,3.],[-1.,0.,1.]]
    for i in 1:4
        scale=i<=2 ? 1 : 1000
        p=plot(; xlabel=labels[i],ylabel=i==1 ? L"y/\delta_\tau" : "",ylim=(.02,1),
               title="($(Char(96+i)))",titlelocation=:left,legend=false)
        for (s,c,label) in ((samples_s[i],STRESS,"Stress–shear fit"),(samples_w[i],WIND,"Wind-only fit"))
            qq=mapslices(z->quantile(z,[.05,.95]),s;dims=1)
            band!(p,y,scale .* vec(qq[1,:]),scale .* vec(qq[2,:]);color=c,alpha=.18,label=label)
        end
        plot!(p,scale .* line_s[i],y;c=STRESS,ls=:dash,label="")
        plot!(p,scale .* line_w[i],y;c=WIND,label="")
        scatter!(p,scale .* truth[i],y;markercolor=:white,markerstrokecolor=:black,markerstrokewidth=.5,markersize=1.2,label="DNS")
        plot!(p; xticks=xticks_all[i])
        i != 1 && plot!(p; yformatter=_ -> "")
        push!(ps,p)
    end
    leg=legendpanel([("DNS",:black,:solid,2,1.), ("Stress–shear fit",STRESS,:dash,3,1.),
                     ("Wind-only fit",WIND,:solid,3,1.)])
    lay=@layout [grid(1,4); a{0.15h}]
    savefigure(plot(ps...,leg;layout=lay,size=(477,252)), "fig5_dns")
end

function fig6()
    d=npzread(joinpath(EXT,"fig7","percentiles.npz")); y=d["z"]
    ps=[]
    for (part,component,sub) in (("real",real,"x"),("imag",imag,"y"))
        p=plot(;xlabel=latexstring("10^3\\Delta Q_{$sub}"),ylabel=part=="real" ? L"y/\delta_\tau" : "",
               title=part=="real" ? "(a)" : "(b)",xticks=part=="real" ? [-.6,-.3,0.] : [-.3,-.1,.1],titlelocation=:left,legend=false)
        a=d["error_$(part)"]; band!(p,y,1000 .* vec(a[1,:]),1000 .* vec(a[3,:]);color=:gray,alpha=.2,label="5–95% of cases")
        plot!(p,1000 .* component.(d["baseline_error"]),y;c=:black,label="Flux error")
        part=="imag" && plot!(p; yformatter=_ -> "")
        push!(ps,p)
    end
    for (part,component,sub) in (("real",real,"x"),("imag",imag,"y"))
        p=plot(;xlabel=latexstring("10^3\\times\\mathrm{term},\\;$(sub)\\;\\mathrm{component}"),ylabel=part=="real" ? L"y/\delta_\tau" : "",
               title=part=="real" ? "(c)" : "(d)",xticks=part=="real" ? [-.6,0.,.3] : [-.3,-.1,.1],titlelocation=:left,legend=false)
        for (name,key,color,ls,label) in (("offset","baseline_offset",WIND,:dash,"Offset"),("wind","baseline_wind","#0072b2",:dashdot,"Integrated wind error"))
            a=d["$(name)_$(part)"]
            band!(p,y,1000 .* vec(a[1,:]),1000 .* vec(a[3,:]);color=color,alpha=.15,label="")
            plot!(p,1000 .* component.(d[key]),y;c=color,ls=ls,label=label)
        end
        plot!(p,1000 .* component.(d["dns_term"]),y;c=GREEN,ls=:dot,label="DNS residual")
        part=="imag" && plot!(p; yformatter=_ -> "")
        push!(ps,p)
    end
    for p in ps; vline!(p,[0.];c=:gray,lw=.5,label=""); end
    leg=legendpanel([("Flux error",:black,:solid,2,1.), ("Offset",WIND,:dash,2,1.),
                     ("Integrated wind error","#0072b2",:dashdot,2,1.), ("DNS residual",GREEN,:dot,2,1.)];columns=2)
    lay=@layout [grid(2,2); a{0.12h}]
    savefigure(plot(ps...,leg;layout=lay,size=(477,389)), "fig6_budget")
end

if abspath(PROGRAM_FILE) == @__FILE__
    functions=(fig1,fig2,fig3,fig4,fig5,fig6)
    selected=isempty(ARGS) ? (1:6) : parse.(Int,ARGS)
    for i in selected
        1 <= i <= 6 || error("figure numbers must lie in 1:6")
        functions[i]()
    end
end
