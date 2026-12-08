# Data for the inversion figure (redrawn in Python by
# physics_paper/extended/figures/make_figures.py), from the archived fit.
# From the package root: julia --project=. scripts/export_inversion_figure_data.jl
using Pkg
root=dirname(@__DIR__);Pkg.activate(root)
include(joinpath(root,"examples","paper_reproduction.jl"))
using .PaperReproduction, ELES, Random, Printf, DelimitedFiles
data,results=PaperReproduction.saved_inversion(root)
z=data[:,1];clean=data[:,3].+im.*data[:,4];obs=data[:,5].+im.*data[:,6]
rng=MersenneTwister(20261017)   # one stream for the three models, as in inversion_figure
out=joinpath(root,"results","paper");mkpath(out)
for kind in (:constant,:linear,:quadratic)
    K,fit,EK=results[kind]
    model=LayerModel(range(0.,1.;length=PaperReproduction.LAYERS[kind]+1);kind)
    u=local_uncertainty(model,fit.values,z,obs.-clean;draws=20000,rng)
    writedlm(joinpath(out,"inversion_selected_$(kind).csv"),u.selected,',')
    open(joinpath(out,"inversion_curves_$(kind).csv"),"w") do io
        println(io,"z,K_fit,lower95,upper95,u_fit,v_fit")
        for i in eachindex(z)
            @printf(io,"%.17g,%.17g,%.17g,%.17g,%.17g,%.17g\n",z[i],K[i],u.lower[i],u.upper[i],real(fit.prediction[i]),imag(fit.prediction[i]))
        end
    end
    @printf("%-10s E_K %.4f%%  admissible %.4f  selected n=%d\n",kind,100EK,u.fraction_admissible,length(u.selected))
end
