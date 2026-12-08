# Run from repository root:
# OPENBLAS_NUM_THREADS=1 julia --compiled-modules=existing --project=paper_reproducibility/shared paper_reproducibility/chapter_2_solver/ad_wall.jl
using ELES, Zygote, LinearAlgebra, Printf, DelimitedFiles
const outdir = get(ENV,"WALL_AD_OUTDIR",joinpath(@__DIR__,"output"))
mkpath(outdir)
const delta=sqrt(2*5.0/1e-4)
const nu=1.5e-5
const kr=5.0
const epsk=nu/kr
const kap=.4
const aplus=17.406894230421
const L=4.0
const Aref=length(ARGS)>1 ? parse(Float64,ARGS[2]) : 5.705989120640316
const freq=collect(1.:6.)*pi/L
const n=length(ARGS)>0 ? parse(Int,ARGS[1]) : 100
const z=sort(unique(vcat(0.,exp.(range(log(1e-9),log(.2),length=n)),collect(range(.2,4.,length=n+1)))))
const model=LayerModel(z; kind=:linear)
const sinmat=sin.(z .* permutedims(freq))
function viscosity_nodes(p)
    A=p[1]; aa=p[2:7]
    xv=aplus*nu*kap/(A*kr)
    damp=-expm1.(-z ./ xv)
    epsk .+ A .* z .* exp.(-1.4 .* z) .* damp.^2 .* exp.(sinmat*aa)
end
function observables(p)
    s=solve_layered(model,viscosity_nodes(p),2im,-1+0im,0im;order=40)
    a=1+field(s,.75);b=1+field(s,1.5);q=flux(s,0.)
    [angle(b*conj(a)),real(q),imag(q)]
end
p=[Aref;zeros(6)]
print("layers=",length(z)-1,"\n"); flush(stdout)
fwd=@timed observables(p); val=fwd.value
println("forward  ",fwd.time," values=",val);flush(stdout)
ad=@timed Zygote.jacobian(observables,p)[1]; jac=ad.value
println("jacobian ",ad.time);flush(stdout)
open(joinpath(outdir,"ad_wall_jac_$(length(z)-1).csv"),"w") do f
    writedlm(f,jac,',')
end
open(joinpath(outdir,"ad_wall_check_$(length(z)-1).csv"),"w") do f
    println(f,"output,parameter,step,ad,finite_difference,absolute_error")
    for j in 1:7, h in [1e-4,1e-5,1e-6]
        d=zeros(7);d[j]=h
        fd=(observables(p+d)-observables(p-d))/(2h)
        for i in 1:3
            @printf(f,"%d,%d,%.1e,%.16g,%.16g,%.16g\n",i,j,h,jac[i,j],fd[i],abs(jac[i,j]-fd[i]))
        end
    end
end
println("AD check complete");flush(stdout)
