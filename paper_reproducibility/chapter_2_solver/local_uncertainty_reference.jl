# Independent reference routines used by the package regression tests.
# Retained from the original methods verification; not a paper result.
module PaperReproduction
using ELES, LinearAlgebra, Random
function profile_matrix(model,z)
    A=zeros(length(z),model.nparameters)
    for (i,v) in enumerate(z)
        k=clamp(searchsortedlast(model.interfaces,v),1,length(model.kinds))
        lo,hi=model.interfaces[k:k+1];x=(2v-lo-hi)/(hi-lo)
        left,right=model.left_index[k],model.right_index[k]
        if model.kinds[k]==:constant;A[i,left]=1
        elseif model.kinds[k]==:linear;A[i,left]=(1-x)/2;A[i,right]=(1+x)/2
        elseif model.kinds[k]==:quadratic
            A[i,left]=x*(x-1)/2;A[i,right]=x*(x+1)/2;A[i,model.mid_index[k]]=1-x*x
        else;throw(ArgumentError("uncertainty helper supports degrees 0,1,2"))
        end
    end
    A
end
function percentile(v,p)
    s=sort(v);x=1+(length(s)-1)*p;i=floor(Int,x);j=min(i+1,length(s))
    s[i]+(x-i)*(s[j]-s[i])
end
"""Box-conditioned local Gauss-Newton intervals; not a nonlinear posterior.
`noise` supplies the known synthetic residual, never the inverse objective.
"""
function local_uncertainty(model,values,z,noise;draws=20000,rng=MersenneTwister(20261017))
    draws>=2 || throw(ArgumentError("at least two draws are required"))
    theta=log.(values);p=length(theta);Iden=Matrix{Float64}(I,p,p)
    stacked(th)=begin w=ekman_forward(model,exp.(th),z);[real.(w);imag.(w)] end
    jac(h)=hcat([(stacked(theta+h*Iden[:,j])-stacked(theta-h*Iden[:,j]))/(2h) for j in 1:p]...)
    J=jac(1e-5);stepcheck=norm(J-jac(5e-6))/norm(J)
    @assert rank(J)==p && stepcheck<1e-6
    sigma=norm(noise)/sqrt(2length(z));cov=sigma^2*inv(Symmetric(J'J))
    logs=theta.+cholesky(Symmetric(cov)).L*randn(rng,p,draws)
    in_box=vec(all((log(.06).<=logs).&(logs.<=log(.50));dims=1))
    accepted=Int[]
    for j in findall(in_box)
        sample=exp.(logs[:,j])
        try
            for k in eachindex(model.kinds);ELES._kcoef(model,sample,k);end
            push!(accepted,j)
        catch err
            err isa ArgumentError || rethrow()
        end
    end
    length(accepted)>=2 || throw(ArgumentError("too few admissible local Gaussian samples"))
    curves=profile_matrix(model,z)*exp.(logs[:,accepted])
    lower=[percentile(collect(row),.025) for row in eachrow(curves)]
    upper=[percentile(collect(row),.975) for row in eachrow(curves)]
    selected=argmin(abs.(z.-.5))
    (lower=lower,upper=upper,selected=curves[selected,:],covariance=cov,
     rank=rank(J),step_check=stepcheck,sigma=sigma,
     fraction_in_box=count(in_box)/draws,fraction_admissible=length(accepted)/draws)
end
end
