# Independently compare Julia forward-mode derivatives with the archived
# 400-layer ELES.jl/Zygote Jacobian and centered finite differences.
using ForwardDiff, DelimitedFiles, Test, Printf
include(joinpath(@__DIR__, "WallEkman.jl"))
using .WallEkman

grid = mesh(1)
function observables(v)
    w,q = forward(v[1],v[2:end]; grid=grid,xs=[0.0,0.75,1.5])
    [angle((w[3]+1)*conj(w[2]+1)),real(q[1]),imag(q[1])]
end
v = [5.705989120640316;zeros(6)]
J = ForwardDiff.jacobian(observables,v)
ref = readdlm(joinpath(@__DIR__,"..","..","chapter_2_solver","ad_wall_jac_400.csv"),',')
FD = zeros(3,7)
for i in eachindex(v)
    d = zeros(7); d[i]=1e-4
    FD[:,i] = (observables(v+d)-observables(v-d))/(2e-4)
end
@printf("max Jacobian difference vs ELES/Zygote: %.17g\n",maximum(abs.(J-ref)))
@printf("max Jacobian difference vs centered finite differences: %.17g\n",maximum(abs.(J-FD)))
@test maximum(abs.(J-ref)) < 1e-13
@test maximum(abs.(J-FD)) < 1e-9
