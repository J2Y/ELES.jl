# Compare Julia W/F transfer against stored historical C/Python outputs.
# The CSVs came from the original kernel, profile and mesh code, and the five
# stored 800-layer reference/min/max cases, each evaluated at 400/800/1600
# layers. No Python or C runtime is needed by this comparison.
using Test, DelimitedFiles, Printf
include(joinpath(@__DIR__, "WallEkman.jl"))
using .WallEkman

base = joinpath(@__DIR__, "reference")
cases = readdlm(joinpath(base,"cases.csv"), ',', Any, '\n'; skipstart=1)
inputs = readdlm(joinpath(base,"inputs.csv"), ',', Any, '\n'; skipstart=1)
outputs = readdlm(joinpath(base,"outputs.csv"), ',', Any, '\n'; skipstart=1)
errors_k = Float64[]; errors_mesh = Float64[]
errors_solver = Float64[]; errors_forward = Float64[]; scales = Float64[]
surface_solver = Float64[]; surface_forward = Float64[]; interior = Float64[]
@testset "Julia W/F transfer against original C kernel" begin
    for c in eachrow(cases), level in (1,2,4)
        name=String(c[1]); A=Float64(c[2]); a=Float64.(c[3:8])
        rows = inputs[(inputs[:,1] .== name) .& (inputs[:,2] .== level),:]
        out = outputs[(outputs[:,1] .== name) .& (outputs[:,2] .== level),:]
        z=Float64.(rows[:,4]); k=Float64.(rows[:,5]); xs=Float64.(out[:,4])
        wref=complex.(Float64.(out[:,5]),Float64.(out[:,6]))
        qref=complex.(Float64.(out[:,7]),Float64.(out[:,8]))
        w,q=solve_profile(z,k,xs; historical=true)
        z2=mesh(level); k2=profile(z,A,a)
        w2,q2=forward(A,a;grid=z2,xs=xs,historical=true)
        length(z2)==length(z) || error("mesh size differs for $name at $level")
        push!(errors_mesh,maximum(abs.(z2-z)))
        push!(errors_k,maximum(abs.(k2-k)))
        push!(errors_solver,maximum(abs.(vcat(w-wref,q-qref))))
        push!(errors_forward,maximum(abs.(vcat(w2-wref,q2-qref))))
        push!(surface_solver,abs(q[1]-qref[1]))
        push!(surface_forward,abs(q2[1]-qref[1]))
        obs = findall(xs .<= 2.0)
        push!(interior,maximum(abs.(vcat(w[obs]-wref[obs],q[obs]-qref[obs]))))
        push!(scales,maximum(abs.(vcat(wref,qref))))
    end
    @printf("max mesh abs error: %.17g\n",maximum(errors_mesh))
    @printf("max viscosity abs error: %.17g\n",maximum(errors_k))
    @printf("max solver abs error (identical mesh/K): %.17g\n",maximum(errors_solver))
    @printf("max full forward abs error (native mesh): %.17g\n",maximum(errors_forward))
    @printf("max full forward error / profile norm: %.17g\n",maximum(errors_forward ./ scales))
    @printf("max surface flux abs error (same mesh/K): %.17g\n",maximum(surface_solver))
    @printf("max surface flux abs error (full forward): %.17g\n",maximum(surface_forward))
    @printf("max solver abs error for x <= 2: %.17g\n",maximum(interior))
    # Transferring the two-sided boundary condition via an initial-value state
    # amplifies roundoff near x=4; a relative error at the near-zero top wind is
    # therefore misleading. This absolute tolerance covers that cancellation.
    @test maximum(errors_mesh) < 2e-15
    @test maximum(errors_k) < 2e-14
    @test maximum(surface_solver) < 1e-15
    @test maximum(surface_forward) < 1e-15
    @test maximum(interior) < 1e-14
    @test maximum(errors_solver) < 3e-12
    @test maximum(errors_forward) < 5e-12
end
