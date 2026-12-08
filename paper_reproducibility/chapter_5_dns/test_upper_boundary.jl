#!/usr/bin/env julia
# Boundary-condition check at a saved viscosity profile; does not optimize.
using Test, LinearAlgebra
include(joinpath(@__DIR__,"dns_upper_boundary.jl"))
length(ARGS)==1 || error("Pass the original Ek10re08k_rev1.dat path")
case=load_case(ARGS[1])
values=saved_values(joinpath(@__DIR__,"fits","Ek10re08k_rev1.json"))[1]
theta=log.(values)
a=boundary_solve(case,theta,:wind); b=solution_for(case,theta)
@test maximum(abs.(wind_at(a,case.x).-field(b,case.x))) < 1e-13
@test maximum(abs.(flux_at(a,case.x).-flux(b,case.x))) < 1e-13
z=boundary_solve(case,theta,:flux)
@test abs(wind_at(z,[case.x[1]])[1]-case.W[1]) < 1e-12
@test abs(flux_at(z,[case.x[end]])[1]) < 1e-12
println("Dirichlet agreement, bottom wind and zero top flux all passed.")
