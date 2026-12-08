# Wall model with zero upper flux

`WallZeroFlux.jl` implements q(L)=0 using the same graded mesh, viscosity
family, and transfer recurrence as the reference wall experiment. To reproduce
the saved baseline and four extrema, and optionally perform four new local
searches initialized at the saved extrema:

```sh
julia --project=paper_reproducibility/shared paper_reproducibility/chapter_4_wall/validation/check_zero_flux.jl
julia --project=paper_reproducibility/shared paper_reproducibility/chapter_4_wall/validation/check_zero_flux.jl --search
```

The searches use the Julia model and the NLopt native SLSQP library. Starting
at archived optima checks their local stability; it is not an independent
multi-start search and does not establish global optimality.
