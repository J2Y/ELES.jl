# Julia W/F computation: validation record

`WallEkman.jl` implements the same dimensionless six-mode viscosity family,
32-term affine transfer, graded mesh and flux diagnostics as the historical
production kernel. It is written in Julia and uses the language's standard
library only. `test_wall_reference.jl` compares archived reference calculations
for five parameter vectors on 400, 800 and 1600 layers. With identical mesh
and nodal viscosity, the largest surface-flux absolute difference against C was
`1.13e-16`; the largest wind/flux absolute difference at heights `x <= 2`
was `2.24e-15`. Full Julia mesh and profile generation gave surface-flux
absolute differences up to `9.94e-16`. The historical-mode comparison at
the upper boundary reaches about `3.11e-12` because transferring from the
lower wall produces cancellation in that boundary value.

The Julia default imposes `W(4)=0` exactly and evaluates the upper flux as
`1/P12`, using the unit determinant of the exact flux-state transfer. An
independent 256-bit calculation for the reference and W-max profiles at all
three mesh sizes found maximum absolute errors `2.40e-14` for `x <= 2`,
`1.12e-13` over all sampled interior heights `x < 4`, and `2.29e-18` for
the upper flux. The corresponding historical C upper wind and flux errors
were as large as `4.00e-12` and `1.58e-12`, respectively. The improved upper
endpoint is therefore intentionally not bit-for-bit identical to C's
roundoff residual. `historical=true` provides the original evaluation order
when this distinction matters.

All 20,000 saved W/F vectors were replayed through the Julia implementation
using the original 800-layer reference amplitude. The maximum absolute
differences relative to the archived metrics were:

| Metric | W, 10,000 cases | F, 10,000 cases |
| --- | ---: | ---: |
| Surface-flux magnitude | 2.84e-15 | 3.56e-15 |
| Wind RMS | 7.24e-15 | 8.78e-15 |
| Veer change, degrees | 4.76e-13 | 4.55e-13 |
| Viscosity L² metric | 4.65e-16 | 2.50e-16 |
| Viscosity H¹ metric | 3.56e-15 | 2.17e-15 |
| Self-consistency residual | 2.49e-14 | 3.11e-14 |

These are comparisons to saved samples, not a recreation of the original
random proposals. Relative error for residuals constrained to zero is not a
useful accuracy measure. `test_replay_ensemble.jl` also prints the 95th and
99th percentiles for every one of the nine recorded metrics.

Finally, `test_julia_ad.jl` compares `ForwardDiff` of the Julia transfer with
the archived 400-layer ELES/Zygote Jacobian. The largest absolute difference
among all 21 entries is `1.62e-15`; the largest difference against centered
finite differences with step `1e-4` is `6.27e-11`. This is forward-mode AD
of the transfer code; it does not claim reverse-mode AD through its mutable
arrays. The independent ELES implementation retains its own reverse-mode AD.

Checks were run on macOS with Julia 1.12.6 and single-threaded OpenBLAS.
These are numerical checks for the stated profiles and meshes, not a general
bound for all admissible viscosity functions or platforms.
