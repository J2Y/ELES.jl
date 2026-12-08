# Chapter 2: exact layered solver

The Julia package itself is in the repository's `src/`. This directory contains
the wall-profile automatic-differentiation check and its archived 400-layer
Jacobian. To run the check from the repository root:

```sh
OPENBLAS_NUM_THREADS=1 julia --project=paper_reproducibility/shared paper_reproducibility/chapter_2_solver/ad_wall.jl 200 5.705989120640316
```

Results are written to the ignored `chapter_2_solver/output/` directory; the
archived comparison file remains untouched. The extra numerical-transfer and
cross-implementation checks are in `chapter_3_setup/solver/`.

The package regression suite can be run from the repository root with
`julia --project=paper_reproducibility/shared -e 'using Pkg; Pkg.test("ELES")'`.
The accompanying fixed-step RK4 reference and local uncertainty helper support
regression tests; the latter is retained from the earlier methods verification
and is not an uncertainty estimate for the present physical study.

`convergence_orders_original.json` preserves the original Table 1 numerical
results. `summarize_original_convergence.jl` recomputes the orders from the
saved rows; it does not itself rerun the two-profile convergence study. The
independent Julia rerun below evaluates all 36 profile/degree/grid combinations.

Table 1's interpolation convergence experiment is regenerated with:

```sh
OPENBLAS_NUM_THREADS=1 julia --project=paper_reproducibility/shared paper_reproducibility/chapter_2_solver/convergence_orders.jl
```

It uses ELES with the original cubic and sinusoidal viscosity profiles, 64-layer
Taylor reference, orders 0–2, six meshes (8–256 layers), and the original
sampling grids (20,001 points for viscosity and 201 for velocity). The sine
reference uses the original 30th-degree local Taylor expansion; a 160th-order
layer solution is used throughout. The 36 archived comparison rows in
`convergence_archived.csv` are a direct transcription of the original
`convergence_orders.json`; the script checks K errors, minimum interpolated
viscosity, velocity errors and surface-flux errors with a relative tolerance
of 5e-5 and an absolute floor of 3e-13 to allow floating-point differences.
It writes the individual rows and the Table 1 convergence orders in `output/`.
