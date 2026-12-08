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
