# Julia W/F wall-resolved study

`WallStudy.jl` implements the W/F objective, admissibility conditions,
conditional-sample proposal, and nonlinear correction on top of
`WallEkman.jl`. The model equations and numerical parameters match the
[archived implementation](https://github.com/J2Y/ELES.jl/tree/39832c2703bf/paper_reproducibility/physics_paper/extended/wall_physics/experiments), with the following important
distinctions:

* The default new optimization uses NLopt.jl's SLSQP, with finite-difference
  derivatives of the Julia model and constraints. NLopt.jl depends on the
  native NLopt optimization library; the computational kernel is Julia and
  no Python or separately compiled project C code is required. The historical
  runs used SciPy SLSQP, so the implementations and iteration sequences are
  distinct. Convergence and feasibility are separately reported; searches are
  local and require multistart and independent checks. A separate experimental
  `optimize_local` routine uses Optim.jl's augmented Lagrangian and L-BFGS;
  its F convergence has not been established.
* The sampler uses Julia's seeded `MersenneTwister` and damped Newton
  correction instead of NumPy's RNG and SciPy `root`. It records its seed and
  draws a new conditional ensemble. The archived seed does not establish an
  identical Julia random sequence, and an ensemble is not a confidence interval.
* The user can evaluate archived vectors using Julia without generating new
  samples; re-running a local optimizer is a distinct numerical experiment.

With the Julia reproducibility environment instantiated, examples from the
repository root are:

```sh
OPENBLAS_NUM_THREADS=1 julia --project=paper_reproducibility/shared paper_reproducibility/chapter_4_wall/run_wall_study.jl sample W 100 20261207 /tmp/wall-julia 2
OPENBLAS_NUM_THREADS=1 julia --project=paper_reproducibility/shared paper_reproducibility/chapter_4_wall/run_wall_study.jl sample F 100 20261207 /tmp/wall-julia 2
OPENBLAS_NUM_THREADS=1 julia --project=paper_reproducibility/shared paper_reproducibility/chapter_4_wall/run_wall_study.jl optimize W min 2 /tmp/wall-julia
OPENBLAS_NUM_THREADS=1 julia --project=paper_reproducibility/shared paper_reproducibility/chapter_4_wall/run_wall_study.jl optimize F min 2 /tmp/wall-julia
OPENBLAS_NUM_THREADS=1 julia --project=paper_reproducibility/shared paper_reproducibility/chapter_4_wall/validation/check_wall_extrema.jl
OPENBLAS_NUM_THREADS=1 julia --project=paper_reproducibility/shared paper_reproducibility/chapter_4_wall/validation/check_wall_optimization.jl
OPENBLAS_NUM_THREADS=1 julia --project=paper_reproducibility/shared paper_reproducibility/chapter_4_wall/validation/check_wall_samples.jl
```

The final `2` is mesh level (800 layers; level 4 is 1600 layers). Saved
coefficient and diagnostic tables are CSV files, with TOML metadata containing
the model settings and seeds. `wall_extrema_reference.csv` is a transcription
of the eight optimized candidates and diagnostics in `results.json` and
`results_1600.json`. The validation uses their original reference amplitude to
compare the same inputs; it is not a fresh optimization.

For parallel sample generation, set `JULIA_NUM_THREADS` and pass a worker
count after the mesh level. For example, the following requests 16 workers:

```sh
OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=16 julia --project=paper_reproducibility/shared paper_reproducibility/chapter_4_wall/run_wall_study.jl sample W 10000 20261207 /tmp/wall-julia 2 16
```

Each worker uses a recorded seed. The Julia worker count and RNG differ from
the historical NumPy multiprocessing implementation, so an equal numerical
seed does not recreate its saved sample. The 10,000-case run itself has not
been rerun as part of this small-sample validation.
