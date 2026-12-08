# Chapter 3: model and setup

Open `01_wall_scaling.ipynb` with the ELES Paper Julia kernel to reproduce
Figure 1. The plot's full editable Julia code is in the notebook and the wall
transfer implementation is in `solver/WallEkman.jl`.

`solver/JULIA_VALIDATION.md` describes comparisons of the Julia model with
archived results and the 256-bit endpoint check. For example, from the
repository root, the following replay checks all 20,000 saved W/F coefficients:

```sh
OPENBLAS_NUM_THREADS=1 julia --project=paper_reproducibility/shared paper_reproducibility/chapter_3_setup/solver/test_replay_ensemble.jl
```

Replay evaluates archived coefficients; it does not regenerate the original
random proposals.
