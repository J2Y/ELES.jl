# Chapter 4: wall-model experiments

The three notebooks reproduce Figures 2–4 from the archived conditional W/F
ensembles and local extrema. `WallStudy.jl`, `WallSLSQP.jl` and
`run_wall_study.jl` implement new Julia evaluations, sampling and optimization.
See `WALL_STUDY.md` for commands, constraints, seeds, and comparisons.
The upper zero-flux condition and its checks are described in
[`ZERO_FLUX_STUDY.md`](ZERO_FLUX_STUDY.md).

The Julia sampling uses a Julia random-number generator and generates a new
sample: a repeated Julia seed does not reproduce the original NumPy sequence.
The optimization algorithm is local; matching a reported extremum from a new
start does not establish a global optimum.
