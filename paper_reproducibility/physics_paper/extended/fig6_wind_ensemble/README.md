# Figure 6: wind-conditioned DNS ensemble

This directory contains the 10,000 accepted six-layer viscosity profiles used
for the wind-inferred comparison with the `Ek10re08k_rev1` DNS. The lower
endpoint of the retained domain is above the wall: the computed flux there is
not surface stress.

## Reproduction

Run from the repository root with Python 3, NumPy, SciPy and Matplotlib
installed. Matplotlib is imported by the existing solver module even though
this script does not create figures. Set BLAS and OpenMP threads to one to
avoid multiplying threads across workers:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 \
  physics_paper/extended/fig6_wind_ensemble/run.py \
  "$PWD" "$PWD/physics_paper/extended/fig6_wind_ensemble"
```

The script reads `p1/data_v2/Ek10re08k_rev1.csv`, the six-layer degree-one
baseline from `p1/results_v2/reynolds_sweep_v2.json`, and
`p1/code_v2/dns_examples_v2.py`. It overwrites `samples.npz`,
`percentiles.npz`, and `metadata.json` in the supplied output directory. To
retain the supplied outputs for comparison, pass a different existing or new
directory as the final argument.

The supplied output was generated on Python with NumPy 1.21 and SciPy 1.8.
Small floating-point differences can arise with different numerical-library
versions; the seed and ordered proposal stream are fixed.

## Sampling and interpretation

There is **one random seed**, `20261204`, not 16 parallel seeds. A single
NumPy random generator makes batches of 10,000 seven-node proposals in a
fixed order. Eight worker processes evaluate those proposals; ordered
collection preserves the proposal sequence. Each node is independently
perturbed around the stored baseline by a normal increment of standard
deviation 0.25 in log viscosity. The first 10,000 proposals satisfying both
conditions are retained:

1. Every node satisfies `1/8000 <= K/(Gh) <= 0.05`.
2. Complex wind RMS over the 33 training heights is at most `0.015 G`.

The two retained-domain endpoint winds are fixed to their DNS values. The 16
test heights are held out from the wind threshold. DNS stress is used only
after acceptance as a diagnostic and is not a selection criterion. The supplied
run consumed 107,430 proposals to obtain 10,000 accepted profiles.

The 5th–95th percentile bands are pointwise summaries of this particular
proposal distribution conditional on the chosen bounds and wind tolerance.
They are not posterior credible intervals, confidence intervals, or evidence
of statistical coverage. The acceptance rule is a design choice, not an
assumed model for DNS measurement error.

## Files and verification

`samples.npz` contains the accepted node values (`values`, shape 10000 by 7),
complex predicted winds (`wind`, 10000 by 68) and fluxes (`stress`, 10000 by
68), coordinates (`x`, `z`), node coordinates (`edges`), baseline nodes
(`baseline`), and per-case training, test and stress-error diagnostics.
`percentiles.npz` contains pointwise 5th, 50th and 95th percentiles for both
wind and stress components, plus node percentiles. `metadata.json` records
the seed, settings, selected indices, summary errors and individual numerical
checks.

All accepted profiles were checked against the bounds and wind threshold.
Their largest layer-matching residual was `2.83e-16`. In addition, 50
profiles selected across the tails and center of the wind errors, stress
error, and node-value distributions were compared to an independent,
segmented DOP853 flux-state integration. The largest absolute differences
were `2.81e-11` for complex wind and `4.88e-13` for complex flux.
