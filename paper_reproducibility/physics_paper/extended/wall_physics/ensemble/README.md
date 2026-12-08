# Smooth-wall constrained ensembles

The W and F samples use the exact same damped, positive six-mode family,
800-layer forward mesh, Gauss quadrature and reference as
[`../experiments/model.py`](../experiments/model.py). The wall value is
`nu/K_r = 3e-6`, and the near-wall coefficient and damping length are coupled
self-consistently to the surface stress. The damping parameter is
`A+ = 17.406894230421`, calibrated for this specific eddy-viscosity formula to
the constant-stress smooth-wall log-law intercept `B = 5.2`; it is not a claim
that the conventional mixing-length value 26 is incorrect. This is a single illustrative,
smooth-wall scalar-viscosity model, not a calibrated rough-surface ABL model.

`sample_W.npz` and `sample_F.npz` contain 10,000 retained parameter vectors
each and their metrics; the corresponding JSONs record accepted counts,
proposal counts, rejection categories and percentiles. The archived JSONs do
not record the seeds used in the original runs, so exact regeneration of those
coefficient samples from the metadata alone is not established. A subsequent
check of the first accepted vector from each of the 16 workers is consistent
with base seed `20261207` in both ensembles (see
`../review_20261208/seed_reconstruction_check.json`); that check does not
reproduce all 10,000 cases. The current sampler records the base and per-worker seeds in newly generated JSONs; its
default base seed is `20261207`. The saved coefficients can be re-evaluated
directly. `profiles_W.npz` and
`profiles_F.npz` contain exact pointwise sample percentiles at 500 output
heights. Independent continuous-coefficient DOP853 checks of ten selected
samples in each family are reported in
[`../solver_verify/ensemble_independent_check.json`](../solver_verify/ensemble_independent_check.json).

Proposals are uniform in a radius-0.3 ball in the nullspace of the linearized
constraints at the reference. A nonlinear correction enforces the integrated
viscosity and the friction-velocity consistency for W, or the integrated
viscosity and both components of the reference surface flux for F; F therefore
also has the reference friction velocity. Samples must satisfy the L2 and H1
budgets, the 1601-point upper-bound check `k <= 2.0 - 1e-5`, and, for W, the
four-height RMS-wind constraint `<=0.0098 G`. The samples are conditional on
this proposal and rejection scheme and are **not** atmospheric probabilities,
uniform distributions over the admissible set, confidence intervals, or
certified global bounds. See the W JSON for rejection counts and the maximum
sampled wind error; they apply to this sample, not the entire admissible family.

The figures are generated at 6.62-inch width with Times New Roman and 9–10 pt
labels. Figure 2 includes a logarithmic near-wall inset and a histogram of the
designed sample. In Figure 3, direction differences at `x < 1e-4` are omitted,
where speed approaches zero; the speed and flux difference axes are multiplied
by `1e3`. The 800-layer ensembles and 1600-layer optimized candidates are
different numerical approximations and are labeled as such in the manuscript.

To reproduce from the repository root after compiling the platform-specific
`../experiments/forward.c` as `../experiments/forward.so`:

```sh
OPENBLAS_NUM_THREADS=1 python3 physics_paper/extended/wall_physics/ensemble/run.py --mode W --count 10000 --workers 16 --level 2 --radius .3 --kmax 2.0 --output sample_W
OPENBLAS_NUM_THREADS=1 python3 physics_paper/extended/wall_physics/ensemble/run.py --mode F --count 10000 --workers 16 --level 2 --radius .3 --kmax 2.0 --output sample_F
OPENBLAS_NUM_THREADS=1 python3 physics_paper/extended/wall_physics/ensemble/profiles.py --mode W --workers 16 --level 2
OPENBLAS_NUM_THREADS=1 python3 physics_paper/extended/wall_physics/ensemble/profiles.py --mode F --workers 16 --level 2
OPENBLAS_NUM_THREADS=1 python3 physics_paper/extended/wall_physics/ensemble/plot.py
```

The PNGs are previews; the PDFs are intended for the LaTeX article. The plot
script stages PDF writes in the platform's temporary directory to avoid
network-backed file timeouts, then copies the final figures into this directory.

The original model and generator code used for the calibrated `kmax=2.0` sample
are preserved in [`snapshot_A17_cap2`](snapshot_A17_cap2/), with SHA256 hashes
in its `snapshot_sha256.json`; the corresponding `kmax=1.5` sensitivity run is
kept separately in `cap15_sensitivity/`. The active sampler has since been
updated to record seed metadata; the frozen snapshot remains unchanged.
