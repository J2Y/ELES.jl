# Stress-conditioned DNS ensemble for Figure 6

`OPENBLAS_NUM_THREADS=1 python3 physics_paper/extended/fig6_stress_ensemble/run.py`
reproduces the ensemble, using the original six-layer, stress-informed fit in
`p1/results_v2/workflow_comparison_v2.json` and the retained DNS data in
`p1/data_v2/Ek10re08k_rev1.csv`. The retained-domain endpoint winds are imposed
on every solution, as in the original comparison.

For each proposal, perturb each of the seven baseline log-viscosity nodes with
an independent Gaussian standard deviation 0.25. Reject any node outside
`[1/8000, 0.05]`. Evaluate the layer solver at all 68 retained DNS heights and
accept only if `||Q_model - Q_DNS||_2 / ||Q_DNS||_2 <= 0.12`, where Q is the
complex two-component stress vector. All heights enter with equal weight;
the retained heights are nonuniform in physical space. Continue until 10,000
proposals have been accepted. The proposal distribution, bounds, and 12%
tolerance are design choices, not a model of observational uncertainty.

The original baseline uses DNS stresses and shear, and acceptance also uses
DNS stresses at all retained heights. Thus this sample is conditioned on the
stress profile, and its stress agreement is not independent predictive
validation. It is not a posterior distribution, and its pointwise percentile
bands are not confidence intervals or coverage statements. It does not have
the same conditioning as the separate wind-only ensemble. The test-wind
diagnostic uses interior indices congruent to 3 modulo 4; the endpoint winds
are prescribed from DNS.

`samples.npz` contains `values` (10000 by 7), `wind` and `stress` (10000 by 68,
complex), `x` and `z` (68 each), `edges` and `baseline` (7 each), and arrays
`stress_error`, `wind_test_rms`, and `wind_train_rms` (10000 each). Wind is
`U/G + i V/G`; stress is `Qx/G^2 + i Qy/G^2`; `x=y/h` and
`z=y/delta_tau`. `summary.json` records the seed, proposal count, metrics,
and independent segmented DOP853 flux-state ODE comparisons of five accepted
solutions spanning the stress-error range. The DOP853 checks enforce the same
endpoint winds and layerwise linear viscosity, but do not use the local-series
solver's recurrence or matching system.
