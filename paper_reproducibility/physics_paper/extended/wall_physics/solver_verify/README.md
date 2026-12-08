# Near-wall solver and physical-experiment verification

The active results use the calibrated smooth-wall damping constant `Aplus=17.406894230421`, `nu=1.5e-5 m2/s`, `Kr=5 m2/s`, `G=10 m/s`, `f=1e-4 s^-1`, `kappa=0.4`, and main-experiment viscosity ceiling `kmax=2`. The calibration targets the chosen smooth-wall log-law intercept; the outer profile and scalar-viscosity closure remain idealized and have not been validated against a measured atmospheric boundary layer. `verification_manifest.json` records SHA-256 hashes of the actual input and result files. Older `Aplus=26` results are in `archive_Aplus26/` and are not the active experiment.

- `check.py` is a diagnostic forward-solver test with coefficient 2 and a prescribed friction velocity in its damping length; it is **not** a self-consistent physical baseline. `graded_layer.c` implements a variable-grid affine-layer transfer evaluator and checks its Taylor-series convergence radius. `verification.json` compares it to DOP853.
- `check_intercept.py` independently integrates the constant-stress smooth-wall law in a logarithmic coordinate and verifies the selected damping constant gives the prescribed asymptotic intercept `B=5.2`. This is a local wall-law calculation, not the full Ekman flow.
- `self_consistent.py` computes an independent DOP853 baseline with `u_star^2 = (Kr G / delta) |q(0)|`; under the active conditions it gives `u_star=0.2255209766 m/s` and `q0=0.3178227694+0.0495690915 i`.
- `check_experiment.py` independently integrates the continuous viscosity and compares it with the actual `../experiments/model.py` forward solver at 400/800/1600/3200 layers. `experiment_candidates.json` contains the final 1600-layer candidate parameters, and `experiment_check.json` contains the results. This refines fixed candidates; it does not re-optimize them.
- `comparison_metrics.py` evaluates the candidates against a continuous reference at the **same amplitude as the 1600-layer reference**. Because the amplitude was fitted to a discretized model, continuous self-consistency is approximate; the residual is reported. `precision_check.py` checks the six observation-height candidates at target 0.000995G and acceptance 0.001G.
- `independent_constraints.py` checks viscosity-integral, L2 and H1 budgets by adaptive QUADPACK and uses a dense search plus bounded optimization for the maximum viscosity.
- `ensemble_check.py` checks 10 selected members of each 10,000-member ensemble, including response extremes and random selections. These checks do not validate all 20,000 continuous profiles.
- `ad_wall.jl` computes a 3-by-7 ELES.jl/Zygote Jacobian for veer and the real and imaginary surface flux, with `A=5.705989120640316` at the 400-layer discrete self-consistent reference. The 3 outputs times 7 parameters are checked against central differences at three step sizes. `ad_wall_summary_400.json` reports these errors and compares ELES and C forward solutions at the same layer discretization.
- `project_ad.py` projects the ELES veer gradient onto the nullspace of both flux components, viscosity integral and self-consistency. The integral gradient uses the experiment's composite Gauss rule; an independent finite-difference direction check is included. The projected norm is local and depends on parameter coordinates and normalization; it is not a global extremum.

From the repository root:

```sh
cc -O3 -fPIC -shared physics_paper/extended/wall_physics/solver_verify/graded_layer.c -o physics_paper/extended/wall_physics/solver_verify/graded_layer.so
OPENBLAS_NUM_THREADS=1 python3 physics_paper/extended/wall_physics/solver_verify/check.py
OPENBLAS_NUM_THREADS=1 python3 physics_paper/extended/wall_physics/solver_verify/check_intercept.py
OPENBLAS_NUM_THREADS=1 python3 physics_paper/extended/wall_physics/solver_verify/self_consistent.py
OPENBLAS_NUM_THREADS=1 python3 physics_paper/extended/wall_physics/solver_verify/check_experiment.py --candidates physics_paper/extended/wall_physics/solver_verify/experiment_candidates.json
OPENBLAS_NUM_THREADS=1 python3 physics_paper/extended/wall_physics/solver_verify/comparison_metrics.py
OPENBLAS_NUM_THREADS=1 python3 physics_paper/extended/wall_physics/solver_verify/independent_constraints.py
OPENBLAS_NUM_THREADS=1 python3 physics_paper/extended/wall_physics/solver_verify/precision_check.py
OPENBLAS_NUM_THREADS=1 python3 physics_paper/extended/wall_physics/solver_verify/ensemble_check.py
WALL_AD_OUTDIR=/tmp/ekman_ad_check_17 OPENBLAS_NUM_THREADS=1 julia --compiled-modules=existing --project=p1/ExactLayerdEkmannSolver physics_paper/extended/wall_physics/solver_verify/ad_wall.jl 200 5.705989120640316
```

Copy `ad_wall_jac_400.csv` and `ad_wall_check_400.csv` from the temporary output to this directory before running `project_ad.py`; this avoids timeouts when writing incrementally to a cloud-synchronized directory. Compile `graded_layer.so` on the target machine; it is a local compiled artifact.
