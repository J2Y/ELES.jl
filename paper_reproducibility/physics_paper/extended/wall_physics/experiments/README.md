# Wall-resolved, self-consistent scalar-Ekman experiments

This directory holds new computations; previous manuscript results are not overwritten.

The synthetic family is

```
k(x) = epsilon + A x exp(-1.4 x) D(x;A)^2 exp(sum a_n sin(n pi x / 4)),
D = 1-exp(-x/xv),  xv = Aplus nu kappa/(A K_r).
```

Constants: `nu=1.5e-5 m2/s`, `K_r=5 m2/s`, `f=1e-4/s`, `G=10 m/s`, `kappa=0.4`, `epsilon=nu/K_r=3e-6`, `delta=sqrt(2 K_r/f)=316.23 m`, and `Aplus=17.406894230421`, column 0≤x≤4. This Aplus is calibrated for this direct eddy-viscosity damping form: integrating the constant-stress equilibrium wall equation gives asymptotic log-law intercept B=5.2. It is not a revision of the conventional value 26 used in a different van-Driest mixing-length formulation. The damping makes modeled turbulent viscosity O(x³) at the wall, with nonzero molecular viscosity. Constant-stress calibration and geostrophic speed are illustrative model assumptions, not evidence of DNS validation of this closure.

The boundary-value problem is `(kW_x)_x=2iW`, `W(0)=-1`, `W(4)=0`, with `q=kW_x`. Every candidate must satisfy `A = (kappa delta / K_r) sqrt((K_r G / delta) |q(0)|)`. Thus the specified log-layer coefficient and the friction velocity diagnosed from the same candidate's wall stress are consistent; the eddy-viscosity maximum and overall profile remain a prescribed model family. The `k` here is total eddy plus molecular viscosity, not the DNS nondimensionalization. Finite wall and variable geometric layers are required for the numerical solver.

`model.py` implements the family, a fast per-layer transfer kernel (`forward.c`), Gauss quadrature of the column and perturbation budgets, and a Brent root for the baseline amplitude. It requires `cc -O3 -shared -fPIC forward.c -o forward.so` before use, plus Python NumPy and SciPy. Mesh level 2 has 800 layers; level 4 has 1600. Layer solutions are evaluated as finite 32-term series, so forward results are numerical approximations of the layerwise exact solutions. Independent DOP853 verification is maintained by `../solver_verify/`.

`optimize.py` minimizes/maximizes surface flux (W) under four observed wind vectors, and the veer between x=0.75 and 1.5 at fixed two-component surface flux (F). The common constraints are self-consistent amplitude, zero viscosity integral change, integral of squared viscosity change <=0.1, integral of squared viscosity-gradient change <=0.5, and max k <=2.0 (implemented at sampled heights with 1e-5 safety margin). Bounds 1.5 and 2.5 are tested separately in `budget_sensitivity.json`. Positive viscosity and endpoint/near-wall structure follow by construction. Wind RMS is over complex wind residuals and normalized by G; the standard tolerance is 0.01. Tests examine the sensitivity to these particular, prescribed constraints, not a global set of physically admissible closures.

`results.json` and `results_1600.json` are local SLSQP optimizations from three nearby starts on the 800/1600-layer grids. `multistart.json` reports 16 more dispersed starts on the 800-layer grid. `sensitivity.json` varies the number, placement, and tolerance of W winds. `budget_sensitivity.json` varies H1 budget and upper bound, retaining the other standard assumptions. `precision_sensitivity.json` repeats different placements for tight tolerances; `precision_confirm.json` reruns the .001 cases on the 1600-layer grid with a .000995 numerical target, leaving a margin for continuous-profile verification. `top_boundary.json` uses the separate `forward_top.c` kernel (compile to `forward_top.so`) for the stress-free top condition `q(4)=0`. These are local optima, not rigorous bounds. The proposed profiles are idealized and the near-wall viscosity depends on the friction velocity diagnosed by the model, not an independent wall observation.

Example commands from the repository root (use stdout and intermediate output in /tmp to avoid cloud-backed output timeouts):

```
OPENBLAS_NUM_THREADS=1 python3 physics_paper/extended/wall_physics/experiments/optimize.py --level 4 --starts 3 --output /tmp/ekman_1600.json > /tmp/ekman_1600.log
OPENBLAS_NUM_THREADS=1 python3 physics_paper/extended/wall_physics/experiments/sensitivity.py --level 2 --starts 3 --output /tmp/ekman_sensitivity.json > /tmp/ekman_sensitivity.log
OPENBLAS_NUM_THREADS=1 python3 physics_paper/extended/wall_physics/experiments/budget_sensitivity.py --level 2 --starts 3 --output /tmp/ekman_budget.json > /tmp/ekman_budget.log
OPENBLAS_NUM_THREADS=1 python3 physics_paper/extended/wall_physics/experiments/precision_confirm.py --level 4 --starts 3 --output /tmp/ekman_precise.json > /tmp/ekman_precise.log
```
