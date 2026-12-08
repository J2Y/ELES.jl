# Smooth-wall calibration and visual check

This is a check of the **prescribed scalar eddy-viscosity model**, not an
independent DNS validation. `walllaw.pdf` and `walllaw.png` compare a
1,600-layer, self-consistent Ekman reference solution with the viscous
asymptote, the selected log-law asymptote, and an equilibrium
constant-stress integration. The wall-parallel wind is projected onto the
calculated surface-stress direction. The second panel shows the prescribed
turbulent viscosity normalized by molecular viscosity and its near-wall and
log-layer limiting forms.

The directly prescribed eddy viscosity has

```text
nu_t / nu = kappa z+ [1 - exp(-z+/A+)]^2
```

in the equilibrium inner approximation. Setting `kappa = 0.4` and selecting
`B = 5.2` in the asymptotic log law determines `A+ = 17.406894230421` through

```text
U+(z+) = integral_0^z+ [1 + nu_t(s)/nu]^-1 ds
B_infinity = limit_(z+ -> infinity) [U+(z+) - ln(z+)/kappa].
```

The calibration code and infinite-limit integral are in
`../wall_review/calibrate_log_intercept.py`, with its output in
`../wall_review/calibrated_log_intercept.json`. The chosen target is a modeling
assumption rather than a measured property of these simulations. The familiar
van Driest constant 26 is commonly associated with damping a mixing length;
the parameterization here applies the squared damping factor directly to the
eddy viscosity, so its fitted constant should not be interpreted as a
correction to that mixing-length value. Matching one log-law intercept does not
verify the full buffer layer, roughness physics, or the DNS profile.

Reproduce the figure and `validation.json` from the repository root with:

```sh
OPENBLAS_NUM_THREADS=1 python3 physics_paper/extended/wall_physics/wall_review/calibrate_log_intercept.py
OPENBLAS_NUM_THREADS=1 python3 physics_paper/extended/wall_physics/walllaw/evaluate.py
```

The evaluation imports the C transfer solver from `../experiments/forward.so`;
rebuild that library if needed before running on a different machine. The
computed values include the pressure- and Coriolis-driven Ekman solution,
while the constant-stress curve explicitly neglects those variations. At
`z+=100000` the computed total stress differs from the surface value by
about 4.1%, illustrating that its log-law comparison is no longer exactly a
constant-stress inner-layer test.
