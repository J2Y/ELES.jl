# Figure 7 wind-conditioned budget ensemble

This directory diagnoses the exact same 10,000 wind-conditioned members used
in Figure 6; it draws no new samples and performs no new optimization. The
inputs are `fig6_wind_ensemble/samples.npz`, its `metadata.json`, the DNS CSV,
the existing six-layer solver and `flux_budget/summary.json`. The member
selection, accepted parameter ranges and independent DOP853 checks are
documented in `fig6_wind_ensemble/README.md`. The bottom domain point `a` is
above the wall, so the lower-height flux difference is not a surface stress.

To regenerate, run from the repository root with Python 3, NumPy, SciPy, and
Matplotlib in a mutually compatible environment:

```sh
python3 physics_paper/extended/fig7_ensemble/run.py
```

The code overwrites its NPZ and JSON results. The script reads the six-profile input after it has been downloaded and converted by `fetch_dns.py`.

For `x=y/h`, dimensionless `W=(U+iV)/G-1`, dimensionless `Q=(Qx+iQy)/G²`
and `c=0.1i`, the decomposition is

```
Delta Q(x) = Delta Q(a) + c integral_a^x (Wm-Wd) ds - Rd(x) + Rm(x)
Rj(x) = Qj(x) - Qj(a) - c integral_a^x Wj ds
```

The model and DNS winds are integrated separately, interpolating real and
imaginary components independently with PCHIP on the measured, nonuniform
heights. PCHIP is nonlinear, so interpolating the difference directly would
not reproduce this convention. `Rm` is the discrete PCHIP quadrature residual,
whereas the continuous model equation has zero residual; `Rd` is the balance
residual of the retained DNS profiles and the chosen quadrature. No flux units
are multiplied by 1000 in these files.

`percentiles.npz` contains `x`, `z=y/delta_tau`, `quantiles=[5,50,95]`, the
complex arrays `dns_term=-Rd` and `baseline_error`, `baseline_offset`,
`baseline_wind`, `baseline_model_residual` (all length 68), plus the component
percentiles `error_real`, `error_imag`, `offset_real`, `offset_imag`,
`wind_real`, `wind_imag`, `model_residual_real`, `model_residual_imag` (each
3 by 68). `derived_samples.npz` holds the full complex arrays `error`,
`offset`, `wind`, `model_residual` (each 10000 by 68), and the fixed
`dns_term`. All percentile bands are pointwise descriptions conditional on the
specific perturbation and acceptance rule, not confidence, posterior, or
simultaneous uncertainty intervals. Percentiles of the different budget
terms must never be added: a percentile of a sum is not the sum of percentiles.

`summary.json` reports the weighted vertical RMS error and signed projections
using trapezoidal weights in x, consistent with `flux_budget/run.py`. A
projection is a signed inner product with the complete error divided by its
squared norm, so it can be negative or exceed one. The four projections sum
to one member by member; their separate percentiles need not. The centered
error subtracts a best-fit complex constant chosen a posteriori for each
member; it diagnoses an offset and is not a new model prediction or correction.
The code checks the wind constraint and bounds for all members, matching of
vectorized integration against individual members, identity and projection
residuals, and agreement with the old baseline diagnostic. Independent
forward-solution checks are recorded in the source ensemble metadata.
