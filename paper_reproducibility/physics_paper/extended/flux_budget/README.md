# DNS momentum-flux residual budget

Run from the repository root:

```sh
OPENBLAS_NUM_THREADS=1 python3 physics_paper/extended/flux_budget/run.py
```

The script requires NumPy, SciPy and Matplotlib. It reads the original six
processed DNS CSV files and existing six-layer wind-only coefficient fits,
and writes `summary.json`, `summary.csv`, and component-profile and signed
projection figures in PDF and PNG. The main manuscript includes
`manuscript_snippet.tex` as a subsection in its DNS analysis.

For x=y/h, W=U/G−1+iV/G and Q=(Qx+iQy)/G², the layer solver uses
Q′=0.1i W. With delta meaning model minus DNS and a denoting the lowest
retained height, the implemented exact residual identity is

    delta Q(x) = delta Q(a) + 0.1i integral_a^x delta W ds - R_DNS(x) + R_model(x)
    R_j(x) = Q_j(x) - Q_j(a) - 0.1i integral_a^x W_j ds.

The continuous model obeys R_model=0. Its nonzero value here measures numerical
quadrature error, retained explicitly. Both integrals use separate real and
imaginary PCHIP antiderivatives, and the script reports the cumulative
residuals from trapezoidal quadrature too. The DNS residual is a combined
balance and numerical diagnostic: finite sampling, rounding, interpolation
and quadrature may affect it. It must not be attributed to one physical cause.
The layered solutions at DNS heights are verified by an independent DOP853
flux-state shooting solver, integrated across each layer.

Equal-point norms weight each sampled height equally; the vertical norms use
trapezoidal cell weights on x and approximate an integral over height. Since
x=y/h and y/delta_tau differ by a casewise constant factor, normalized error
ratios and signed projections are unchanged when vertical integration is in
y/delta_tau instead. The signed projection of each complex term onto the
complex full error is `Re <term,error> / ||error||²`; these projections add
to one, but can be negative or greater than one when terms cancel. They are
not fractions of variance or independent causal contributions.

The complex constant that minimizes the error norm is the weighted mean of
model-minus-DNS flux, computed separately for the equal-point and vertical
weights. Subtracting it is an a posteriori diagnostic using the full DNS
profile; the corrected curve is not a new model solution, not an independent
forecast and not a demonstrated feasible boundary adjustment. The model is
conditioned on DNS winds at both ends of the retained interval. The first
retained height lies above the wall, so its flux is not surface stress.
