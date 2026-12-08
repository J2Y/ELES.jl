# DNS upper-boundary sensitivity

`dns_upper_boundary.jl` fits the six-layer viscosity model for the three
boundary conditions in manuscript Table 9: prescribed wind at the reference
top, prescribed wind at the top of the DNS profile, and zero flux at the
reference top. Both upper-boundary sensitivity results are scored at the
original retained heights. Original DNS data are not redistributed here: first
obtain the source files using `fetch_dns.jl` and its documented data-source
conditions, then run from the repository root:

```sh
julia --project=paper_reproducibility/shared paper_reproducibility/chapter_5_dns/test_upper_boundary.jl paper_reproducibility/chapter_5_dns/data/source/Ek10re08k_rev1.dat
julia --project=paper_reproducibility/shared paper_reproducibility/chapter_5_dns/dns_upper_boundary.jl paper_reproducibility/chapter_5_dns/data/source --json paper_reproducibility/chapter_5_dns/table9_julia.json
julia --project=paper_reproducibility/shared paper_reproducibility/chapter_5_dns/check_table9_replay.jl paper_reproducibility/chapter_5_dns/data/source
```

An optional list of case names can follow the source directory. The `:flux`
option forms a linear combination of two ELES Dirichlet solutions to impose
zero top flux. The script reports each optimizer convergence flag and compares
new scores with original aggregate scores in `boundary_reference`. Those
historic sensitivity files do not contain fitted nodal viscosities, so this is
an optimizer-to-optimizer comparison, not a machine-precision replay.
Differences in solver stopping and local minima are possible.

The optional `--json` output records each new fit as it completes, including
its seven fitted nodal viscosities, objective, wind, stress and lower-endpoint
flux errors, convergence flag, and the corresponding historical scores. It
also records the input, reference-data, script and Julia environment hashes
and the main optimizer settings. An interrupted run can therefore leave a
valid but incomplete file: verify that all 18 fits are present and converged
before using the complete six-case comparison. Input DNS source files must be
obtained separately as described above.

`check_table9_replay.jl` verifies the source hashes and evaluates the 18 saved
nodal profiles without rerunning optimization. Its absolute tolerances are
1e-9 for the three percentage-valued errors and 1e-12 for the dimensionless
upper-flux magnitude. On the development machine all four maximum discrepancies
were zero; results on other platforms can differ within these tolerances.

The committed `table9_julia.json` records the 18 converged fits used for the
updated manuscript Table 9. `table9_rounding_check.json` compares each reported
wind and stress value with the earlier manuscript at its displayed precision.
Only the 18k full-profile-top wind and stress entries changed. Each result is
a local fit from the stated initializations, not a global-optimality guarantee.
`check_table9_replay.jl` validates the six input hashes and re-evaluates all
18 stored nodal profiles without optimization. In the tested environment,
all four saved metrics matched exactly upon replay.

```sh
julia --project=paper_reproducibility/shared paper_reproducibility/chapter_5_dns/check_table9_replay.jl paper_reproducibility/chapter_5_dns/data/source
```

Validation on six cases and all three conditions produced 18 converged Julia
fits. Relative to the saved historical aggregate scores, the largest stress
score difference was 1.7071 percentage points: for `Ek10re18k` with wind
prescribed at the full-profile top, the original stress error was 13.08655%
and the Julia optimization returned 11.37943%. Their held-out wind errors were
0.56311% and 0.60459% of G. A fresh rerun of the historical procedure produced
an approximately corresponding solution, with objective 0.0009434750802 when
re-evaluated in ELES; the different Julia solution had a lower objective,
0.0009407133060. NLopt SLSQP also retained the former solution when initialized
there and found the latter from both original generic initializations. This
shows sensitivity to local optimization; the historical coefficients used in
this forensic comparison were regenerated, not found in the archived output.
The new lower-objective solution changes the 18k lower-endpoint flux error
from 8.30653% (reference) to 7.83264% (full top), a change of 0.47389
percentage points, compared with 0.06294 points in the earlier Table 9
calculation. For the other 17 comparisons the largest stress-score discrepancy
was about 0.00020 percentage points. These are optimizer comparisons rather
than machine-precision same-parameter checks.
