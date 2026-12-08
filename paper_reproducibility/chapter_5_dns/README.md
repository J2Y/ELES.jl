# Chapter 5: DNS reconstructions

The Figure 5 and 6 notebooks read the saved ensemble and budget results.
Input DNS files and their converted CSVs are obtained separately and are not
checked into the repository. From the repository root:

```sh
julia --project=paper_reproducibility/shared paper_reproducibility/chapter_5_dns/fetch_dns.jl
julia --project=paper_reproducibility/shared paper_reproducibility/chapter_5_dns/dns_verify.jl paper_reproducibility/chapter_5_dns/data/source paper_reproducibility/chapter_5_dns/data
```

The first command downloads all six TUS profiles, checks their archived SHA-256
digests, and uses Julia to construct the model inputs. The second re-evaluates
the stored fits with ELES and reports the excluded-height stress errors; it does
not optimize them again. To run new fits or conditional samples, use
`dns_fit.jl` and `dns_ensemble.jl`; running either without enough arguments prints
its usage. New local optimizations and samples need not follow the historical
optimizer or random-number sequence.

`dns_budget.jl` recomputes Figure 6 budget percentiles from a DNS input CSV and
either the archived wind ensemble or a newly generated Julia ensemble; its
three arguments are the CSV, the ensemble `.npz` and an output `.npz` file.
For the saved wind ensemble, for example:

```sh
julia --project=paper_reproducibility/shared paper_reproducibility/chapter_5_dns/dns_budget.jl paper_reproducibility/chapter_5_dns/data/Ek10re08k_rev1.csv paper_reproducibility/chapter_5_dns/ensemble/fig6_wind/samples.npz /tmp/ekman_budget.npz
```

Reprocessing all 10,000 archived wind-conditioned profiles gave a maximum
flux-budget identity residual of `8.141e-19`; the largest absolute difference
from the archived Figure 6 arrays, including baseline arrays, was `5.929e-18`.
A separate check using 100 newly generated Julia wind samples gave a maximum
budget identity residual of `7.807e-19`.

In a small execution test, Julia accepted 100 wind-conditioned and 100
stress-conditioned DNS samples, each within its stated threshold. A repeat of
the same Julia seed reproduced the first two draws. This is a small test, not
a fresh 10,000-sample reproduction. The archived ensembles include DNS heights,
boundary values and derived quantities; check the source's applicable reuse
conditions before redistribution.

At every retained DNS height in Figure 5, the Julia ELES baseline and the
historical layered solver differed by at most `2.95e-16` in the complex wind
and `2.65e-18` in the complex flux in the tested environment. The six saved DNS
input conversions differed by at most `8.67e-19` in the numerical columns.
Re-evaluation of the 12 saved fits yielded excluded-height stress errors with
a maximum absolute difference of `3.91e-14` percentage points. The 12 newly
optimized Julia fits all reported convergence; their maximum difference from
the saved excluded-height scores was about `0.00037` percentage points. The
latter includes optimizer stopping and local-solution differences and is not
a machine-precision comparison of the same parameter vector.
