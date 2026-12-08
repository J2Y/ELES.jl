# Layered Ekman calculations: manuscript v09 reproducibility bundle

This directory contains the solver snapshot, study configuration, saved numerical
results and plotting scripts for the 10:49 manuscript v09. The source Word
file SHA-256 was `7dbaab95699d40fa83c3d7673a75970be033fefcc993ec77d20957a1e037d8fd`.
The figure and result files document the computations under the stated model assumptions. They
do not establish a unique physical solution or global optimum.

## Which solver produced which result?

- The W/F optimizations and 10,000-member W/F ensembles use the Python model in
  `physics_paper/extended/wall_physics/experiments/model.py` and its affine-layer,
  32-term C transfer kernel, `forward.c`. This production path does **not** call
  ELES.jl. The independent continuous-equation checks are in `solver_verify/`.
- The ELES.jl/Zygote calculation in `solver_verify/ad_wall.jl` computes the
  400-layer Jacobian and compares it with finite differences and the C forward
  results. `p1/ExactLayerdEkmannSolver/` preserves the Julia source, tests,
  `Project.toml`, and `Manifest.toml` from the project named in that command.
  Source `src/ELES.jl` SHA-256:
  `15fe2e7799ad332fa379cff2acda8601b0bd5c5c5bb0ce3bbf9ecaea3b240f54`.
  This snapshot predates the saved AD results, but the historical run did not
  record a source hash: exact byte identity at that earlier execution cannot
  be independently proven. This source differs from the earlier public ELES
  repository snapshot `59d9e91cbf86e1d9e40c1005de06febfddcfc3f1`, including its
  finite-order truncation and growth checks. Do not describe the two as identical.
- DNS analysis uses separate Python layered-solver and fitting scripts in
  `p1/code_v2/`, with cross-checks against Julia; see the source comments and
  `p1/results_v2/`. Its saved results are conditional on the six DNS profiles.

## Software and data

The figure-generation checks used macOS with Python 3.9.6, NumPy 1.26.3,
SciPy 1.12.0, Matplotlib 3.9.4, a C compiler and Times New Roman. These Python
package versions are listed in `requirements.txt`; a different platform, font
or numerical library can change layout and floating-point results. The Julia
version and dependencies for the included snapshot are recorded in its
`Manifest.toml`; see the Julia project's `Project.toml` for compatibility.

The six DNS source files are **not** included. Their URLs, authorship and SHA-256
hashes are recorded in `p1/data_v2/source_inventory_v2.json`; `fetch_dns.py`
retrieves each file, verifies its digest before saving, and creates the input
CSVs using the original parser. You can use a local directory of the same files
with `python3 fetch_dns.py --source-dir /path/to/files`. The data are provided
by their original authors and are not covered by the solver code license.
The stored DNS-conditioned ensembles contain the original case grids and
boundary values, and the budget arrays contain quantities derived from DNS.
Assess the source's applicable reuse terms before redistributing these or other
derived data. ELES's MIT license is included inside its directory; a project-wide
license for the additional scripts and results has not been assigned here.

## Reproduce the six manuscript figures from archived results

From this directory, with Python, the three required packages and a C compiler
installed, run:

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 fetch_dns.py
cc -O3 -shared -fPIC physics_paper/extended/wall_physics/experiments/forward.c -o physics_paper/extended/wall_physics/experiments/forward.so
python3 v07_revision/plot_walllaw_legend_bottom.py
python3 v07_revision/plot_ensemble_legend_below.py
python3 v08_revision/plot_fig3_no_inset.py
python3 v07_revision/legend_dns.py fig4 fig5
python3 physics_paper/extended/wall_physics/review_20261208/excluded_stress_score.py
```

These commands regenerate figures and the excluded-stress score from **saved**
fits, samples and pointwise quantiles; they do not rerun all experiments. They
replace files in the respective figure output directories. The scripts retain
historic names, which differ from manuscript figure numbering:

| v09 figure | Image file used in the manuscript |
| --- | --- |
| 1 | `v07_revision/figures/fig1_walllaw_legend_bottom.png` |
| 2 | `v07_revision/figures/fig1_wind.png` |
| 3 | `v08_revision/figures/fig2_veer.png` (no inset) |
| 4 | `v07_revision/figures/fig3_veer_response.png` |
| 5 | `v07_revision/figures/fig4_dns.png` |
| 6 | `v07_revision/figures/fig5_budget.png` |

PDF counterparts are also generated. The retained original samples and the
figure scripts are under `physics_paper/extended/` and `v07_revision/` /
`v08_revision/`. W/F configuration, full calculation commands, and physical
limitations are documented in `wall_physics/experiments/README.md` and
`wall_physics/ensemble/README.md`; the DNS ensemble scripts have their own
README files. The archived W/F metadata did not record the original random
seeds. A later test of one accepted sample per worker is consistent with a
candidate seed, but it is not a reproduction of every original sample; use the
stored samples when regenerating the figures. Recomputing the entire ensemble
or all optimizations is substantially more expensive and was not required for
the figure regeneration check.

## Julia automatic-differentiation check

Instantiate the preserved Julia project, then run (the last argument is the
reference amplitude and the first selects the 400-layer grid):

```sh
julia --project=p1/ExactLayerdEkmannSolver -e 'using Pkg; Pkg.instantiate()'
mkdir -p ad_output
WALL_AD_OUTDIR="$PWD/ad_output" OPENBLAS_NUM_THREADS=1 julia --project=p1/ExactLayerdEkmannSolver physics_paper/extended/wall_physics/solver_verify/ad_wall.jl 200 5.705989120640316
```

This writes the Jacobian and finite-difference checks to `ad_output/`; archived
reference files are in `solver_verify/`. Instantiation requires Julia package
access. `ad_output/` is ignored by Git.
