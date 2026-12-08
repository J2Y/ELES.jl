# ELES.jl: layered Ekman solver and paper reproducibility

This branch contains the Julia solver and the analysis, data processing and
figure notebooks for the accompanying boundary-layer study. The paper's model
and results are organized by manuscript chapter in
[`paper_reproducibility/`](paper_reproducibility/README.md).

- Chapter 2: solver implementation and numerical verification.
- Chapter 3: experimental setup and Figure 1.
- Chapter 4: wall-resolved W/F experiments and Figures 2–4.
- Chapter 5: DNS reconstructions and Figures 5–6.

The analysis code and Jupyter notebook cells are Julia. The Optim and NLopt
Julia packages supply optimizers; NLopt uses its native library. The original
study results and their historical implementation are preserved in Git history
and are distinguished from the independently validated Julia implementation.
See the reproducibility README for setup, execution, data provenance, and the
scope and numerical tolerances of the comparisons.

ELES.jl is distributed under the repository's MIT license. Third-party DNS data
retain the conditions specified by their original provider.
