# Reproducibility for the layered Ekman paper

This directory is organized by paper section and uses Julia for the solver,
the study workflows, DNS preparation, and figure notebooks.

| Directory | Contents |
| --- | --- |
| `chapter_2_solver` | Verification inputs for the differentiable layered solver in the repository's `src/`. |
| `chapter_3_setup` | Wall-resolved model, numerical-kernel tests, and Figure 1 notebook. |
| `chapter_4_wall` | W/F experiments, archived samples, verification, and Figures 2–4 notebooks. |
| `chapter_5_dns` | Julia DNS import, fits, saved ensembles, and Figures 5–6 notebooks. |
| `shared` | Julia reproducibility environment and plotting utilities. |

Use Julia 1.12 and instantiate the local environment once from the repository
root:

```sh
julia --project=paper_reproducibility/shared -e 'using Pkg; Pkg.instantiate()'
julia --project=paper_reproducibility/shared -e 'using IJulia; IJulia.installkernel("ELES Paper", "--project="*dirname(Base.active_project()))'
jupyter lab
```

Open the figure notebooks in the chapter directories and select the **ELES
Paper** Julia kernel. Reinstall that kernel if the repository is moved because
its registered project path is absolute.
Each notebook activates the shared environment and contains its editable
plotting function. Running it displays the figure and saves PNG and PDF files
under that chapter's ignored `figures/` directory. The first DNS figure needs the
TUS input profiles; the notebook downloads and hash-checks them if absent.
The six input profiles and their converted CSVs are not stored in the repository.

The Julia calculations and plots reproduce the portions of the saved study
results documented in the chapter directories. Table 1 is independently
recomputed in Julia. The Table 7 workflow can generate new Julia surrogate
samples and refits, while the original outcomes are also supplied for checking;
the old NumPy random sequence is not reproduced by the Julia generator.
The original computations used a distinct C/Python implementation; the
historical source is preserved at the immutable
[study snapshot](https://github.com/J2Y/ELES.jl/tree/39832c2703bf). Stored
W/F samples are not claimed to be regenerated from their original random
seeds, and plot rendering need not be pixel-identical across libraries.

The original TUS DNS source terms apply to its data. The archived DNS-based
ensembles contain heights, boundary values and derived results; assess the
applicable reuse conditions for these data before redistribution.
