# Historical forward reference cases

These numeric fixtures were produced on macOS using the archived Python 3.9.6
profile/mesh code and original 32-term affine-layer C transfer kernel. The
kernel was compiled locally with `cc -O3 -shared -fPIC`. Five parameter
vectors from `multistart.json` (the reference plus W/F local minimum and
maximum) were evaluated on each of the 400-, 800-, and 1600-layer meshes at
12 heights. `cases.csv` stores the parameters, `inputs.csv` the original grids
and nodal viscosity, and `outputs.csv` the historical complex wind and flux.
No Python or compiled C library is needed to read these fixtures or run
`test_wall_reference.jl`.

For provenance, the source-file SHA-256 values are:

- `model.py`: `edbe105de22e318c3c7dc475fbe084b4beed030516d2f8967ac61ac3600ace44`
- `forward.c`: `e0a35ecc300553a0cd67a5492184e5e7c8078ae78eb8b1054f85f2f85dc39b86`
- `multistart.json`: `d6d38fee189ca9e8fe3d5f0c55d15b4951b6e3bf41ec8734d87f0b48c29a0d3f`

The Julia implementation enforces the upper boundary exactly by default. For
an apples-to-apples comparison with C's finite-precision forward-shooting
artifact at the upper boundary, the test uses `historical=true`.
