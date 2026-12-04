# Solver comparison

Runs the same wing through seven vortex-lattice codes, timing function
evaluations and, where a code provides them, gradients. The results and their
discussion are in the documentation under *Verification & Validation*
(`docs/docs/verification/`); the figures there are drawn from `results/`.

| File | Code |
| --- | --- |
| `zephyr/` | Zephyr, a standalone release build against this checkout |
| `run_avl.py` | AVL 3.40b executable |
| `run_optvl.py` | OptVL |
| `run_oas.py` | OpenAeroStruct (VLM components only) |
| `julia/run_vortexlattice.jl` | VortexLattice.jl |
| `run_vspaero.py` | VSPAERO, with geometry from the OpenVSP script API |
| `run_dust.py` | DUST |

`config.json` defines the wing, the flight condition, the lattice ladder and
the timing protocol; `common.py` builds the wing and implements the protocol
for the Python adapters, and the Rust and Julia adapters repeat it.

## Requirements

- Rust (the pinned toolchain) for Zephyr.
- `pip install optvl openaerostruct openmdao numpy`.
- Julia 1.11; `julia --project=julia -e 'using Pkg; Pkg.instantiate()'`.
- AVL 3.40b, from <https://web.mit.edu/drela/Public/web/avl/>. Set
  `AVL_EXECUTABLE` if `avl` is not on the path.
- OpenVSP 3.54 (which ships VSPAERO 7.2.2). Set `OPENVSP_RESOURCES` to the
  directory holding `vsp` and `vspaero` if it is not
  `/Applications/OpenVSP.app/Contents/Resources`.
- DUST, built from <https://public.gitlab.polimi.it/DAER/dust> with CMake,
  gfortran, HDF5, CGNS and LAPACK. Set `DUST_BIN` to its `build/bin`.

## Running

```bash
JULIA=/path/to/julia ./run_all.sh
python3 export_docs_data.py   # rewrites docs/src/data/solver-comparison.ts
```

Run on an otherwise idle machine; the adapters run one after another and
limit every code to one thread. Each writes `results/<code>.json` with the
individual samples, the machine description and the configuration.
