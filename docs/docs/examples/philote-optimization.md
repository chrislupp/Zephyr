---
sidebar_position: 9
---

import Figure from "@site/src/components/figures/Figure";
import { PhilotePlanformFigure, PhiloteHistoryFigure } from "@site/src/components/figures/PhiloteOptimization";
import N2 from "@site/src/components/N2";

# Trimmed Sizing

A SciPy SLSQP optimizer sizing a wing and tail through the explicit Philote
gRPC discipline, with trim solved inside each aerodynamic evaluation.

This is the end-to-end demonstration of the MDO path: a Python optimizer, a
Rust server, analytical design gradients, and a trim solve the optimizer never
sees inside.

## Running it

Start a fresh server, then run the driver in a second terminal:

```bash
cargo run --release --features philote --example philote_vlm_server
```

```bash
pip install philote-mdo numpy scipy
python examples/trim_optimization.py
```

Sources: `examples/trim_optimization.py` (the driver) and
`examples/philote_vlm_server.rs` (the server). Start a **fresh** server: the
discipline's registry and trim settings are fixed after setup.

<Figure number={1} overlay caption={<>The problem as an N2 diagram. The steps of one evaluation run down the diagonal, and a circle marks data passing from the element in its row to the element in its column: hover over or tap one to list its variables. The dashed boundary is the VLM discipline in <code>philote_vlm_server</code>, where the trim solver and the VLM solve iterate on <code>alpha</code> and the elevator at every evaluation; everything outside it is <code>trim_optimization.py</code>, and SLSQP sees only the design variables and a trimmed objective.</>}>
  <N2 name="philote-optimization" alt="N2 diagram: SLSQP drives geometry, weight, the VLM discipline with its internal trim solver, and the objective." />
</Figure>

## The discipline it configures

```python
OPTIONS = {
    "num_surfaces": 2,
    "surface_names": "Wing,Tail",
    "surface_nx": f"{NX},{NX}",
    "surface_ny": f"{WING_NY},{TAIL_NY}",
    "surface_y_duplicated": "true,true",
    "controls": [
        {
            "surface": "Tail",
            "name": "elevator",
            "span_start": 0,
            "span_end": TAIL_NY,
            "hinge": 2.0,
        }
    ],
    "outputs": "CD,Fz,My",
    "fixed_inputs": ",".join(FIXED),
    "trim": {
        "variables": ["alpha", "control_elevator"],
        "balances": [
            {"quantity": "Fz", "scale": 1000.0},
            {"quantity": "My", "scale": 1000.0},
        ],
        "initial_guess": {"alpha": 0.04, "control_elevator": -0.06},
        "bounds": {"alpha": [-0.3, 0.3], "control_elevator": [-0.5, 0.5]},
        "absolute_tolerance": 1e-12,
        "relative_tolerance": 0.0,
    },
}
```

Three outputs — drag for the objective, and the two balanced loads so the script
can confirm the balance — plus the two trim states the `trim` option adds.
`fixed_inputs` names every input the optimizer never moves, so the discipline
neither declares nor computes those partials. Each evaluation is one
`run_compute` and one `run_compute_partials` with the same inputs, and the
second reuses the first's trimmed solve.

## The problem

Design variables: wing halfspan and tail chord. The objective is near-field
aerodynamic drag plus a simple analytical area cost standing in for profile drag.
Geometry bounds define the sizing range.

Every aerodynamic evaluation solves $F_z + F_{z,\text{external}} = 0$ and
$M_y = 0$ for angle of attack and elevator. Trim is solved inside the
discipline throughout the optimization, so the optimizer sees a trimmed
explicit function of the design variables.

Design-dependent weight, deformed mesh coordinates, and reference dimensions all
enter the analytical design gradient. There is no finite differencing anywhere in
the chain.

## What the script checks

The driver does not merely run — it verifies. It compares the analytical
objective and trim-state gradients against independent perturbed re-solves at
both the initial and the final design, and it requires optimization success,
objective improvement, and converged trim at every evaluation.

Results and the iteration history are written to JSON. A recorded run is
committed at `examples/trim_optimization_results.json`, including the gradient
checks and the solved operating states. That run converged in 7 iterations,
reducing the objective from 32.481917 to 27.833541 N, with maximum $F_z$ and
$M_y$ residuals of 6.82e-13 N and 2.35e-13 N·m.

<Figure number={2} caption="The recorded run's initial and optimized designs. The tail chord goes straight to its 0.3 m lower bound; the wing halfspan shrinks from 4 m to 3.30 m.">
  <PhilotePlanformFigure />
</Figure>

<Figure number={3} caption="The recorded run, iteration by iteration. Most of the improvement comes in the first step, when the tail chord reaches its bound; the remaining iterations settle the wing halfspan at 3.30 m.">
  <PhiloteHistoryFigure />
</Figure>

## What it is not

A sizing demonstration with prescribed deformation and a prescribed centre of
gravity, balancing the selected $F_z$ and $M_y$ components. It is not an
aircraft design study: there is no structural model, no weight build-up beyond
the analytical stand-in, no atmosphere, and no attempt at the remaining four
equilibrium equations.

## A smaller wire example

For the request and response shapes without an optimizer in the loop, start a
fresh server and run the Rust client, which configures a deformed wing–tail
trim, discovers which variables the discipline solved, requests functions and
analytical gradients, and changes an external load:

```bash
cargo run --features philote --example philote_vlm_server
# in another terminal
cargo run --features philote --example philote_trim_client
```

The Python equivalent is [Mesh Trim](./mesh-trim.md), whose script makes the
same requests with the Philote Python client.

## Without transport

The same trimmed mapping and the same derivatives are available natively,
without a gRPC stack or an async runtime, through `MeshTrimSolver` and
`MeshTrimSolution::compute_partials`:

```bash
cargo run --example mesh_trim
```

See [Mesh Trim](./mesh-trim.md), and
[MDO Integration](../guide/mdo-integration.md) for the discipline options,
control mixers, load conventions, and gradient semantics.
