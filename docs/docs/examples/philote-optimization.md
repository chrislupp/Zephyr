---
sidebar_position: 9
---

import Figure from "@site/src/components/figures/Figure";
import { PhilotePlanformFigure, PhiloteHistoryFigure } from "@site/src/components/figures/PhiloteOptimization";
import N2 from "@site/src/components/N2";

# Trimmed Sizing

SciPy's SLSQP optimizer varies wing semispan and tail chord. At each design,
Zephyr solves for the angle of attack and elevator deflection that balance
vertical force and pitching moment.

The Python driver receives trimmed outputs and analytical derivatives from the
Rust server through Philote. SLSQP operates on the two sizing variables alone.

## Running it

Start a fresh server, then run the driver in a second terminal:

```bash
cargo run --release --features philote --example philote_vlm_server
```

```bash
pip install philote-mdo numpy scipy
python examples/trim_optimization.py
```

The driver is `examples/trim_optimization.py` and the server is
`examples/philote_vlm_server.rs`. Restart the server between configurations
because setup fixes the variable registry and trim settings.

<Figure number={1} overlay caption={<>Trimmed sizing model. SLSQP sets the wing halfspan and tail chord; the geometry and weight models feed the VLM discipline, inside which a Newton solver drives <i>F</i><sub>z</sub> + <i>F</i><sub>z,ext</sub> and <i>M</i><sub>y</sub> to zero over <i>α</i> and <i>δ</i><sub>e</sub> at every evaluation. Everything outside that group runs in <code>trim_optimization.py</code>. Only the trimmed <i>C</i><sub>D</sub> returns to the optimizer, and its partials include the trim response.</>}>
  <N2 name="philote-optimization" alt="N2 diagram: SLSQP drives geometry and weight, which feed the VLM discipline with its internal trim solver; the trimmed drag returns to SLSQP." />
</Figure>

## VLM and trim settings {#the-discipline-it-configures}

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

The driver requests drag for the objective and both loads to check
equilibrium. The `trim` option adds the two solved states to the outputs.
`fixed_inputs` excludes constant inputs from derivative calculations.

Each evaluation calls `run_compute` and `run_compute_partials` with identical
inputs. The second call reuses the trimmed solution from the first.

## The problem

SLSQP minimizes near-field drag plus an area-dependent penalty representing
profile drag. Bounds on wing semispan and tail chord define the feasible
design range.

Every aerodynamic evaluation solves $F_z + F_{z,\text{external}} = 0$ and
$M_y = 0$ for angle of attack and elevator. Trim is solved inside the
discipline throughout the optimization, so the optimizer sees a trimmed
explicit function of the design variables.

Design-dependent weight, deformed mesh coordinates, and reference dimensions all
enter the analytical design gradient. There is no finite differencing anywhere in
the chain.

## What the script checks

At the initial and final designs, the driver checks the objective and
trim-state gradients against independent solutions at perturbed designs. It
also checks that SLSQP converged, the objective decreased and every trim solve
converged.

Results and the iteration history are written to JSON. A recorded run is
committed at `examples/trim_optimization_results.json`, including the gradient
checks and the solved operating states. That run converged in 7 iterations,
reducing the objective from 32.481917 to 27.833541 N, with maximum $F_z$ and
$M_y$ residuals of 6.82e-13 N and 2.35e-13 N·m.

<Figure number={2} caption={<>Initial and optimized planforms. The tail chord goes to its 0.3 m lower bound; the wing halfspan falls from 4 m to 3.30 m.</>}>
  <PhilotePlanformFigure />
</Figure>

<Figure number={3} caption={<>Objective and design variables at each SLSQP iteration. Most of the reduction comes in the first iteration, when the tail chord reaches its bound; the remaining iterations settle the halfspan at 3.30 m.</>}>
  <PhiloteHistoryFigure />
</Figure>

## Model assumptions {#what-it-is-not}

The model prescribes deformation and centre of gravity, estimates weight
analytically and enforces only the $F_z$ and $M_y$ balances. It omits
structural and atmospheric models.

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
