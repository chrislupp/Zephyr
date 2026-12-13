---
sidebar_position: 7
---

import Tabs from "@theme/Tabs";
import TabItem from "@theme/TabItem";
import Figure from "@site/src/components/figures/Figure";
import { HalfWingFigure, WorkCountersFigure } from "@site/src/components/figures/SelectiveAnalysis";

# Selective Analysis

Two outputs and one derivative from a half-wing model, and nothing else
computed. The Rust version also prints the library's work counters, so you can
see what was skipped — and then repeats the request, to show the caching.

## Running it

<Tabs groupId="language" queryString>
<TabItem value="python" label="Python">

Start a fresh VLM discipline server, then run the script in a second terminal:

```bash
cargo run --release --features philote --example philote_vlm_server
```

```bash
python examples/selective_analysis.py
```

</TabItem>
<TabItem value="rust" label="Rust">

```bash
cargo run --release --example selective_analysis
```

Run it in release mode; the point of the example is work avoided, and a debug
build buries that in overhead.

</TabItem>
</Tabs>

## What it does

<Tabs groupId="language" queryString>
<TabItem value="python" label="Python">

```python title="examples/selective_analysis.py"
import argparse

import grpc
import numpy as np
import philote_mdo.general as pm

NX, NY = 4, 16


def wing_nodes():
    """A flat, unit-chord half wing of halfspan 5."""
    x = np.linspace(0.0, 1.0, NX + 1)
    y = np.linspace(0.0, 5.0, NY + 1)
    X, Y = np.meshgrid(x, y, indexing="ij")
    return np.stack([X, Y, np.zeros_like(X)], axis=-1).ravel()


def scalars(**values):
    return {name: np.array([float(value)]) for name, value in values.items()}


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--server", default="localhost:50051")
    args = parser.parse_args()

    vlm = pm.ExplicitClient(channel=grpc.insecure_channel(args.server))
    vlm.send_options(
        {
            "surface_names": "wing",
            "surface_nx": str(NX),
            "surface_ny": str(NY),
            "surface_y_duplicated": "true",
            # Solve the symmetric half of the mirrored system only.
            "analysis_mode": "half_wing",
            "analysis_outputs": "CL,CDi",
            "analysis_gradients": {"CL": ["alpha"]},
        }
    )
    vlm.run_setup()
    vlm.get_variable_definitions()
    vlm.get_partials_definitions()

    inputs = {
        "wing": wing_nodes(),
        **scalars(
            reference_area=10.0,
            reference_chord=1.0,
            reference_span=10.0,
            moment_ref_x=0.0,
            moment_ref_y=0.0,
            moment_ref_z=0.0,
            dynamic_pressure=1.0,
            mach=0.0,
            alpha=np.radians(5.0),
            beta=0.0,
            roll_rate=0.0,
            pitch_rate=0.0,
            yaw_rate=0.0,
        ),
    }
    out = vlm.run_compute(inputs)
    print(f"CL = {out['CL'].item():.10f}, CDi = {out['CDi'].item():.10f}")

    # The partials request reuses the factorization the values request built.
    d = vlm.run_compute_partials(inputs)
    print(f"dCL/dalpha = {d['CL', 'alpha'].item():.10f} per radian")


if __name__ == "__main__":
    main()
```

It prints:

```text
CL = 0.4286942289, CDi = 0.0059256066
dCL/dalpha = 4.8881913429 per radian
```

</TabItem>
<TabItem value="rust" label="Rust">

```rust title="examples/selective_analysis.rs"
use zephyr_vlm::analysis::{Analysis, AnalysisRequest, GradientRequest, Input, Output, SolverMode};
use zephyr_vlm::core::Vec3;
use zephyr_vlm::geometry::{MeshInput, SurfaceMesh};
use zephyr_vlm::solver::FlightCondition;

fn main() -> zephyr_vlm::Result<()> {
    let mut wing = SurfaceMesh::new("wing", 4, 16);
    wing.y_duplicated = true;
    for i in 0..=wing.nx {
        for j in 0..=wing.ny {
            wing.set_node(i, j, Vec3::new(i as f64 / 4.0, 5.0 * j as f64 / 16.0, 0.0))?;
        }
    }
    let mut input = MeshInput::default();
    input.surfaces.push(wing);
    input.reference.area = 10.0;
    input.reference.span = 10.0;
    let condition = FlightCondition {
        alpha: 5.0_f64.to_radians(),
        ..FlightCondition::default()
    };
    let request = AnalysisRequest {
        mode: SolverMode::HalfWing,
        outputs: vec![Output::Lift, Output::FarFieldInducedDrag],
        gradients: vec![GradientRequest {
            output: Output::Lift,
            input: Input::Alpha,
        }],
        ..AnalysisRequest::default()
    };
    let mut analysis = Analysis::from_mesh(&input);
    let result = analysis.evaluate(&condition, &request)?;
    println!(
        "CL = {:.10}, CDi = {:.10}",
        result.outputs[&Output::Lift],
        result.outputs[&Output::FarFieldInducedDrag]
    );
    println!("dCL/dalpha: {:?}", result.gradients[0].value);
    println!("Work: {:?}", result.work);
    println!(
        "Repeated request: {:?}",
        analysis.evaluate(&condition, &request)?.work
    );
    Ok(())
}
```

</TabItem>
</Tabs>

## What the request says

Nothing is computed unless it is asked for. The three `analysis_*` options are
the discipline's spelling of an `AnalysisRequest`:

- `analysis_outputs` (`outputs`) asks for near-field lift and Trefftz induced
  drag. No moments, no viscous drag, no span efficiency. These become the
  discipline's only outputs.
- `analysis_gradients` (`gradients`) asks for exactly one `(output, input)`
  pair, and it is the only partial the discipline declares. A gradient output
  is also declared as an output, since a partial needs one; in Rust, requesting
  a gradient does **not** request its scalar, because you may want only one of
  them.
- `analysis_mode: "half_wing"` (`mode: SolverMode::HalfWing`) solves only the
  stored semispan.

In Rust, `details` is left at its default, so no circulation vector,
induced-velocity matrix, or surface and strip load records are built, and
`result.outputs` is a map containing only what was asked for. An absent entry
means not computed; zero is reserved for a computed or analytically known zero.

## What gets skipped

The analysis plans dependencies before assembling anything. For this request:

- near-field lift needs local velocities and forces, so the force-velocity
  operator is built;
- Trefftz induced drag needs the strip-circulation interaction loop but no
  near-field forces of its own;
- no moment accumulation, because nothing requested a moment;
- one adjoint, shared by the single gradient request.

In Rust, `result.work` reports the actual counts — unknowns, kernel evaluations,
factorizations, primal and adjoint solves, Trefftz interactions, integration
panels, and operator bytes. It is for proving that a request avoids work, not
for estimating elapsed time. See the table in
[Tuning Performance](../guide/performance.md).

The second `evaluate` of an identical request prints a `Work` of zeros: the
scalar results and the adjoint are cached. The discipline keeps one analysis per
mesh in the same way, so its partials request reuses the solve its values
request made, and a sweep that changes only the flight condition reuses the
factorization.

<Figure number={1} caption={<>Work counters from <code>AnalysisResult::work</code> for the example's request and three variants on the same 4 × 16 mesh; bars are normalized within each row. Solving the full span doubles the unknowns, kernel evaluations and Trefftz interactions and quadruples operator storage. Requesting all twelve values with no gradient adds moment integration and removes the adjoint solve and the derivative passes. Repeating the request does no new work.</>}>
  <WorkCountersFigure />
</Figure>

## Half-wing mode

The mesh describes one half, mirrored about `y = 0`, and the reference area and
span are the **full aircraft** values — half-wing mode does not rescale them for
you. The reported `CL` is the whole wing's.

<Figure number={2} caption={<>Half-wing mode: only the stored half carries unknowns. The reflected half (dashed) acts through the folded influence matrix <i>A</i><sub>same</sub> + <i>A</i><sub>reflected</sub>.</>}>
  <HalfWingFigure />
</Figure>

The mode builds only half the panels and factors
$A_{\text{same}} + A_{\text{reflected}}$: reflected sources still influence the
stored half, as images, without a second set of unknowns.

It comes with restrictions. Sideslip, roll rate, and yaw rate must be zero;
deflected controls must be symmetric; and beta, roll-rate, yaw-rate, and
antisymmetric-control derivatives are rejected outright rather than silently
falling back to a full solve. The complete list is in
[Selective Analysis](../guide/selective-analysis.md).

## Variations

- **Full geometry**: drop `analysis_mode`, or set it to `"full"`
  (`SolverMode::Full`). The restrictions do not apply, and the two symmetry
  accelerations, `mirror_reuse` and `symmetric_factorization`, become available
  instead.
- **Geometry derivatives**: add the surface's name to a gradient list —
  `"analysis_gradients": {"CL": ["alpha"], "CDi": ["wing"]}` — or in Rust
  `GradientRequest { output: Output::FarFieldInducedDrag, input: Input::MeshNodes(0) }`.
  The result is one derivative per node coordinate, and the geometry variables
  share one reverse sweep.
- **More outputs**: `analysis_outputs` accepts `CL`, `CD`, `CY`, `Cl`, `Cm`,
  `Cn`, `CDi_near`, `CDv`, `CL_far`, `CY_far`, `CDi` and `e`. In Rust,
  `AnalysisRequest::all_outputs()` requests all twelve, with no gradients and no
  detail arrays.
- **Controls and hinge moments**: declare `controls` as on the ordinary path.
  Each becomes a `control_<name>` input that `analysis_gradients` can name, and
  `Ch_<name>` is its hinge-moment coefficient, an output like the others. In
  Rust these are `Input::Control` and `Output::HingeMoment`. In half-wing mode
  an antisymmetric control must stay at zero.
- **Trim on the half wing**: add a `trim` option, and the trim runs on this
  same selective analysis, on one semispan. The solved states join the
  outputs, and each requested partial is a total through the trim. In Rust
  that is `MeshTrimSolver::solve_selective`. See
  [Selective Analysis](../guide/selective-analysis.md#trim-on-the-selective-path).
- **Detail arrays**: add `"panel_outputs": True` for each surface's
  circulation, induced velocity, span loading and coefficients, which describe
  the whole lattice even in half-wing mode. In Rust, set
  `details.surface_loads = true` to get the complete load records, expanded to
  the full span the same way.
