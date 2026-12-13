---
sidebar_position: 5
---

import Tabs from "@theme/Tabs";
import TabItem from "@theme/TabItem";
import Figure from "@site/src/components/figures/Figure";
import { ControlMeshFigure, ControlLoadingFigure, ControlAdjointFigure } from "@site/src/components/figures/ControlSurfaces";

# Control Surfaces

A flap on an externally deformed mesh, with the control derivative, the flap's
hinge moment, and the derivative of the wing's vertical force with respect to
every mesh node. This is
the coupled-simulation shape of the problem: a mesh comes in from somewhere
else, a command is applied as a boundary condition, and derivatives come back
for a functional of the loads.

## Running it

<Tabs groupId="language" queryString>
<TabItem value="python" label="Python">

Start a fresh VLM discipline server, then run the script in a second terminal:

```bash
cargo run --release --features philote --example philote_vlm_server
```

```bash
python examples/control_surfaces.py
```

</TabItem>
<TabItem value="rust" label="Rust">

```bash
cargo run --example control_surfaces
```

</TabItem>
</Tabs>

## What it does

<Tabs groupId="language" queryString>
<TabItem value="python" label="Python">

```python title="examples/control_surfaces.py"
import argparse

import grpc
import numpy as np
import philote_mdo.general as pm

NX, NY = 4, 6


def wing_nodes():
    """A half wing carrying a representative bending and twist deformation."""
    x = np.linspace(0.0, 1.0, NX + 1)[:, None]
    eta = np.linspace(0.0, 1.0, NY + 1)[None, :]
    z = 0.1 * eta**2 + 0.03 * eta * x
    return np.stack([x + 0 * eta, 3.0 * eta + 0 * x, z], axis=-1).ravel()


def scalars(**values):
    return {name: np.array([float(value)]) for name, value in values.items()}


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--server", default="localhost:50051")
    args = parser.parse_args()

    vlm = pm.ExplicitClient(channel=grpc.insecure_channel(args.server))
    vlm.send_options(
        {
            "surface_names": "Wing",
            "surface_nx": str(NX),
            "surface_ny": str(NY),
            "surface_y_duplicated": "true",
            # Two coefficients, the dimensional vertical force and the flap's
            # hinge-moment coefficient.
            "outputs": "CL,CD,Fz,Ch_flap",
            # Strips 1 to 5, hinged three chordwise panels back: the aft quarter.
            "controls": [
                {
                    "surface": "Wing",
                    "name": "flap",
                    "span_start": 1,
                    "span_end": 6,
                    "hinge": 3.0,
                }
            ],
        }
    )
    vlm.run_setup()
    vlm.get_variable_definitions()
    vlm.get_partials_definitions()

    inputs = {
        "Wing": wing_nodes(),
        **scalars(
            reference_area=6.0,
            reference_chord=1.0,
            reference_span=6.0,
            moment_ref_x=0.0,
            moment_ref_y=0.0,
            moment_ref_z=0.0,
            dynamic_pressure=1.0,
            mach=0.0,
            alpha=np.radians(4.0),
            beta=0.0,
            roll_rate=0.0,
            pitch_rate=0.0,
            yaw_rate=0.0,
            control_flap=np.radians(5.0),
        ),
    }
    out = vlm.run_compute(inputs)
    d = vlm.run_compute_partials(inputs)
    print(f"CL = {out['CL'].item():.6f}, CD = {out['CD'].item():.6f}")
    print(f"dCL/dflap = {d['CL', 'control_flap'].item():.6f} per radian")

    # The hinge moment is the load on the flap about its hinge line, as a
    # coefficient of q S c. It is negative: the air resists the deflection.
    print(f"Ch = {out['Ch_flap'].item():.6f}")
    print(f"dCh/dflap = {d['Ch_flap', 'control_flap'].item():.6f} per radian")
    print(f"dCh/dalpha = {d['Ch_flap', 'alpha'].item():.6f} per radian")

    # Fz is the summed body-z force on the panels, at unit dynamic pressure
    # here. Its node partials come from one adjoint solve for all 35 nodes.
    print(f"dFz/dflap = {d['Fz', 'control_flap'].item():.6f} N per radian")
    nodes = d["Fz", "Wing"].reshape(NX + 1, NY + 1, 3)
    print(f"Mesh gradient has {nodes.shape[0] * nodes.shape[1]} input nodes")
    print(f"dFz/dz at the trailing-edge tip = {nodes[NX, NY, 2]:.6f} N per metre")


if __name__ == "__main__":
    main()
```

It prints:

```text
CL = 0.424965, CD = 0.009355
dCL/dflap = 2.042258 per radian
Ch = -0.005137
dCh/dflap = -0.049003 per radian
dCh/dalpha = -0.015416 per radian
dFz/dflap = 12.264608 N per radian
Mesh gradient has 35 input nodes
dFz/dz at the trailing-edge tip = -3.693287 N per metre
```

</TabItem>
<TabItem value="rust" label="Rust">

```rust title="examples/control_surfaces.rs"
use zephyr_vlm::aero::ForceCalculator;
use zephyr_vlm::analysis::{
    Analysis, AnalysisRequest, GradientRequest, GradientValue, Input, Output,
};
use zephyr_vlm::core::Vec3;
use zephyr_vlm::geometry::{MeshControlSurface, MeshInput, SurfaceMesh};
use zephyr_vlm::gradients::{GradientCalculator, StripLoadAdjoint, StripLoadCotangent};
use zephyr_vlm::solver::{FlightCondition, VortexLatticeSolver};

fn main() -> zephyr_vlm::Result<()> {
    let mut wing = SurfaceMesh::new("Wing", 4, 6);
    wing.y_duplicated = true;
    for i in 0..=4 {
        for j in 0..=6 {
            let eta = j as f64 / 6.0;
            let x = i as f64 / 4.0;
            // Representative incoming bending/twist deformation, before actuation.
            wing.set_node(
                i,
                j,
                Vec3::new(x, 3.0 * eta, 0.1 * eta * eta + 0.03 * eta * x),
            )?;
        }
    }
    wing.controls.push(MeshControlSurface::trailing_edge(
        "flap",
        1..6,
        vec![3.0; 7],
    ));
    let mut mesh = MeshInput::default();
    mesh.surfaces.push(wing);
    mesh.reference.area = 6.0;
    mesh.reference.span = 6.0;
    let condition = FlightCondition {
        alpha: 4.0_f64.to_radians(),
        control_deflections: vec![("flap".into(), 5.0_f64.to_radians())],
        ..FlightCondition::default()
    };
    let mut solver = VortexLatticeSolver::new();
    solver.set_mesh(&mesh)?;
    let solution = solver.solve(&condition)?;
    let loads = ForceCalculator::new().compute_with_references(
        &mesh.reference,
        solver.mesh(),
        &solution,
        &condition,
    );
    println!(
        "CL = {:.6}, CD = {:.6}",
        loads.coefficients.lift, loads.coefficients.drag
    );

    let mut gradients = GradientCalculator::new();
    gradients.set_mesh(&mesh)?;
    for control in gradients.compute_control_gradients(&condition)? {
        println!(
            "dCL/d{} = {:.6} per radian",
            control.name, control.by_deflection.coefficients.lift
        );
    }

    // The flap's hinge moment, a coefficient of q S c, with two derivatives.
    // Hinge moments are indexed by the control's place among the sorted names.
    let mut analysis = Analysis::from_mesh(&mesh);
    let flap = analysis
        .control_names()
        .iter()
        .position(|name| name == "flap")
        .map(Output::HingeMoment)
        .expect("the mesh declares a flap");
    let request = AnalysisRequest {
        outputs: vec![flap],
        gradients: [Input::Control("flap".into()), Input::Alpha]
            .map(|input| GradientRequest {
                output: flap,
                input,
            })
            .to_vec(),
        ..AnalysisRequest::default()
    };
    let result = analysis.evaluate(&condition, &request)?;
    println!("Ch = {:.6}", result.outputs[&flap]);
    for (name, gradient) in ["flap", "alpha"].iter().zip(&result.gradients) {
        if let GradientValue::Scalar(value) = gradient.value {
            println!("dCh/d{name} = {value:.6} per radian");
        }
    }

    // An external coupled solver supplies arbitrary strip-force/moment seeds.
    // Here the functional is the summed body-z force before dynamic pressure.
    let count = solver.mesh().strip_count();
    let points = vec![Vec3::zeros(); count];
    let mut seed = StripLoadCotangent::zeros(count);
    seed.force.fill(Vec3::z());
    let adjoint = StripLoadAdjoint::new(&solver, &condition, &points)?;
    println!(
        "Strip-load control derivatives: {:?}",
        adjoint.control_cotangents(&[seed.clone()])?
    );
    let mesh_gradients = adjoint.mesh_node_cotangents(&mesh, &[seed])?;
    println!(
        "Mesh gradient has {} input nodes",
        mesh_gradients[0].surfaces[0].len()
    );
    Ok(())
}
```

</TabItem>
</Tabs>

<Figure number={1} caption={<>Input mesh, 4 × 6 per half and mirrored about <i>y</i> = 0, with a quadratic spanwise bend; front view at 5× vertical scale. Shaded: the flap panels aft of the hinge on node row 3, over strips 1 to 5.</>}>
  <ControlMeshFigure />
</Figure>

## The mesh and the command

Three things to notice.

The node grid is a **deformed** shape — a quadratic bend plus a linear twist.
That is the whole point of a node-mesh interface: camber and twist are the node
positions, so a structural solver's output is the aerodynamic input without an
intermediate parameterization.

The flap — `{"span_start": 1, "span_end": 6, "hinge": 3.0}` as a discipline
option, `MeshControlSurface::trailing_edge("flap", 1..6, vec![3.0; 7])` in Rust
— puts the hinge at chordwise node row 3 of 4, across strips 1 through 5. The
hinge coordinate is **material** — an index into the node grid, not a fraction
of the deformed chord — so it rides along with the deformation. A single number
applies at every one of the `ny + 1 = 7` spanwise node stations; give a list of
seven to vary it.

The deflection is an input, not a change to the mesh: `control_flap`, in
radians, through the discipline; an entry in the flight condition's
`control_deflections` in Rust. Zephyr rotates the boundary-condition normals.
The mesh handed over is the deformed shape *before* actuation; if your
structural model already rotated those nodes, leave the command at zero.

<Figure number={2} caption={<>Span loading at <i>α</i> = 4° with the flap at 0° and 5°. The increment is concentrated on flapped strips 1 to 5; the unflapped root strip gains less.</>}>
  <ControlLoadingFigure />
</Figure>

## Control gradients

`d["CL", "control_flap"]` is the control derivative, analytical and per radian;
every declared control gets a `control_<name>` input and partials with respect to
it. In Rust, `GradientCalculator::compute_control_gradients` returns the same
derivative for every declared command. Nothing is finite differenced.

## The hinge moment

`Ch_flap` is the moment the air puts on the flap about its hinge line, as a
coefficient of $q\,S\,c$. Naming it in `outputs` is all it takes; every
declared control has a `Ch_<name>`, and a `hinge_moment_<name>` in N m. In Rust
it is `Output::HingeMoment` of the selective `Analysis`, indexed by the
control's place in `Analysis::control_names()`.

The value is negative, $-0.0051$: with the flap down and the wing lifting, the
load on the flap pushes it back up, against the positive command. Both printed
derivatives are negative for the same reason. More flap and more angle of
attack each load the flap further, $-0.049$ and $-0.015$ per radian.

Those two numbers are what an actuator is sized with, and as partials they can
be constrained in an optimization like any other output. The moment is summed
over both halves of the mirrored wing, which is what the one command works
against. [Control Surfaces](../guide/control-surfaces.md#hinge-moments) has the
definition and the antisymmetric case.

## The vertical-force adjoint

This is the part that matters for aeroelasticity. A structural adjoint does not
want $dC_L/d\delta$; it wants the derivative of a functional of the distributed
loads.

<Tabs groupId="language" queryString>
<TabItem value="python" label="Python">

The discipline's dimensional outputs are such functionals. `Fz` is the summed
vertical force on the panels, $q\,S$ times the body-axis force coefficient, so
`"outputs": "CL,CD,Fz"` makes its partials available alongside the
coefficients'. `d["Fz", "Wing"]` is the derivative with respect to every node
coordinate, from one adjoint solve. Figure 3 is its z component.

The discipline offers the six total forces and moments, `Fx` to `Mz`. For the
individual strip loads — what a load-transfer operator consumes — add
`"strip_loads": True`. The outputs `Wing_strip_force` and `Wing_strip_moment`
then hold each strip's force and its moment about the strip's quarter chord,
with `Wing_mirror_strip_force` and `Wing_mirror_strip_moment` for the mirrored
half, and each has partials with respect to the nodes, the flap and everything
else. Summed over both halves, the z components of the strip forces are `Fz`.

</TabItem>
<TabItem value="rust" label="Rust">

`StripLoadAdjoint` differentiates any functional of the strip loads, given its
seed:

```rust
let count = solver.mesh().strip_count();
let points = vec![Vec3::zeros(); count];

// The functional here is the summed body-z strip force,
// before dynamic pressure.
let mut seed = StripLoadCotangent::zeros(count);
seed.force.fill(Vec3::z());

let adjoint = StripLoadAdjoint::new(&solver, &condition, &points)?;
let mesh_gradients = adjoint.mesh_node_cotangents(&mesh, &[seed])?;
```

A `StripLoadCotangent` holds a force seed and a moment seed per strip. Seeding
every strip's force with $\hat z$ makes the functional the summed vertical force,
the same quantity as the discipline's `Fz` at unit dynamic pressure. A real
coupling would seed whatever its own load-transfer operator produces, and would
pass several seeds at once so they share one set of adjoint solves.

Two conventions to get right:

- The seeded quantities are the **raw Kutta–Joukowski sums**, not the normalized
  coefficients `StripLoads` reports. Working in physical units means folding
  dynamic pressure into the seed.
- The moment points — one per strip, `Vec3::zeros()` here — are held **fixed**
  during differentiation. In a real coupling they move with the structure, and
  that motion is a term you differentiate yourself.

`mesh_node_cotangents` returns a cotangent per input node, laid out like
`SurfaceMesh::nodes`. `flight_condition_cotangents` and `control_cotangents`
give the same functional's derivatives with respect to the flight angles and the
commands.

</TabItem>
</Tabs>

<Figure number={3} caption={<><i>z</i> component of ∂(Σ<i>F</i><sub>z</sub>)/∂<b>x</b> at each input node of the stored half; circle area is proportional to magnitude. Raising the hinge row increases the force and raising the trailing edge reduces it: either one rotates the aft panels' normals and so changes their camber slope, with or without a deflection.</>}>
  <ControlAdjointFigure />
</Figure>

Both routes give the same numbers: 12.264608 for the flap, and node for node
the values in Figure 3.

## Variations

- **The hinge line as a design variable**: add
  `"control_geometry_inputs": True`. The flap's hinge line and gain become the
  inputs `Wing_flap_hinge`, seven chordwise node positions, and
  `Wing_flap_gain`, and every output gains partials with respect to them. Here
  the hinge sits exactly on node row 3, where the response has a corner; the
  partial is the one for the hinge moving aft. In Rust these are
  `Input::ControlHinge` and `Input::ControlGain`.
- **An aileron**: give the control `"duplicate_sign": -1`. Its command then
  deflects the two halves in opposite directions, and `Cl` responds instead of
  `CL`.
- **Trim with the flap**: name `control_flap` among the variables of a `trim`
  option, and the deflection becomes an output. See
  [Mesh Trim](./mesh-trim.md).

## Restrictions

The geometry adjoint rejects image-plane symmetry and section drag polars rather
than returning an approximate derivative. Mirror with `y_duplicated`, as this
example does. See [Coupled Interfaces](../guide/coupled-interfaces.md).
