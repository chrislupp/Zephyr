---
sidebar_position: 3
---

import Figure from "@site/src/components/figures/Figure";
import { MaterialHingeFigure, NormalRotationFigure } from "@site/src/components/figures/ControlSurfaceGuide";

# Control Surfaces

A deflection in Zephyr rotates the **flow boundary condition**, not the mesh.
Panels affected by a command have their normals rotated about the hinge axis;
the lattice geometry and the wake stay where they were. That is the standard
quasi-steady VLM treatment, it is linear in nothing (the rotation is exact), and
it is what the control derivatives differentiate.

<Figure number={1} caption={<>Deflection model, with the hinge at 0.7<i>c</i> on six uniform panels and <i>δ</i> exaggerated. The panels and wake stay on the chord line; only the normals aft of the hinge rotate, by <i>δ</i>, and the panel containing the hinge rotates in proportion to its aft fraction. The dashed flap position is never represented geometrically.</>}>
  <NormalRotationFigure />
</Figure>

Deflections live in `FlightCondition::control_deflections`, an ordered list of
`(name, radians)` pairs:

```rust
use zephyr_vlm::solver::FlightCondition;

let condition = FlightCondition {
    alpha: 4.0_f64.to_radians(),
    control_deflections: vec![
        ("elevator".into(), -3.0_f64.to_radians()),
        ("aileron".into(), 5.0_f64.to_radians()),
    ],
    ..FlightCondition::default()
};
```

It is a list rather than a map on purpose: rotations compose, so the order
matters. Commands are applied in list order, and within one panel in definition
order. Keep that order fixed across an optimization or a sweep, or you are
differentiating a different function each iteration.

An omitted command is zero. An unknown name is an error, not a no-op.

## Section geometry: `ControlSurfaceDefinition`

This is AVL's `CONTROL`, attached to the sections that bound the deflecting
span.

```rust
use zephyr_vlm::core::Vec3;
use zephyr_vlm::geometry::{ControlSurfaceDefinition, Section};

let mut inboard = Section::new(Vec3::new(4.0, 1.0, 0.0), 0.6, 0.0);
let mut outboard = Section::new(Vec3::new(4.0, 3.0, 0.0), 0.5, 0.0);

let elevator = ControlSurfaceDefinition {
    name: "elevator".into(),
    hinge_x_fraction: 0.7,
    hinge_vector: Vec3::zeros(),
    sign: 1.0,
    gain: 1.0,
};
inboard.add_control_surface(elevator.clone());
outboard.add_control_surface(elevator);
```

| Field | Meaning |
| --- | --- |
| `name` | the command. Definitions sharing a name across surfaces are one command. |
| `hinge_x_fraction` | hinge position as a fraction of local chord. **Negative** means a leading-edge control: panels *ahead* of the hinge deflect. |
| `hinge_vector` | hinge axis. Zero falls back to the strip's spanwise unit vector, which is what you want for an ordinary trailing-edge flap. |
| `sign` | the deflection sign on the mirrored copy: `+1` symmetric (flap, elevator), `-1` antisymmetric (aileron, rudder on a duplicated fin). |
| `gain` | rotation per radian of command. |

Two things about this interface routinely surprise people:

**Both bounding sections need the definition.** A command is realized on the
interval between two sections only if *both* carry a definition with that name.
A definition on one section alone is silently inert for that interval. Hinge
fraction and gain are then interpolated across the interval.

**Partial panels get partial gain.** A panel straddling the hinge line receives
a gain scaled by the fraction of its chordwise extent that lies aft of the
hinge (Figure 1). This keeps the response continuous as the hinge moves, but it also means
the effective hinge is smeared over one panel. Align a chordwise panel edge with
the hinge when the derivative matters.

## Direct meshes: `MeshControlSurface`

For a direct mesh there is no chord fraction to speak of, because the mesh may
already be deformed. Hinges are therefore given in **material mesh
coordinates**.

```rust
use zephyr_vlm::geometry::MeshControlSurface;

// A 4 x 6 panel mesh: strips 1 through 5, hinge at chordwise node row 3.
let flap = MeshControlSurface::trailing_edge("flap", 1..6, vec![3.0; 7]);
// wing.controls.push(flap);
```

| Field | Meaning |
| --- | --- |
| `name` | the command, shared across surfaces as above. |
| `span` | active spanwise strips, start inclusive, end exclusive. |
| `hinge` | one coordinate per spanwise **node** station, so `ny + 1` entries, including inactive ones. |
| `leading_edge` | rotate the panels ahead of the hinge instead of behind it. |
| `gain` | rotation per radian, right-hand rule about the hinge running from station `j` to `j + 1`. |
| `duplicate_sign` | `+1` symmetric, `-1` antisymmetric on the mirrored copy. |

A hinge coordinate is an index into the chordwise node rows: `0` is the leading
edge, `nx` the trailing edge, and `2.5` is halfway between rows 2 and 3. It is
**material**, not geometric — it names a position in the grid, not a fraction of
the deformed chord. The consequence is the useful one: the hinge rides along
with bending and twist, and no re-derivation of a chord fraction is needed when
the structure deflects.

<Figure number={2} caption={<>Material hinge: coordinate 3.0 on strips 1 to 5 of a 4 × 6 mesh, in grid indices and on an arbitrarily deformed mesh. The hinge stays on node row 3, and the same panels deflect under any deformation.</>}>
  <MaterialHingeFigure />
</Figure>

Coverage of a partial panel uses the mean overlap at the panel's two span
stations, the same smearing as the section interface.

Mesh-node derivatives hold the material hinge coordinates and the active span
interval fixed. The hinge line and the gain can be differentiated on their own,
as [Derivatives](#derivatives) describes. The span interval is configuration,
and has no derivative.

## Mixing and linking commands

- **One command, several surfaces.** Give matching `name`s. An elevator split
  across two tail panels is one command.
- **Independent left and right.** Use distinct names on separate meshes or
  surfaces. This is how you get an aileron pair you can command asymmetrically,
  rather than relying on `duplicate_sign`.
- **Several commands on one panel.** Add several definitions. A panel can be
  both flap and aileron; the rotations compose.
- **Fixed linear mixers.** For trim, a `trim::ControlMixer` reduces redundant
  physical surfaces to independent commands through
  `delta = offsets + matrix * commands`. See [Trim](./trim.md).

Repeated entries of the same name in one `FlightCondition` list are legal for
backward compatibility. A named derivative then varies every entry of that name
together, and the derivative of an omitted command appends it at zero.

## Deflected or deformed — pick one

This matters when an external code owns the mesh. Hand Zephyr the
structurally deformed mesh **before** control actuation and put the deflection
in the flight condition. Zephyr rotates the normals.

If your structural model has already physically rotated the control-surface
nodes, do **not** also command the deflection here — you would apply it twice.
Supply the deflected mesh and omit the command.

## Derivatives

Control derivatives are analytical, from the same adjoint machinery as
everything else. Nothing is finite-differenced.

| Call | Returns |
| --- | --- |
| `GradientCalculator::compute_control_gradients` | coefficient and far-field induced-drag derivatives per radian, for every named command, honoring `OutputSelection` |
| `StabilityDerivativeCalculator::compute` | per-command `ControlDerivatives` alongside the angle and rate derivatives |
| `StripLoadAdjoint::control_cotangents` | derivatives of an arbitrary functional of the distributed strip forces and moments |
| `analysis::Input::Control(name)` | one requested `(output, command)` pair, in a selective request |
| `analysis::Input::ControlGain`, `analysis::Input::ControlHinge` | any output's derivative with respect to a mesh control's gain and its hinge line |
| `StripLoadAdjoint::mesh_control_cotangents` | the gain and hinge-line derivatives of a functional of the strip loads |

Mesh-node and section-geometry gradients also work at nonzero deflection, and
the mesh gradients include the hinge axis moving with the mesh.

### The control's own geometry

A mesh control's gain and hinge line are inputs of the selective analysis.
`ControlGain` and `ControlHinge` name a surface of the `MeshInput` and a
control in that surface's `controls`, both by index:

```rust
use zephyr_vlm::analysis::{
    Analysis, AnalysisRequest, GradientRequest, GradientValue, Input, Output,
};

let request = AnalysisRequest {
    gradients: vec![GradientRequest {
        output: Output::Lift,
        input: Input::ControlHinge { surface: 0, control: 0 },
    }],
    ..AnalysisRequest::default()
};
let result = Analysis::from_mesh(&mesh).evaluate(&condition, &request)?;
if let GradientValue::Values(by_station) = &result.gradients[0].value {
    // One derivative per spanwise node station of the hinge line.
}
```

The gain derivative is a scalar and needs a nonzero gain. The hinge derivative
is `GradientValue::Values`, one entry per spanwise node station, zero at
stations outside the control's span.

Moving a hinge across a panel changes the fraction of that panel which
deflects, so the response is piecewise smooth, with a corner where a hinge
sits exactly on a node row. The derivative there is one-sided, toward the
panels the control deflects: the hinge moving aft for a trailing-edge control,
forward for a leading-edge one. A central finite difference across a node row
straddles the corner and agrees with neither side, so check such a hinge with
a one-sided difference.

## Hinge moments

`analysis::Output::HingeMoment(k)` is the hinge-moment coefficient of one
command. `k` is the command's position in `Analysis::control_names()`, which
lists the distinct control names sorted.

```rust
use zephyr_vlm::analysis::{Analysis, AnalysisRequest, GradientRequest, Input, Output};

let mut analysis = Analysis::from_mesh(&mesh);
let flap = analysis
    .control_names()
    .iter()
    .position(|name| name == "flap")
    .expect("the mesh declares a flap");
let request = AnalysisRequest {
    outputs: vec![Output::HingeMoment(flap)],
    gradients: vec![GradientRequest {
        output: Output::HingeMoment(flap),
        input: Input::Control("flap".into()),
    }],
    ..AnalysisRequest::default()
};
let result = analysis.evaluate(&condition, &request)?;
println!("Ch = {:.6}", result.outputs[&Output::HingeMoment(flap)]);
```

The coefficient is the moment of the loads on the control's panels about its
hinge line, each panel weighted by its gain, divided by $q\,S\,c$ with the
reference area and chord. It is positive in the direction of a positive
command, so a loaded trailing-edge flap deflected down reports a negative
value: the air resists it. Multiply by $q\,S\,c$ for a moment in N m.

It is the generalized force conjugate to the command, which settles the cases
that a moment about one physical hinge leaves open:

- A name shared by several surfaces reports their sum, and so does a mirrored
  surface, each copy with its own sign.
- An antisymmetric control in symmetric flow therefore reports zero. The two
  halves carry equal moments, and the command moves them in opposite
  directions.
- A gain other than one scales the moment as it scales the rotation.

A hinge moment has analytical derivatives with respect to every input of the
selective analysis, in full and half-wing mode, for direct meshes and
section-based aircraft. Profile drag does not enter it.

`ControlDerivatives::hinge_moment`, in the report of
`StabilityDerivativeCalculator`, is a different field and is still always
zero.

## Through Philote

The VLM discipline carries all of this over gRPC, so a Python or OpenMDAO
model has it without Rust:

| Discipline name | What it is |
| --- | --- |
| `control_<name>` input | the command, in radians |
| partials with respect to `control_<name>` | the control derivative of every output |
| `Ch_<name>`, `hinge_moment_<name>` outputs | the hinge moment as a coefficient and in N m |
| `<surface>_<name>_hinge`, `<surface>_<name>_gain` inputs | the hinge line and the gain, with the `control_geometry_inputs` option |

Every one has analytical partials, with trim configured as well. See
[MDO Integration](./mdo-integration.md#hinge-moments-and-control-geometry).

The runnable example is `examples/control_surfaces.py`, with
`cargo run --example control_surfaces` as its Rust counterpart; see
[Control Surfaces (example)](../examples/control-surfaces.md).
