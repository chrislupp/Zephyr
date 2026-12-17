---
sidebar_position: 3
---

import Figure from "@site/src/components/figures/Figure";
import { MaterialHingeFigure, NormalRotationFigure } from "@site/src/components/figures/ControlSurfaceGuide";

# Control Surfaces

A control command rotates the **panel normals** about the hinge axis. This
changes the flow tangency condition while leaving the mesh and wake fixed. The
quasi-steady model uses the full rotation angle, and the analytical
derivatives account for that rotation.

<Figure number={1} caption={<>Deflection model, with the hinge at 0.7<i>c</i> on six uniform panels and <i>δ</i> exaggerated. The panels and wake stay on the chord line; only the normals aft of the hinge rotate, by <i>δ</i>, and the panel containing the hinge rotates in proportion to its aft fraction. The dashed flap position is never represented geometrically.</>}>
  <NormalRotationFigure />
</Figure>

Set deflections in `FlightCondition::control_deflections` as an ordered list
of `(name, radians)` pairs.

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

Rotations about different axes can depend on their order. Zephyr applies
commands in list order, then uses definition order within each panel. Keep
both orders fixed throughout a sweep or optimization.

Omitted commands default to zero. Unknown names return an error.

## Section geometry: `ControlSurfaceDefinition`

In a section model, define the control on the sections bounding its span, as
in AVL's `CONTROL` records.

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
| `hinge_vector` | Hinge axis. A zero vector selects the strip's spanwise unit vector. |
| `sign` | the deflection sign on the mirrored copy: `+1` symmetric (flap, elevator), `-1` antisymmetric (aileron, rudder on a duplicated fin). |
| `gain` | rotation per radian of command. |

The section definitions determine the active span and the gain on each panel.

**Define the control at both ends of each interval.** Zephyr interpolates
hinge fraction and gain between sections with matching control names. If
either section lacks the definition, the control has no effect on that
interval.

**Panel overlap scales the gain.** If the hinge crosses a panel, Zephyr
scales the gain by the fraction of the panel chord on the deflected side
(Figure 1). This keeps the response continuous as the hinge moves. Align
a panel edge with the hinge to resolve the change in deflection more
precisely.

## Direct meshes: `MeshControlSurface`

For a direct mesh, specify the hinge in **material mesh coordinates** so it
follows the mesh as it bends and twists.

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

## Applying controls to a deformed mesh {#deflected-or-deformed--pick-one}

If a structural solver supplies the mesh, pass the deformed nodes **before**
control actuation. Set the control deflection in the flight condition so
Zephyr can rotate the panel normals.

If the structural solver has already rotated the control nodes, omit the
command to avoid applying the deflection twice.

## Derivatives

Zephyr computes control derivatives analytically using the adjoint.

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

### Hinge and gain derivatives {#the-controls-own-geometry}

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

The hinge moment is the generalized force conjugate to the command. This
definition also covers commands that drive several hinges.

- A name shared by several surfaces reports their sum, and so does a mirrored
  surface, each copy with its own sign.
- An antisymmetric control in symmetric flow therefore reports zero. The two
  halves carry equal moments, and the command moves them in opposite
  directions.
- A gain other than one scales the moment as it scales the rotation.

A hinge moment has analytical derivatives with respect to every input of the
selective analysis, in full and half-wing mode, for direct meshes and
section-based aircraft. Profile drag does not enter it.

The stability report's `ControlDerivatives::hinge_moment` field always returns
zero. Request `Output::HingeMoment` for the computed value.

## Through Philote

Python and OpenMDAO clients can request the following quantities from the VLM
discipline.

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
