---
sidebar_position: 2
---

import Tabs from "@theme/Tabs";
import TabItem from "@theme/TabItem";
import Figure from "@site/src/components/figures/Figure";
import { QuickstartFlowFigure, QuickstartLatticeFigure } from "@site/src/components/figures/Quickstart";

# Quick Start

Compute the lift, induced drag and pitching moment of a rectangular wing at 5°
angle of attack. Then sweep the angle of attack while reusing the same lattice
and matrix factorization.

<Figure number={1} caption={<>At fixed geometry and Mach number, an angle-of-attack sweep reuses the lattice, influence matrices and LU factors. Each point requires an updated circulation and load integration.</>}>
  <QuickstartFlowFigure />
</Figure>

## A wing and its loads

<Tabs groupId="language" queryString>
<TabItem value="python" label="Python">

[Start the VLM server](./installation.md#python-and-philote), then run this
script.

```python
import grpc
import numpy as np
import philote_mdo.general as pm

# Geometry: a flat rectangular wing, 4 chordwise by 16 spanwise panels.
nx, ny = 4, 16
x = np.linspace(0.0, 1.0, nx + 1)    # unit chord
y = np.linspace(-5.0, 5.0, ny + 1)   # 10 m span
X, Y = np.meshgrid(x, y, indexing="ij")
nodes = np.stack([X, Y, np.zeros_like(X)], axis=-1)

# The discipline: one surface, and the four outputs this page wants.
vlm = pm.ExplicitClient(channel=grpc.insecure_channel("localhost:50051"))
vlm.send_options({
    "surface_names": "Wing",
    "surface_nx": str(nx),
    "surface_ny": str(ny),
    "analysis_outputs": "CL,CDi,Cm,e",
})
vlm.run_setup()
vlm.get_variable_definitions()

# Inputs: the mesh, the reference quantities and the flight condition.
inputs = {"Wing": nodes.ravel()}
inputs.update({name: np.array([value]) for name, value in {
    "reference_area": 10.0,
    "reference_chord": 1.0,
    "reference_span": 10.0,
    "moment_ref_x": 0.25, "moment_ref_y": 0.0, "moment_ref_z": 0.0,
    "alpha": np.radians(5.0), "beta": 0.0,
    "roll_rate": 0.0, "pitch_rate": 0.0, "yaw_rate": 0.0,
    "mach": 0.0, "dynamic_pressure": 1.0,
}.items()})

out = vlm.run_compute(inputs)
print(f"CL  = {out['CL'][0]:.6f}")
print(f"CDi = {out['CDi'][0]:.6f}")
print(f"Cm  = {out['Cm'][0]:.6f}")
print(f"e   = {out['e'][0]:.4f}")
```

The script reports the following coefficients and span efficiency.

```text
CL  = 0.435425
CDi = 0.005925
Cm  = 0.002163
e   = 1.0210
```

**Mesh and inputs**

The wing has 4 chordwise panels and 16 spanwise strips, for a total of 64
horseshoe vortices. The `(nx + 1) × (ny + 1)` grid of nodes defines the
planform, camber, twist and dihedral. Index `i` runs aft from the leading edge
and `j` runs along the span. Flatten the grid in `(i, j)` order and pass it
under the surface name.

Send surface names, panel counts, mirror settings and requested outputs before
calling `run_setup`. Setup fixes the input and output names. If you omit
`analysis_outputs`, the server returns the six force and moment coefficients.

Supply the reference area, chord and span explicitly. An incorrect area
rescales every force and moment coefficient. Enter flight angles in radians.

`run_compute` returns an array for each output. `run_compute_partials` returns
exact partial derivatives in a dictionary keyed by `(output, input)`.

</TabItem>
<TabItem value="rust" label="Rust">

```rust
use zephyr_vlm::aero::ForceCalculator;
use zephyr_vlm::core::{DEGREES_TO_RADIANS, SpacingType, Vec3};
use zephyr_vlm::geometry::{Aircraft, Section, Surface};
use zephyr_vlm::solver::{FlightCondition, VortexLatticeSolver};

let mut wing = Surface::new("Wing");
wing.set_chordwise_panel_count(4);
wing.set_spanwise_panel_count(16);
wing.set_chordwise_spacing(SpacingType::Uniform);
wing.set_spanwise_spacing(SpacingType::Uniform);
wing.add_section(Section::new(Vec3::new(0.0, -5.0, 0.0), 1.0, 0.0));
wing.add_section(Section::new(Vec3::new(0.0, 5.0, 0.0), 1.0, 0.0));

let mut aircraft = Aircraft::new("Rectangular wing");
aircraft.set_reference_area(10.0);
aircraft.set_reference_chord(1.0);
aircraft.set_reference_span(10.0);
aircraft.set_moment_reference_point(Vec3::new(0.25, 0.0, 0.0));
aircraft.add_surface(wing);

let condition = FlightCondition {
    alpha: 5.0 * DEGREES_TO_RADIANS,
    ..FlightCondition::default()
};

let mut solver = VortexLatticeSolver::new();
solver.set_aircraft(&aircraft)?;
let solution = solver.solve(&condition)?;

let results = ForceCalculator::new().compute_for_aircraft(
    &aircraft,
    solver.mesh(),
    &solution,
    &condition,
);

println!("CL  = {:.6}", results.coefficients.lift);
println!("CDi = {:.6}", results.far_field_induced_drag);
println!("Cm  = {:.6}", results.coefficients.pitch);
println!("e   = {:.4}", results.span_efficiency);
```

**Geometry and solution**

Two sections define the wing. Each `Section` specifies a leading-edge point,
chord and twist in degrees. The lattice has 4 chordwise panels and 16 spanwise
strips, for a total of 64 horseshoe vortices. Both directions use cosine
spacing by default. The two `set_*_spacing` calls select uniform spacing to
match the Python mesh.

Set the reference area, chord, span and moment reference point on `Aircraft`.
Zephyr uses these values directly. An incorrect area rescales every force and
moment coefficient.

The example overrides only `alpha`. `FlightCondition::default()` sets both
flight angles, all body rates and Mach number to zero, with unit dynamic
pressure.

`solver.set_aircraft` generates the lattice and invalidates any cached state.
`solve` assembles the influence matrices if they are stale, factors the
normalwash matrix, and returns a `SolutionState` holding the circulation.

`ForceCalculator::compute_for_aircraft` integrates the loads using the
aircraft's reference quantities and constant profile-drag coefficient. For a
direct mesh, use `compute_with_references`. Both return near-field forces and
moments, Trefftz-plane lift, side force and induced drag, span efficiency, and
loads by surface and strip.

</TabItem>
</Tabs>

<Figure number={2} caption={<>Top: the quick-start lattice, coloured by the solved circulation at <i>α</i> = 5°. Γ peaks near the root leading edge and decays toward the tips and the trailing edge. Bottom: three strips enlarged, showing each panel's bound vortex on its quarter chord and its control point at three-quarter chord, with one horseshoe highlighted.</>}>
  <QuickstartLatticeFigure />
</Figure>

## Units

Check the angle units when moving between geometry and flight conditions.

- **Degrees** for section twist and surface incidence, following AVL.
- **Radians** for flight angles and control deflections, including those
  solved in trim.
- **Per radian** for flight-angle and control derivatives, **per degree** for
  section twist derivatives.

Use one consistent system for lengths, areas, masses, densities and dynamic
pressures. Zephyr performs no unit conversions. See
[Conventions](./conventions.md) for rate normalization, axes, signs and
coefficient definitions.

## Sweeping a condition

At fixed geometry and Mach number, a sweep in angle of attack, sideslip or
body rates can reuse the lattice, influence matrices and LU factors (Figure
1).

<Tabs groupId="language" queryString>
<TabItem value="python" label="Python">

With `analysis_*` options, the server caches the analysis while the nodes and
reference quantities stay fixed. Update `alpha` before each call.

```python
for alpha_degrees in [-2.0, 0.0, 2.0, 4.0, 6.0, 8.0]:
    inputs["alpha"] = np.array([np.radians(alpha_degrees)])
    out = vlm.run_compute(inputs)
    print(f"{alpha_degrees:4.1f}  {out['CL'][0]:.6f}")
```

</TabItem>
<TabItem value="rust" label="Rust">

Create the solver once and call `solve` for each angle.

```rust
for alpha_degrees in [-2.0_f64, 0.0, 2.0, 4.0, 6.0, 8.0] {
    let condition = FlightCondition {
        alpha: alpha_degrees * DEGREES_TO_RADIANS,
        ..FlightCondition::default()
    };
    let solution = solver.solve(&condition)?;
    let results = ForceCalculator::new().compute_for_aircraft(
        aircraft,
        solver.mesh(),
        &solution,
        &condition,
    );
    println!("{alpha_degrees:4.1}  {:.6}", results.coefficients.lift);
}
```

</TabItem>
</Tabs>

[Basic Analysis](../examples/basic-analysis.md) shows the complete sweep and
the resulting lift curve.

## Errors

**Python.** The server checks options such as output names when you send them
or run setup. If a computation fails, `run_compute` and `run_compute_partials`
raise `PhiloteServerError` with the cause, such as a node array of the wrong
size, a degenerate mesh or a failed trim.

**Rust.** Fallible calls return `Result<T, ZephyrError>`. Zephyr validates
geometry and meshes before assembling the matrices and rejects stale or
invalid solution states. AVL parse errors include the file path, line number
and current keyword.

## Where to go next

- [Conventions](./conventions.md) — axes, signs, units, and panel ordering.
- [Geometry](../guide/geometry.md) — sections, spacing, duplication, airfoils.
- [Loads and Coefficients](../guide/loads.md) — what the near and far field each
  report, and when they disagree.
- [Analytical and Adjoint Gradients](../guide/automatic-differentiation.md) —
  derivatives without finite differences.
- [AVL Input Files](../guide/avl-files.md) — reading an existing model instead of
  writing one.
