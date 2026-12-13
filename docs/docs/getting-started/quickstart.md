---
sidebar_position: 2
---

import Tabs from "@theme/Tabs";
import TabItem from "@theme/TabItem";
import Figure from "@site/src/components/figures/Figure";
import { QuickstartFlowFigure, QuickstartLatticeFigure } from "@site/src/components/figures/Quickstart";

# Quick Start

An analysis has four parts: geometry, a flight condition, a solve, and a force
integration. This page builds the smallest useful case — a rectangular wing at a
fixed angle of attack — and then shows what to reuse when you sweep it.

<Figure number={1} caption={<>The four stages of an analysis: geometry, flight condition, solve and force integration. The lattice, influence matrices and LU factors persist across flight conditions, so a new condition costs one back-substitution and one integration.</>}>
  <QuickstartFlowFigure />
</Figure>

## A wing and its loads

<Tabs groupId="language" queryString>
<TabItem value="python" label="Python">

With a VLM discipline server running (see
[Installation](./installation.md#python-and-philote)):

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

It prints:

```text
CL  = 0.435425
CDi = 0.005925
Cm  = 0.002163
e   = 1.0210
```

**What each step did.**

The geometry is a grid of nodes: `(nx + 1) × (ny + 1)` points, in `(i, j)` order
with `i` running chordwise from the leading edge, sent flat as one input named
after the surface. Camber, twist, taper and dihedral are all just node
positions. 4 chordwise by 16 spanwise panels gives 64 horseshoe vortices and 16
spanwise strips.

The options describe the surfaces — their names, their panel counts, whether
each is mirrored — and what to compute. `analysis_outputs` selects outputs by
name; without it, the discipline returns the six force and moment coefficients.
The options are sent once: `run_setup` fixes the discipline's inputs and outputs
from them.

The inputs are the node arrays, the reference quantities and the flight
condition. Nothing infers the reference area, chord or span from the planform —
a wrong reference area silently rescales every coefficient, and it is the most
common first mistake. Alpha and every other angle are in radians.

`run_compute` returns the outputs as arrays; `run_compute_partials` returns the
exact partial derivative of each with respect to each input, as a dictionary
keyed by `(output, input)`.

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

**What each step did.**

`Surface::new` makes an empty lifting surface. Two `Section`s give it a
planform: each carries a leading-edge point, a chord, and a twist in degrees.
The panel counts set the lattice: 4 chordwise by 16 spanwise, so 64 horseshoe
vortices and 16 spanwise strips. A `Surface` is cosine spaced in both directions
by default; the two `set_*_spacing` calls make it uniform, the lattice the
Python version sends.

`Aircraft` owns the surfaces and the quantities that normalize the answer:
reference area, chord, and span, and the point moments are taken about. Nothing
infers them from the planform — a wrong reference area silently rescales every
coefficient, and it is the most common first mistake.

`FlightCondition::default()` is level flight at zero alpha, zero sideslip, zero
rates, zero Mach, and unit dynamic pressure. Spreading one field over the
default, as above, is the usual way to build one.

`solver.set_aircraft` generates the lattice and invalidates any cached state.
`solve` assembles the influence matrices if they are stale, factors the
normalwash matrix, and returns a `SolutionState` holding the circulation.

`ForceCalculator` turns that circulation into loads. `compute_for_aircraft`
takes the reference quantities and the constant profile-drag coefficient from
the `Aircraft`; `compute_with_references` is the entry point for direct meshes.
The result carries near-field forces and moments, Trefftz-plane lift, side
force and induced drag, span efficiency, and per-surface and per-strip records.

</TabItem>
</Tabs>

<Figure number={2} caption={<>Top: the quick-start lattice, coloured by the solved circulation at <i>α</i> = 5°. Γ peaks near the root leading edge and decays toward the tips and the trailing edge. Bottom: three strips enlarged, showing each panel's bound vortex on its quarter chord and its control point at three-quarter chord, with one horseshoe highlighted.</>}>
  <QuickstartLatticeFigure />
</Figure>

## Units

Two conventions coexist, deliberately:

- **Degrees** for section twist and surface incidence, following AVL.
- **Radians** for flight angles, rates, control deflections, trim variables, and
  every derivative.

Lengths, areas, masses, densities, and dynamic pressures are in whatever
consistent system you choose; the library never converts. See
[Conventions](./conventions.md) for axes, signs, and the coefficient
definitions.

## Sweeping a condition

The lattice, its influence matrices and their factorization depend only on the
geometry. Changing only alpha, beta, or the body rates reuses all three
(Figure 1), so a sweep should keep them alive rather than rebuilding them per
point.

<Tabs groupId="language" queryString>
<TabItem value="python" label="Python">

The server does that for you: with the `analysis_*` options it keeps the
analysis it built for a mesh, and reuses it for as long as the nodes and
reference quantities are unchanged. Change only the flight condition:

```python
for alpha_degrees in [-2.0, 0.0, 2.0, 4.0, 6.0, 8.0]:
    inputs["alpha"] = np.array([np.radians(alpha_degrees)])
    out = vlm.run_compute(inputs)
    print(f"{alpha_degrees:4.1f}  {out['CL'][0]:.6f}")
```

</TabItem>
<TabItem value="rust" label="Rust">

Keep one solver alive rather than building a new one per point:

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

That is [Basic Analysis](../examples/basic-analysis.md).

## Errors

A discipline that cannot answer raises: `run_compute` and
`run_compute_partials` raise `PhiloteServerError` carrying the server's reason —
a wrongly sized node array, a degenerate mesh, a trim that did not converge.
Configuration mistakes, such as an unknown output name, are reported when the
options are sent or at setup.

In Rust, fallible calls return `Result<T, ZephyrError>`. Geometry and mesh
problems are reported before any matrix is assembled; a stale or invalid
`SolutionState` is rejected by anything that would otherwise consume it
silently. Parse failures from the AVL readers keep the file path, the line
number, and the keyword being read.

## Where to go next

- [Conventions](./conventions.md) — axes, signs, units, and panel ordering.
- [Geometry](../guide/geometry.md) — sections, spacing, duplication, airfoils.
- [Loads and Coefficients](../guide/loads.md) — what the near and far field each
  report, and when they disagree.
- [Analytical and Adjoint Gradients](../guide/automatic-differentiation.md) —
  derivatives without finite differences.
- [AVL Input Files](../guide/avl-files.md) — reading an existing model instead of
  writing one.
