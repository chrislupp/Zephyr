---
sidebar_position: 10
---

import Figure from "@site/src/components/figures/Figure";
import { AdjointChainFigure, AdjointCostFigure } from "@site/src/components/figures/AutomaticDifferentiation";

# Analytical and Adjoint Gradients

Zephyr uses hand-derived analytical gradients. The adjoint propagates
sensitivities through the same kernels as the forward calculation. Tests
compare the results with finite differences.

One transposed solve gives the gradient of a scalar output with respect to
all requested inputs. The solve reuses the original matrix factorization.
Analytical differentiation avoids the step-size selection and subtractive
cancellation associated with finite differences.

## Explicit and implicit derivatives {#the-decomposition}

For a scalar output $J$ and input $x$, the total derivative combines the
direct effect of $x$ at fixed circulation with the change in circulation
required to maintain flow tangency.

$$
\frac{dJ}{dx} = \underbrace{\frac{\partial J}{\partial x}\bigg|_{\boldsymbol{\Gamma}}}_{\text{explicit}}
+ \underbrace{\boldsymbol{\lambda}^{\!\top}\!\left(\frac{\partial \mathbf b}{\partial x} - \frac{\partial A}{\partial x}\boldsymbol{\Gamma}\right)}_{\text{implicit}},
\qquad
A^{\!\top}\boldsymbol{\lambda} = \frac{\partial J}{\partial \boldsymbol{\Gamma}}
$$

<Figure number={1} caption={<>Cost structure of a gradient. The primal assembly, factorization and solve run once; each scalar output then costs one transposed solve against the same LU factors, which gives its derivative with respect to every input at once.</>}>
    <AdjointChainFigure />
</Figure>

The explicit term includes all changes at fixed circulation. For
$dC_L/d\alpha$, these include the freestream contribution to the
Kutta–Joukowski force and the rotation from body to stability axes.

```text
dJ/dalpha = explicit fixed-circulation force and axis term
          + lambda^T db/dalpha
```

## Single-output derivatives with `TotalDerivative` {#totalderivative-the-smallest-entry-point}

```rust
use zephyr_vlm::gradients::{AeroOutput, TotalDerivative};

solver.solve(condition)?;
let lift = TotalDerivative::compute(solver, condition, AeroOutput::Lift)?;
println!("dCL/dalpha = {}", lift.by_alpha);
println!("dCL/dbeta  = {}", lift.by_beta);
```

Select the scalar output with `AeroOutput`. Its variants are `Lift`, `Drag`,
`Side`, `Roll`, `Pitch`, `Yaw` and `InducedDrag`. The last is the
Trefftz-plane estimate.

## Gradient sets with `GradientCalculator` {#gradientcalculator-the-working-interface}

Set the geometry once, select the outputs and request the gradients.

```rust
use zephyr_vlm::gradients::{AeroOutput, GradientCalculator, OutputSelection};

let mut gradients = GradientCalculator::new();
gradients.set_aircraft(aircraft);
gradients.set_output_selection(OutputSelection::only(AeroOutput::Lift));

let flight = gradients.compute_flight_condition_gradients(condition)?;
println!("dCL/dalpha = {}", flight.by_alpha.coefficients.lift);
println!("dCL/dM     = {}", flight.by_mach.coefficients.lift);
```

| Source | Call |
| --- | --- |
| `Aircraft` sections | `set_aircraft` |
| `MeshInput` direct mesh | `set_mesh` (fallible) |
| Moment reference alone | `set_reference_point` |

### Flight-condition gradients

`compute_flight_condition_gradients` returns a `FullGradients`, which carries an
`AeroGradients` per input:

| Field | Derivative with respect to |
| --- | --- |
| `by_alpha`, `by_beta` | the flight angles, per radian |
| `by_roll_rate`, `by_pitch_rate`, `by_yaw_rate` | the dimensionless body rates |
| `by_mach` | Mach number |
| `by_moment_reference[0..3]` | each moment-reference coordinate |

Each `AeroGradients` holds the six coefficient derivatives plus the far-field
induced-drag derivative, and `AeroGradients::get(output)` indexes it by
`AeroOutput`.

Moving the moment reference point changes every moment arm. It also shifts the
centre of rotation, which changes the onset velocity and circulation when body
rates are nonzero. At zero rates, only the moments respond.

Use `compute_alpha_gradients` or `compute_beta_gradients` for a single input.
If you have already solved the operating point,
`flight_condition_gradients_from` reuses the solution and its factorization.

### Section geometry gradients

For a section model, the design variables are chord, twist, and the three
leading-edge coordinates of each section:

```rust
let geometry = gradients.compute_geometry_gradients(condition)?;
for section in &geometry.sections {
    println!(
        "{} section {}: dCL/dtwist = {:.6} per degree",
        section.surface_name,
        section.section_index,
        section.by_twist.coefficients.lift,
    );
}
let chord_sensitivities = geometry.chord_gradients(AeroOutput::Lift);
```

`GeometryVariable` is `Chord`, `Twist`, `LeadingEdgeX`, `LeadingEdgeY`, or
`LeadingEdgeZ`; `SectionGeometryGradients::get(variable)` indexes them.
Twist derivatives are **per degree**, matching the geometry convention.
`compute_section_gradient` does one section alone.

The whole set costs one primal solve. The adjoints are solved in a batch against
the cached transpose factorization, and each section direction is then
contracted against them — the aerodynamic system is never re-solved per
variable.

### Mesh-node gradients

For a direct mesh, the design variables are the node coordinates themselves:

<Figure number={2} caption={<>Cost of the <i>C</i><sub>L</sub> gradient with respect to every node coordinate of a half-wing mesh mirrored about <i>y</i> = 0, from 2 × 4 to 16 × 32 panels per half (45 to 1683 coordinates), as reported by <code>AnalysisResult::work</code>. Every size takes one factorization, one primal solve and one adjoint solve. One-sided finite differences would need a refactorization per coordinate.</>}>
    <AdjointCostFigure />
</Figure>

```rust
let per_surface = gradients.compute_mesh_node_gradients(condition)?;
let wing = &per_surface[0];
let d_lift = wing.lift.node(0, 3).expect("node in range");
println!("dCL/dnode(0,3) = {d_lift:?}");
```

A `SurfaceMeshNodeGradients` carries one `MeshNodeGradients` per primary output
— `lift`, `drag`, `side`, `roll`, `pitch`, `yaw`, `induced_drag` — each a
row-major grid of `Vec3` cotangents indexed like `SurfaceMesh::nodes`.
`mesh_node_gradients_from` reuses an existing solution.

Mesh-node gradients hold reference quantities fixed. If the design also
changes the reference area or chord, include those contributions when applying
the chain rule.

### Control gradients

```rust
for control in gradients.compute_control_gradients(condition)? {
    println!(
        "dCL/d{} = {:.6} per radian",
        control.name, control.by_deflection.coefficients.lift,
    );
}
```

The result includes every declared command and respects `OutputSelection` for
the near-field coefficients and Trefftz-plane drag. Zephyr appends omitted
commands at zero deflection when computing their derivatives. Keep the command
order fixed because it determines the order of rotations.

Section and mesh-node gradients support nonzero control deflections. Mesh
derivatives include changes in hinge direction as the mesh deforms.

## Selecting outputs {#paying-only-for-what-you-want}

`OutputSelection` is a set of seven booleans with `all()`, `none()`, and
`only(output)` constructors and a `contains` test. An unselected output's
gradient array is left **exactly** zero, and its adjoint solve and the quadratic
velocity-kernel work behind it are skipped.

Requesting lift alone instead of all seven outputs saves six adjoint solves
per gradient evaluation.

For individual `(output, input)` pairs, work counters or half-wing symmetry,
use [Selective Analysis](./selective-analysis.md).

## Restrictions

Geometry adjoints reject two configurations.

- **Explicit mirroring only.** A lattice using `SymmetryConfig` image planes is
  rejected. Duplicate a wing with `y_duplicate` instead; the image-plane
  geometry path is not represented in the reverse chain.
- **No section drag polars.** A `CDCL` polar makes a strip's viscous drag a
  function of its own lift coefficient, and hence of the strip area and the
  moment arm of its quarter chord. Those tangents do not exist yet, so a
  viscous mesh returns an error rather than an inviscid-only derivative.

Flight-condition and control derivatives carry the viscous chain and have
neither restriction.

Mesh-node and section derivatives account for deflections while holding the
hinge coordinates, gain and span limits fixed. To vary the hinge line or gain
on a direct mesh, request `Input::ControlHinge` or `Input::ControlGain`
through the selective analysis. Span limits remain fixed. See [Control
Surfaces](./control-surfaces.md#derivatives).

## Lower-level kernels

Use the public kernels below to differentiate a custom objective.

| Module item | Gives |
| --- | --- |
| `AdjointSolver` | transposed solves, single and batched, against the primal factorization |
| `horseshoe_velocity_jacobians` and the `horseshoe_velocity_vjp_*` functions | VJPs of the regularized Biot–Savart kernel with respect to the bound endpoints and the field point |
| `horseshoe_velocity_pg_derivative` | the Prandtl–Glauert derivative of the kernel |
| `horseshoe_velocity_core_derivative` | the kernel's derivative with respect to the vortex core radius, for chaining through a radius that depends on the geometry |
| `aic_row_gradient`, `aic_column_gradient`, `aic_element_gradient` | AIC sensitivities |
| `velocity_row_gradient`, `velocity_column_gradient` | the same for the force-velocity operator |
| `force_circulation_gradient`, `force_alpha_gradient`, `force_beta_gradient`, `force_induced_velocity_gradient`, `force_geometry_jvp` | near-field force derivatives |
| `trefftz_circulation_gradients`, `trefftz_geometry_jvp`, `trefftz_geometry_vjp` | far-field derivatives; the VJP gives every endpoint and strip-chord sensitivity of a weighted far-field output in one call |
| `panel_normal_jvp`, `interpolated_twist_jvp` | section-to-lattice directions |

Use `AdjointSolver::solve_batched` to solve for several right-hand sides
together with the cached factors.

## Distributed loads

Use `StripLoadAdjoint` to differentiate a scalar function of the distributed
strip forces and moments. [Coupled Interfaces](./coupled-interfaces.md)
describes how to supply the load sensitivities from a structural model.
