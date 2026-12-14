---
sidebar_position: 3
---

import Figure from "@site/src/components/figures/Figure";
import { ConventionsAxesFigure, ConventionsMomentsFigure, ConventionsOrderingFigure } from "@site/src/components/figures/Conventions";

# Conventions

Zephyr uses AVL's body axes and geometry units. When comparing results with
AVL, pay particular attention to the reference length for rolling and yawing
moments.

## Axes

The body axes form a right-handed frame.

| Axis | Direction |
| --- | --- |
| `x` | aft, along the fuselage |
| `y` | starboard |
| `z` | up |

Roll, pitch and yaw rates follow the right-hand rule about `x`, `y` and `z`,
respectively. The centre of rotation defaults to the aircraft's moment
reference point. To change it, call
`VortexLatticeSolver::set_reference_point`.

Angle of attack $\alpha$ and sideslip $\beta$ define the freestream unit
vector.

$$
\hat{\mathbf{V}}_\infty =
\begin{pmatrix} \cos\alpha\cos\beta \\ \sin\beta \\ \sin\alpha\cos\beta \end{pmatrix}
$$

Positive $\alpha$ gives the freestream an upward component. Positive $\beta$
gives it a starboard component.

<Figure number={1} caption={<>Body axes in plan and side view: <i>x</i> aft, <i>y</i> starboard, <i>z</i> up, with the flow angles exaggerated. Positive <i>α</i> gives the onset flow a +<i>z</i> component and positive <i>β</i> a +<i>y</i> component.</>}>
  <ConventionsAxesFigure />
</Figure>

## Units

Zephyr uses double precision throughout. Supply length, area, mass, density
and dynamic pressure in a consistent system of units.

Geometry angles follow the AVL file convention. Flight angles and control
deflections use radians.

| Quantity | Unit |
| --- | --- |
| `Section` twist, `Surface` incidence offset | **degrees** |
| `alpha`, `beta` | **radians** |
| Body rates | dimensionless (below) |
| Control deflections | **radians** |
| Trim variables | same units as the corresponding inputs |
| Flight-angle and control derivatives | **per radian** |
| Section twist derivatives | **per degree** |

Use `core::DEGREES_TO_RADIANS` and `RADIANS_TO_DEGREES` to convert between the
two conventions.

## Body rates

`FlightCondition::roll_rate`, `pitch_rate`, and `yaw_rate` define the angular
velocity $\boldsymbol{\omega}$. At each control point, the rotational
velocity adds to the **unit** freestream.

$$
\mathbf{V}_i = \hat{\mathbf{V}}_\infty + \boldsymbol{\omega} \times (\mathbf{r}_i - \mathbf{r}_{\text{ref}})
$$

A rate of 1.0 corresponds to one radian of rotation in the time it takes the
freestream to travel one geometry length unit. In $\Omega \ell / V_\infty$,
$\ell$ is one length unit. `StabilityDerivatives` reports derivatives with
respect to this normalized rate.

`EigenmodeAnalysis` assumes derivatives with respect to $\hat p = pb/2V$,
$\hat q = qc/2V$ and $\hat r = rb/2V$. The two conventions coincide only when
the reference span (roll and yaw) or chord (pitch) equals two geometry length
units. Check the scaling before using a manually assembled
`StabilityDerivatives` to predict mode frequencies.

## Reference quantities

Supply the reference quantities explicitly. Zephyr uses them to normalize the
coefficients.

| Field | Used for |
| --- | --- |
| `reference_area` | every force and moment coefficient |
| `reference_chord` | **every** moment coefficient, including roll and yaw |
| `reference_span` | aspect ratio and span efficiency only |
| `moment_reference_point` | the point all moments are taken about |

Zephyr normalizes all three moment coefficients by the reference chord. AVL
uses the span for roll and yaw. To express Zephyr's `Cl` and `Cn` in AVL's
convention, multiply them by $c_{\text{ref}}/b_{\text{ref}}$.

For section geometry, set these quantities on `Aircraft`. For a direct mesh,
use `geometry::ReferenceQuantities`. You can copy the values from an existing
model with `ReferenceQuantities::from(&aircraft)`.

## Forces and moments

Near-field panel forces come from the Kutta–Joukowski theorem evaluated at the
bound-vortex force point, with the panel's own bound leg excluded from its
velocity. Strip moments are taken about the strip quarter chord and then
transferred to the moment reference point.

`AerodynamicResults::body_force` and `body_moment` are coefficient vectors in
body axes. The `coefficients` field reports the six aerodynamic coefficients.

| Field | Definition |
| --- | --- |
| `lift` | $C_L = C_{F_z}\cos\alpha - C_{F_x}\sin\alpha$ |
| `drag` | $C_D = C_{F_x}\cos\alpha + C_{F_z}\sin\alpha$ |
| `side` | $C_Y = C_{F_y}$ |
| `roll` | $C_l$, the **negated** right-hand moment about `x` |
| `pitch` | $C_m$, the right-hand moment about `y` |
| `yaw` | $C_n$, the **negated** right-hand moment about `z` |

Zephyr resolves lift and drag in stability axes by rotating the body force
about `y` through $\alpha$ only. Positive `roll` lowers the right wing and
positive `yaw` turns the nose to the right.

<Figure number={2} caption={<>Positive moment coefficients (solid) against right-hand moments about the body axes (dashed). <i>C</i><sub>l</sub> and <i>C</i><sub>n</sub> are the negated right-hand moments about <i>x</i> and <i>z</i>; <i>C</i><sub>m</sub> is the right-hand moment about <i>y</i>.</>}>
  <ConventionsMomentsFigure />
</Figure>

**Dimensional loads** (`trim::AeroQuantity::Fx` through `Mz` and the
corresponding Philote outputs) use body axes and right-hand moments. The sign
reversals for `Cl` and `Cn` do not apply to `Mx` and `Mz`. Use the same axes
and moment reference point for external loads in trim.

## Panel and strip ordering

Panels run chordwise within each strip, and strips run spanwise within each
surface. With `y_duplicate`, the mirrored surface immediately follows its
source.

`VortexLattice::surface_info` lists the contiguous vortex and strip ranges for
each generated surface. For a mirror,
`SurfaceMeshInfo::original_surface_index` identifies the source in
`surface_info`. This index can differ from the surface index in
`Aircraft::surfaces`.

<Figure number={3} caption={<>Lattice order of a 3 × 3 wing with <code>y_duplicate</code>. Panels run chordwise within a strip and strips run outboard from the root; the mirror follows its source, so strip 3 is the mirror's root strip.</>}>
  <ConventionsOrderingFigure />
</Figure>

Circulation and induced velocity follow panel order. Strip loads and their
cotangents follow strip order.

## Compressibility

`FlightCondition::mach` sets the subsonic Prandtl–Glauert correction to the
influence coefficients. See [Validity and Limits](../guide/limitations.md) for
the model's range of applicability.
