---
sidebar_position: 5
---

import Figure from "@site/src/components/figures/Figure";
import { InducedDragConvergenceFigure } from "@site/src/components/figures/Loads";

# Loads and Coefficients

`ForceCalculator` integrates loads from the solved circulation in both the
near field and the Trefftz plane. Comparing the two estimates of induced drag
helps assess mesh convergence.

```rust
let results = ForceCalculator::new().compute_for_aircraft(
    aircraft, solver.mesh(), solution, condition,
);
```

For section geometry, `compute_for_aircraft` reads the reference quantities
and constant profile-drag coefficient from `Aircraft`. For direct meshes, pass
`ReferenceQuantities` to `compute_with_references`. Both return
`AerodynamicResults`. Check `is_valid` before using the results. An invalid
solution or empty lattice sets it to `false`.

## Near field

Each panel force is the Kutta–Joukowski resultant at the bound-vortex force
point,

$$
\mathbf{F}_i = 2\,\Gamma_i\,(\mathbf{V}_i \times \boldsymbol{\ell}_i)
$$

in the solver's unit-freestream normalization, where $\mathbf{V}_i$ is the
freestream plus the induced velocity at that point and $\boldsymbol{\ell}_i$ is
the bound-vortex vector. The panel's own bound leg is excluded from
$\mathbf{V}_i$ — that is what the separate velocity operator exists for.

`ForceCalculator::set_include_induced_velocity(false)` drops the induced term
and evaluates the forces against the freestream alone. The default is to include
it.

Strip moments are taken about the strip quarter-chord point, then transferred to
the moment reference point by $\mathbf{r} \times \mathbf{F}$.

Near-field integration gives all six coefficients, strip and surface loads,
and induced drag. Its drag estimate depends on how well the panels resolve the
chordwise load distribution.

## Far field

The Trefftz-plane calculation uses the total circulation of each strip and the
geometry of its trailing legs to compute lift, side force and induced drag.

$$
C_L = \frac{2}{S_{\text{ref}}}\sum_s \Gamma_s \Delta y_s,
\qquad
C_Y = -\frac{2}{S_{\text{ref}}}\sum_s \Gamma_s \Delta z_s,
\qquad
C_{D_i} = \frac{1}{S_{\text{ref}}}\sum_s \Gamma_s (w_{y,s}\Delta z_s - w_{z,s}\Delta y_s)
$$

The span efficiency follows from these three coefficients.

$$
e = \frac{C_L^2 + C_Y^2}{\pi\,\mathrm{AR}\,C_{D_i}},
\qquad \mathrm{AR} = \frac{b_{\text{ref}}^2}{S_{\text{ref}}}
$$

`far_field_induced_drag` depends on strip circulation and typically converges
with fewer chordwise panels than `near_field_induced_drag`. Check convergence
in the spanwise direction separately, especially with nonuniform spacing.

<Figure number={1} caption={<>Induced drag against chordwise panel count for a wing with 30° sweep and taper 0.4, at <i>α</i> = 5° with 24 strips per side. The Trefftz-plane value changes by less than 0.1 % from 1 to 32 chordwise panels. The near-field value is 68 % above it with one panel and still 9.6 % above it at 32.</>}>
  <InducedDragConvergenceFigure />
</Figure>

Strips of the same component see no core radius in the Trefftz sum; strips of
different components get one, taking the larger of the two scaled lengths. A
mirrored (`y_duplicated`) surface belongs to its original's component, as an
AVL `YDUPLICATE` image does, so a wing and its mirror image interact without a
core. The core
defaults to 0.01 of the source chord and 0.1 of the source width and is
configurable with `set_trefftz_core_radius(chord_fraction, width_fraction)`.
The cross-component core is what keeps a wing and a closely trailing tail from producing a singular
far-field integral.

The regularization inside the influence kernel is separate and much tighter:
$10^{-4}$ of the source width within a component, and the larger of $10^{-4}$ of
the source chord and width across components.

## Reading the result

| Field | Meaning |
| --- | --- |
| `is_valid` | false means the inputs were rejected; every number is a default |
| `coefficients` | the conventional six, as defined in [Conventions](../getting-started/conventions.md) |
| `body_force`, `body_moment` | coefficient vectors in body axes |
| `near_field_induced_drag` | near-field `drag` less `viscous_drag` |
| `viscous_drag` | area-weighted strip polar contribution, plus the aircraft constant |
| `far_field_lift`, `far_field_side`, `far_field_induced_drag` | Trefftz values |
| `span_efficiency` | as above; zero when induced drag is negligible |
| `reference_*`, `moment_reference_point` | the normalization actually used |
| `surface_loads` | one record per **generated** surface, mirrors included |

Use `AerodynamicResults::aspect_ratio()` to compute the aspect ratio from
the reference dimensions. `ideal_induced_drag()` returns the elliptical
loading limit $C_L^2/(\pi\,\mathrm{AR})$.

## Strip and surface records

`SurfaceLoads` holds a surface's coefficients, its dimensionless force and
moment vectors, its area, and a `StripLoads` for each of its strips.

Use the following `StripLoads` fields to extract spanwise distributions.

| Field | Meaning |
| --- | --- |
| `chord`, `width`, `area` | strip geometry |
| `leading_edge_position`, `quarter_chord_position` | strip reference points |
| `coefficients` | the six, normalized by the **reference** area and chord |
| `body_force`, `body_moment` | per-strip-area coefficient vectors |
| `normal_span_loading` | load normal to the strip, the span-loading curve |
| `viscous_drag` | this strip's polar contribution |

The force integration leaves `StripLoads::induced_angle` and
`induced_velocity` at zero, so the VTK `InducedAlpha` array is also zero. For
panel velocities, use `SolutionState::induced_velocity`, an `N × 3` matrix in
body axes.

Surfaces appear in lattice order, each original followed by its mirror, matching
`VortexLattice::surface_info`. Strips within a surface run spanwise.

Strip coefficients use the **aircraft** reference area and chord. Summing
`strip.coefficients` over a surface gives the surface coefficients. To recover
a local $c_l$, multiply the strip lift coefficient by the ratio of reference
area to strip area.

## Viscous drag

Both profile-drag corrections add to the inviscid drag without changing
circulation.

- `Aircraft::set_profile_drag_coefficient` adds one constant to the aircraft
  drag coefficient.
- Section and surface `CDCL` polars give each strip a $C_d(C_l)$ evaluated at
  its own local lift coefficient. The strip contribution is applied along the
  freestream direction, so it rotates with $\alpha$, and it is clamped at zero
  from below.

The total appears as `viscous_drag` and is also folded into `coefficients.drag`.
`near_field_induced_drag` is the difference, so it is the quantity to compare
against `far_field_induced_drag`.

See [Geometry](./geometry.md) for the quadratic polar and its extrapolation
beyond the fitted range.

## Dimensional loads

Multiply force coefficients by `dynamic_pressure * reference_area` to obtain
dimensional forces. For all three moments, multiply by `reference_chord` as
well.

Where the library produces dimensional loads itself — `trim::AeroQuantity::Fx`
through `Mz`, and the Philote discipline's `Fx`–`Mz` outputs — it does that
multiplication for you and reports mathematical right-hand moments in body
axes, without the conventional `Cl`/`Cn` sign flips. External loads supplied to
the trim solver must match that convention and reference point.

## Hinge moments

To compute hinge moments and their derivatives, request
`analysis::Output::HingeMoment` through the selective analysis. Each control
command has one coefficient normalized by $q\,S\,c$. See [Control
Surfaces](./control-surfaces.md#hinge-moments).

## Lower-level access

`ForceCalculator::trefftz_plane` runs the far-field integration alone and
returns `(lift, side, induced_drag, efficiency)`, which is useful when the
near-field pass is not wanted. For distributed loads differentiated against an
arbitrary functional — the aeroelastic case — see
[Coupled Interfaces](./coupled-interfaces.md).

## Through Philote

The VLM discipline returns these loads as named outputs, each with analytical
partials unless noted:

| Loads | Discipline option and names |
| --- | --- |
| The six coefficients | `outputs`: `CL`, `CD`, `CY`, `Cl`, `Cm`, `Cn` |
| Dimensional resultants | `outputs`: `Fx`, `Fy`, `Fz`, `Mx`, `My`, `Mz` |
| Near-field induced, viscous and far-field values | `outputs`: `CDi_near`, `CDv`, `CL_far`, `CY_far`, `CDi`, `e` |
| Hinge moments | `outputs`: `Ch_<control>`, `hinge_moment_<control>` |
| Force and quarter-chord moment of every strip | `strip_loads`: `<surface>_strip_force`, `<surface>_strip_moment` |
| Span loading, panel circulation, induced velocity and per-surface coefficients | `panel_outputs`, without partials |

[MDO Integration](./mdo-integration.md) describes each.
