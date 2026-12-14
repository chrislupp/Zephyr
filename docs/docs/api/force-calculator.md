---
sidebar_position: 7
---

# ForceCalculator

`aero::ForceCalculator` computes near-field and Trefftz-plane loads from the
solved circulation. [Loads and Coefficients](../guide/loads.md) explains the
integrations and how mesh resolution affects their agreement.

```rust
let results = ForceCalculator::new()
    .compute_for_aircraft(aircraft, solver.mesh(), solution, condition);
```

## Entry points

| Method | Takes |
| --- | --- |
| `compute_for_aircraft` | an `Aircraft`; uses its reference quantities and its constant profile drag |
| `compute_with_references` | a `ReferenceQuantities`; the direct-mesh path, with no aircraft-level profile drag |
| `trefftz_plane` | the far-field integration alone, returning `(lift, side, induced_drag, efficiency)` |

**Check `is_valid` before interpreting the loads.** An invalid solution or
empty lattice returns the default `AerodynamicResults`, with zero loads and
`is_valid` set to `false`.

## Settings

| Method | Effect |
| --- | --- |
| `set_include_induced_velocity(bool)` | include the induced term in the force velocity. Default `true`. |
| `set_trefftz_core_radius(chord_fraction, width_fraction)` | regularization between strips of **different** components, taking the larger of the two scaled lengths. Defaults: 0.01 of the source chord and 0.1 of the source width. |

The Trefftz integration applies a core radius only between different
components to regularize close interactions, such as those between a wing and
tail. A mirrored surface belongs to the same component as its source.

## `AerodynamicResults`

| Field | Meaning |
| --- | --- |
| `is_valid` | false means the inputs were rejected |
| `coefficients` | the conventional six |
| `body_force`, `body_moment` | coefficient vectors in body axes |
| `near_field_induced_drag` | near-field `drag` less `viscous_drag` |
| `viscous_drag` | area-weighted strip polar contribution plus the aircraft constant |
| `far_field_lift`, `far_field_side`, `far_field_induced_drag` | Trefftz values |
| `span_efficiency` | $(C_L^2 + C_Y^2)/(\pi\,\mathrm{AR}\,C_{D_i})$; zero when induced drag is negligible |
| `reference_*`, `moment_reference_point` | the normalization actually used |
| `surface_loads` | one record per **generated** surface, mirrors included |

`aspect_ratio()` returns $b^2/S$. For elliptical loading,
`ideal_induced_drag()` returns $C_L^2/(\pi\,\mathrm{AR})$.

`far_field_induced_drag` is less sensitive to chordwise resolution than the
near-field estimate. Check spanwise convergence before relying on either
value.

## `SurfaceLoads` and `StripLoads`

Surfaces appear in lattice order, each original followed immediately by its
mirror. Strips run spanwise within a surface.

Strip coefficients use the **aircraft** reference area and chord, so they sum
to the surface coefficients. Multiply a strip's lift coefficient by the ratio
of aircraft reference area to strip area to recover its local $c_l$.

`StripLoads::induced_angle` and `induced_velocity` are declared but never
filled. Per-panel induced velocity is in `SolutionState::induced_velocity`.

## Dimensional loads

Multiply force coefficients by `dynamic_pressure * reference_area` and moment
coefficients by `dynamic_pressure * reference_area * reference_chord`. For
dimensional loads with right-hand moment signs, see
[MeshTrimSolver](./mesh-trim-solver.md).

[`ForceCalculator` rustdoc](https://docs.rs/zephyr-vlm/latest/zephyr_vlm/aero/struct.ForceCalculator.html)
