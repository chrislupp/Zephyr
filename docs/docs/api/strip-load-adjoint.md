---
sidebar_position: 14
---

# StripLoadAdjoint

`gradients::StripLoadAdjoint` differentiates arbitrary functionals of the
**distributed** strip forces and moments — the interface a coupled aeroelastic
adjoint needs, where coefficient gradients are not enough.

The guide sheet is [Coupled Interfaces](../guide/coupled-interfaces.md); the
worked example is [Control Surfaces](../examples/control-surfaces.md).

```rust
use zephyr_vlm::core::Vec3;
use zephyr_vlm::gradients::{StripLoadAdjoint, StripLoadCotangent};

let count = solver.mesh().strip_count();
let moment_points = vec![Vec3::zeros(); count];

let mut seed = StripLoadCotangent::zeros(count);
seed.force.fill(Vec3::z());

let adjoint = StripLoadAdjoint::new(solver, condition, &moment_points)?;
let by_nodes = adjoint.mesh_node_cotangents(mesh, &[seed])?;
```

## Construction

```text
StripLoadAdjoint::new(&solver, &condition, &moment_points) -> Result<Self>
```

`moment_points` is one point per strip, where that strip's moment is taken.
There must be exactly `strip_count` of them.

Those points are held **fixed** during differentiation. In an aeroelastic
coupling they usually move with the structure, and that motion is a separate
term you differentiate yourself.

Errors: `ZephyrError::InvalidSolution` for a stale solution,
`ZephyrError::InvalidGeometry` for a moment-point count that does not match the
lattice or for an unsupported configuration below.

`mesh()` returns the lattice the adjoint is built on.

## `StripLoadCotangent`

One functional's seed: `force` and `moment`, each a `Vec3` per strip.
`zeros(strip_count)` starts from nothing.

The seeded quantities are the **raw Kutta–Joukowski sums** — the sum of a
strip's panel forces, and their moment about that strip's moment point — not the
area- and chord-normalized coefficients `StripLoads` reports. A caller working
in physical units folds its dynamic pressure into the cotangents.

Every method takes a **slice** of seeds, so several functionals share one set of
adjoint solves. Pass them together.

## Pullbacks

| Method | Returns |
| --- | --- |
| `mesh_node_cotangents(&MeshInput, &seeds)` | one `MeshNodeCotangent` per seed: a `Vec3` per node per input surface, laid out like `SurfaceMesh::nodes` |
| `flight_condition_cotangents(&seeds)` | one `TotalDerivative` per seed, with `by_alpha` and `by_beta` |
| `control_cotangents(&seeds)` | per seed, `(name, derivative)` pairs per radian, sorted like the lattice's control list |
| `operating_cotangents(&seeds)` | one `StripLoadOperatingDerivatives` per seed: `by_alpha`, `by_beta`, `by_mach`, the three rates, `by_reference_point` and `by_controls`, all from one batched solve |
| `mesh_control_cotangents(&MeshInput, &seeds)` | per seed, a `MeshControlCotangent` per mesh control: `by_gain` and `by_hinge`, one entry per spanwise node |

`strip_loads()` returns the values those seeds contract with: each strip's
force and its moment about that strip's moment point, both divided by dynamic
pressure, with the profile drag included when one is attached.

`mesh_node_cotangents` requires the `MeshInput` to be the one that produced the
solved lattice; a mismatch is `ZephyrError::InvalidMesh`, not a wrong answer. A
cotangent whose length does not match the strip count is
`ZephyrError::InvalidGeometry`.

Control cotangents include the induced velocity and use the solved, deflected
AIC, so they are valid at nonzero deflection.

## Restrictions

The same two as the geometry adjoints, and both are errors rather than silent
approximations:

- **Explicit mirroring only.** A lattice using `SymmetryConfig` image planes is
  rejected; duplicate the wing with `y_duplicated`.
- **No section drag polars.** A viscous strip's drag depends on its own lift
  coefficient and therefore on the strip area; those tangents do not exist yet.

## Profile drag (`bora` feature)

With the `bora` feature, a lift-matched profile drag from
[`zephyr_vlm::viscous`](https://docs.rs/zephyr-vlm/latest/zephyr_vlm/viscous/)
can be attached to the strips. Every pullback above then differentiates the
strip loads **plus** that drag, acting at each strip's quarter chord.

```rust
use zephyr_vlm::viscous::{
    LiftMapping, ModelSize, NeuralFoil, ProfileDrag, ProfileInput, strip_corners,
};

let model = NeuralFoil::new(ModelSize::Small)?;
let adjoint = StripLoadAdjoint::new(solver, condition, &moment_points)?;
let profiles = strip_corners(mesh)
    .into_iter()
    .zip(adjoint.strip_forces())
    .map(|(corners, inviscid_force)| {
        let input = ProfileInput {
            airfoil: section, // a `viscous::AeroInput`: Kulfan weights, transition
            corners,
            inviscid_force,
            normal_sign: 1.0,
            speed: 35.0,                 // m/s
            kinematic_viscosity: 1.5e-5, // m²/s
            minimum_confidence: 0.5,
            lift_mapping: LiftMapping::Matched,
        };
        ProfileDrag::evaluate(&model, &input, condition).map(Some)
    })
    .collect::<zephyr_vlm::Result<Vec<_>>>()?;
let adjoint = adjoint.with_profiles(profiles)?;
```

| Method | Returns |
| --- | --- |
| `strip_forces()` | each strip's inviscid resultant force, the lift a profile is matched to |
| `with_profiles(profiles)` | the adjoint with one `Option<ProfileDrag>` per strip attached |
| `profile_cotangents(&seeds)` | per seed and strip, the `ProfilePullback`: airspeed, viscosity and Bora's airfoil inputs (Kulfan weights) |

Bora supplies only the profile drag, read at the incidence that reproduces the
strip's own lift coefficient, so lift and camber are not counted twice. It is an
attached-flow correction: a lift the attached branch cannot reach, or a
prediction below `minimum_confidence`, is an error rather than a clipped value.
`LiftMapping::Linear` inverts a straight lift line instead, so an aircraft lift
limit can be imposed independently of NeuralFoil.

`strip_corners(mesh)` gives every strip's corners in lattice order, mirrored
halves of `y_duplicated` surfaces included, with `normal_sign = 1.0` correct on
both. `with_profiles` rejects corners that are not the solved lattice's, a count
that does not match the strips, and nonzero angular rates, which the profile
drag does not model.

[`StripLoadAdjoint` rustdoc](https://docs.rs/zephyr-vlm/latest/zephyr_vlm/gradients/struct.StripLoadAdjoint.html)
