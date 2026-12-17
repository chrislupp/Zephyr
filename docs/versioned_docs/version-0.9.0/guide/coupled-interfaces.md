---
sidebar_position: 12
---

import Figure from "@site/src/components/figures/Figure";
import { CouplingExchangeFigure } from "@site/src/components/figures/CoupledInterfaces";

# Coupled Interfaces

In an aeroelastic or multidisciplinary analysis, Zephyr accepts a deformed
mesh and returns distributed aerodynamic loads. Its adjoints differentiate
scalar functions of those loads with respect to mesh coordinates, flight
conditions and controls.

The coupling framework handles structural equilibrium, load transfer,
displacement interpolation, iteration between disciplines and total
derivatives of the coupled system.

<Figure number={1} caption={<>The aerodynamic interface to a coupled solver. Forward: a deformed mesh in, strip loads out. Reverse: the framework seeds each strip with the derivative of its functional, and <code>StripLoadAdjoint</code> returns the sensitivities to the mesh nodes, flight angles and controls. The coupling iteration and load and displacement transfer stay in the framework.</>}>
    <CouplingExchangeFigure />
</Figure>

## Mesh inputs {#the-mesh-is-the-interface}

Pass the node coordinates that correspond to the current design and
deformation.

```rust
use zephyr_vlm::core::Vec3;
use zephyr_vlm::geometry::{MeshInput, SurfaceMesh};
use zephyr_vlm::solver::VortexLatticeSolver;

let mut wing = SurfaceMesh::new("Wing", 4, 6);
wing.y_duplicated = true;
for i in 0..=wing.nx {
    for j in 0..=wing.ny {
        let eta = j as f64 / wing.ny as f64;
        let x = i as f64 / wing.nx as f64;
        // Deformed shape from the structural solver, before control actuation.
        wing.set_node(i, j, Vec3::new(x, 3.0 * eta, 0.1 * eta * eta + 0.03 * eta * x))?;
    }
}

let mut mesh = MeshInput::default();
mesh.surfaces.push(wing);
mesh.reference.area = 6.0;
mesh.reference.span = 6.0;

let mut solver = VortexLatticeSolver::new();
solver.set_mesh(&mesh)?;
```

[Geometry](./geometry.md) describes the node layout and panel construction.
Two details affect the coupling.

- **Include camber and twist in the node coordinates.** Zephyr builds each
  panel directly from those coordinates.
- **Apply each control deflection once.** Pass the deformed mesh before
  actuation and set `FlightCondition::control_deflections` to rotate the
  panel normals. If the structural solver has already rotated the nodes,
  omit that command. See [Control Surfaces](./control-surfaces.md).

## Distributed loads {#distributed-loads-out}

For load transfer, read `AerodynamicResults::surface_loads` in lattice order.
Each surface, including each mirror, contains one `StripLoads` record per
strip. The coefficients use the aircraft reference area and chord. See [Loads
and Coefficients](./loads.md) for the fields and normalization.

## `StripLoadAdjoint`: derivatives of arbitrary load functionals

A structural response such as a displacement, stress or aggregated margin can
depend on how loads vary along the span. Its derivative therefore requires the
sensitivities of the individual strip forces and moments.

Pass the derivatives of the response with respect to the strip loads to
`StripLoadAdjoint` as a seed.

```rust
use zephyr_vlm::core::Vec3;
use zephyr_vlm::gradients::{StripLoadAdjoint, StripLoadCotangent};

let count = solver.mesh().strip_count();
let moment_points = vec![Vec3::zeros(); count];

// One functional: the summed body-z strip force.
let mut seed = StripLoadCotangent::zeros(count);
seed.force.fill(Vec3::z());

let adjoint = StripLoadAdjoint::new(solver, condition, &moment_points)?;

let by_controls = adjoint.control_cotangents(&[seed.clone()])?;
let by_flight = adjoint.flight_condition_cotangents(&[seed.clone()])?;
let by_nodes = adjoint.mesh_node_cotangents(mesh, &[seed])?;

println!("surfaces: {}", by_nodes[0].surfaces.len());
println!("nodes on surface 0: {}", by_nodes[0].surfaces[0].len());
```

### Seeds

A `StripLoadCotangent` contains two `Vec3` values per strip, one for force and
one for moment. Initialize both to zero with
`StripLoadCotangent::zeros(strip_count)`. Pass a slice of seeds to share the
adjoint solves across several response functions.

Supply seeds for the **raw Kutta–Joukowski sums** of panel forces and their
moments about each strip's moment point. The `StripLoads` coefficients include
additional area and chord normalization. For dimensional forces and moments,
multiply the seeds by dynamic pressure.

### Moment points

`StripLoadAdjoint::new` takes one moment point per strip, which is where each
strip's moment is taken. There must be exactly `strip_count` of them.

Those points are held **fixed** during differentiation. If your functional's
moment points move with the structure — and in an aeroelastic coupling they
usually do — that motion is a separate term you differentiate yourself.

### Returned derivatives {#what-comes-back}

| Method | Returns |
| --- | --- |
| `mesh_node_cotangents(&mesh, &seeds)` | one `MeshNodeCotangent` per seed, each with a `Vec3` per node per input surface, laid out like `SurfaceMesh::nodes` |
| `flight_condition_cotangents(&seeds)` | one `TotalDerivative` per seed, with `by_alpha` and `by_beta` |
| `control_cotangents(&seeds)` | per seed, a list of `(name, derivative)` pairs per radian, sorted like the lattice's control list |

Pass the original `MeshInput` to the mesh-node pullback. A different mesh
returns `ZephyrError::InvalidMesh`, an incorrect seed length returns
`ZephyrError::InvalidGeometry` and a stale solution returns
`ZephyrError::InvalidSolution`.

### Restrictions

The mesh-node pullback has the same restrictions as the geometry adjoint. Both
return errors for unsupported configurations.

- **Explicit mirroring only.** A lattice using `SymmetryConfig` image planes is
  rejected. Duplicate the wing with `y_duplicated` instead.
- **No section drag polars.** A viscous strip's drag depends on its own lift
  coefficient and therefore on the strip area; those tangents do not exist yet.
  With the `bora` feature, lift-matched Bora profile drag can be attached
  instead, and its tangents are carried; see
  [StripLoadAdjoint](../api/strip-load-adjoint.md#profile-drag-bora-feature).

Control cotangents include the induced velocity and use the solved, deflected
AIC, so they are valid at nonzero deflection.

## Trim inside the coupling

An external framework can either supply trim commands itself or let Zephyr solve
a local trim and hand back derivatives of the converged map. The second is
`MeshTrimSolver` — see [Trim](./trim.md). The key properties for a coupled
solver:

- External loads are **fixed inside** each Zephyr solve. A load that depends on
  a solved operating variable has to be connected through your model and
  converged there.
- All function gradients include the trim response, including derivatives with
  respect to deformed node coordinates, targets, external loads, and dynamic
  pressure.
- Trim needs a nonsingular local Jacobian. Ineffective controls or infeasible
  bounds are reported as failures, not approximated.

## Coupling through Philote {#over-a-wire}

The `philote` feature exposes mesh generation and aerodynamic analysis as
separate gRPC disciplines. Both provide analytical partials. The VLM
discipline also supports internal trim. See [MDO
Integration](./mdo-integration.md).

Enable `strip_loads` to request each strip's force and moment about its
quarter chord, together with their analytical derivatives. Bora profile drag
is optional. Use the Rust API for other moment reference points or custom load
functionals.

## Example

`cargo run --example control_surfaces` builds a deformed mesh with a flap,
reports coefficients, control gradients and the flap's hinge moment, and then
takes a strip-load adjoint against a summed-force functional.
`examples/control_surfaces.py` solves the same case through the discipline. See
[Control Surfaces (example)](../examples/control-surfaces.md).
