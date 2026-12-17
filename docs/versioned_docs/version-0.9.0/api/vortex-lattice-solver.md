---
sidebar_position: 6
---

# VortexLatticeSolver

`solver::VortexLatticeSolver` caches the lattice, two influence operators, a
matrix factorization, six unit responses and the latest solution. [Solver
Workflow](../guide/solver-workflow.md) lists which inputs invalidate each
entry.

```rust
let mut solver = VortexLatticeSolver::new();
solver.set_aircraft(aircraft)?;
let solution = solver.solve(condition)?;
```

## Installing geometry

| Method | Effect |
| --- | --- |
| `set_aircraft(&Aircraft)` | mesh a section model; adopts its references, moment point, and Mach |
| `set_mesh(&MeshInput)` | install a direct mesh; adopts its references and moment point |
| `set_reference_point(Vec3)` | move the moment and rate-rotation point; keeps the factorization, rebuilds the unit responses |
| `mutate_mesh(closure)` | scoped in-place lattice mutation, invalidating everything dependent |

Both `set_aircraft` and `set_mesh` clear the solver cache. For in-place
changes, use `mutate_mesh` so the solver can invalidate dependent
calculations.

## Solving

| Method | Effect |
| --- | --- |
| `solve(&FlightCondition)` | the whole sequence, doing only what is stale |
| `rebuild_aic()` | assemble both operators and factor, explicitly |
| `solve_unit_responses()` | solve the six unit responses, explicitly |

`solve` rejects non-finite angles, rates, Mach or dynamic pressure, negative
Mach or dynamic pressure, unknown control names, and any Mach at or above 1 —
Prandtl–Glauert has no meaning there.

Call `rebuild_aic` and `solve_unit_responses` explicitly to schedule assembly,
factorization and the unit solves before the first `solve` call.

## Symmetry and accelerations

| Method | Effect |
| --- | --- |
| `set_symmetry(SymmetryConfig)` | image planes: influence without unknowns. **Unsupported by the geometry and strip-load adjoints.** |
| `set_mirror_reuse(bool)` | derive mirrored influence entries by reflection. Bit-identical results. Off by default. |
| `set_symmetric_factorization(bool)` | factor two half-size systems when the matrix is exactly mirror-symmetric. Agrees to rounding, not bit for bit. Off by default. |
| `symmetric_factorization_applies()` | whether the last solve actually used the half-size form |

See [Tuning Performance](../guide/performance.md).

## Controls

`control_circulation_derivative(condition, name)` returns the analytical
circulation derivative for one named command at the current condition — one
triangular solve, not a re-solve. It is what the control derivatives are built
from.

A deflected solve builds and factors a second matrix from the rotated normals
and caches it **against those normals**, so sweeping alpha at a fixed deflection
reuses it and returning to a previous deflection reuses it again.

## Inspection

| Accessor | Gives |
| --- | --- |
| `mesh()` | the `VortexLattice`: panels, strips, surface ranges, control names |
| `solution()` | the last `SolutionState` |
| `solution_condition()` | the `FlightCondition` that solution was solved at; `None` once the solution is invalidated |
| `aic()` | the undeflected normalwash matrix |
| `solution_aic()`, `linearized_aic()` | the matrices the last solve and linearization used |
| `velocity_matrix()` | the `3N × N` force-velocity operator, self-bound leg excluded |
| `control_velocity_matrix()` | the velocity operator at control points |
| `reference_quantities()`, `reference_point()` | the normalization in force |
| `current_mach()` | the Mach the matrices were assembled at |
| `is_aic_valid()`, `are_unit_responses_valid()` | cache state |

`freestream_direction(&condition)` is an associated function returning the unit
freestream vector, for code that needs to agree with the solver's convention.

## Two operators, not one

The normalwash matrix includes every bound vortex at the control points. The
force-velocity operator excludes each panel's own bound leg because its
contribution at the force point is singular. Zephyr assembles both operators
in one pass and differentiates both in the adjoint.

## `SolutionState`

`SolutionState` stores the combined `circulation`, all six unit responses
(`circulation_per_u` through `circulation_per_r`), the `N × 3` matrix of
body-axis induced velocities (`induced_velocity`) and `is_valid`. Methods that
require a current solution can return `ZephyrError::InvalidSolution` for a
stale state.

[`VortexLatticeSolver` rustdoc](https://docs.rs/zephyr-vlm/latest/zephyr_vlm/solver/struct.VortexLatticeSolver.html)
