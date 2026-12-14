---
sidebar_position: 4
---

import Figure from "@site/src/components/figures/Figure";
import { SolverPipelineFigure } from "@site/src/components/figures/SolverWorkflow";

# Solver Workflow

Reuse one `VortexLatticeSolver` for a sweep at fixed geometry and Mach number.

The solver caches the lattice, two influence operators, the matrix
factorization, six unit responses and the last solution. The inputs you change
determine which of these it must recompute.

## Solving a flight condition {#the-sequence}

```rust
let mut solver = VortexLatticeSolver::new();
solver.set_aircraft(aircraft)?;        // generate the lattice
let solution = solver.solve(condition)?; // assemble, factor, solve
let results = ForceCalculator::new()
    .compute_for_aircraft(aircraft, solver.mesh(), &solution, condition);
```

`set_aircraft` generates a lattice from sections. `set_mesh` accepts a
`MeshInput` directly. Both clear the cache and set the reference dimensions
and moment reference point. `set_aircraft` also sets the solver's Mach number
from the aircraft.

On each call, `solve` checks the inputs and updates the cache in this order.

1. Validate the flight condition. Angles, rates, Mach number and dynamic
   pressure must be finite. Mach must be at least zero and less than one.
   Dynamic pressure must be nonnegative and control names must be defined.
2. If Mach changed, invalidate the influence matrices.
3. If the influence matrices are stale, assemble both of them and factor the
   normalwash matrix.
4. Recompute stale unit responses in one batched back-substitution.
5. Combine the responses for the current flight condition. If controls are
   deflected, solve the system with the rotated normals.

To control when assembly and factorization occur, call `rebuild_aic` and
`solve_unit_responses` before the first solve.

## The six unit responses

The right-hand side is linear in the onset velocity, so the circulation is a
linear combination of six precomputed solutions: three for unit freestream
components $u$, $v$, $w$, and three for unit body rates $p$, $q$, $r$.

$$
\boldsymbol{\Gamma} = \hat V_x \boldsymbol{\Gamma}_u + \hat V_y \boldsymbol{\Gamma}_v
+ \hat V_z \boldsymbol{\Gamma}_w + p\,\boldsymbol{\Gamma}_p + q\,\boldsymbol{\Gamma}_q
+ r\,\boldsymbol{\Gamma}_r
$$

For an undeflected lattice, changing angle of attack, sideslip or a body rate
requires only six scaled vector additions to update circulation.
`StabilityDerivativeCalculator::compute` reuses the same responses for angle
and rate derivatives.

`SolutionState` stores the combined circulation, all six responses, induced
velocity and an `is_valid` flag. Check that the state still matches the solver
and flight condition before using it.

## Cache invalidation {#what-invalidates-what}

<Figure number={1} caption={<>Cache invalidation across the stages of a solve. A change rebuilds the stage it points to and every stage downstream; <i>α</i>, <i>β</i> and the rates reach only the combination of unit responses. Deflected controls take a separate branch, factored from the rotated normals.</>}>
    <SolverPipelineFigure />
</Figure>

| Change | Lattice | Influence matrices and LU | Unit responses | Deflected LU |
| --- | --- | --- | --- | --- |
| `alpha`, `beta`, body rates | kept | kept | kept | kept |
| `dynamic_pressure` | kept | kept | kept | kept |
| `mach` | kept | **rebuilt** | **rebuilt** | **rebuilt** |
| control deflections | kept | kept | kept | **refactored** |
| `set_symmetry` | kept | **rebuilt** | **rebuilt** | **rebuilt** |
| `set_reference_point` | kept | kept | **rebuilt** | kept |
| `mutate_mesh` | mutated | **rebuilt** | **rebuilt** | **rebuilt** |
| `set_aircraft` / `set_mesh` | **regenerated** | **rebuilt** | **rebuilt** | **rebuilt** |

The circulation solve uses a unit freestream. Dynamic pressure scales
dimensional loads, so changing it alone leaves the factorization and
circulation intact.

To edit the lattice in place, pass a closure to `mutate_mesh`. The solver then
invalidates all cached quantities that depend on the lattice.

## Deflected controls

With a nonempty deflection list, the solver rotates the panel normals and
factors a second influence matrix. An angle-of-attack sweep at fixed
deflection reuses this factorization. If the effective normals change, the
solver replaces the cached factors.

Each distinct deflection state typically requires another factorization. In a
trim solve over angle of attack and elevator deflection, elevator updates
therefore account for most of the cost.

## Symmetry and the two accelerations

`set_symmetry` adds the influence of image planes (`SymmetryConfig`) without
adding unknowns. Geometry and strip-load adjoints require explicit
duplication.

For lattices built from explicitly duplicated surfaces, two opt-in
accelerations are available, both off by default:

- `set_mirror_reuse(true)` derives the mirrored half of both influence operators
  by reflection instead of evaluating the kernel for it. Results are
  **bit-identical** to having it off, because the kernel is reflection
  equivariant in floating point by construction.
- `set_symmetric_factorization(true)` factors two half-size systems instead of
  one full one when the system matrix is exactly mirror-symmetric. Two
  half-size factorizations cost a quarter of the full one. Results agree with
  the full factorization to the rounding of the elimination, not bit for bit.

For antisymmetric deflections, partial duplication or a half-wing model, the
solver uses the full LU factorization. Call
`symmetric_factorization_applies()` to check which factorization the last
solve used.

[Tuning Performance](./performance.md) covers both in more detail, along with the
`parallel` feature and the half-wing mode.

## Inspecting the solver

| Accessor | Gives |
| --- | --- |
| `mesh()` | the `VortexLattice`: panels, strips, surface ranges, control names |
| `aic()` | the undeflected normalwash matrix |
| `solution_aic()` / `linearized_aic()` | the matrix the last solve and the last linearization actually used |
| `velocity_matrix()` | the `3N × N` force-velocity operator |
| `control_velocity_matrix()` | the velocity operator at control points |
| `solution()` | the last `SolutionState` |
| `is_aic_valid()` / `are_unit_responses_valid()` | cache state |
| `reference_quantities()` / `reference_point()` | normalization in force |
| `current_mach()` | the Mach the matrices were assembled at |

The adjoint uses these entry points to operate on the solver's cached
matrices. They are also available for custom analyses.

## Selective analysis {#when-not-to-use-this-object}

`VortexLatticeSolver` computes both influence operators, all six unit
responses and the full circulation. If you need only selected coefficients or
derivatives, [Selective Analysis](./selective-analysis.md) can skip unused
calculations. It can also solve a symmetric model on one semispan.
