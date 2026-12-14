---
sidebar_position: 14
---

# Validity and Limits

Zephyr models attached flow over thin lifting surfaces. The assumptions below
determine when the predicted loads and derivatives are physically meaningful.

## What the method assumes

**Potential flow.** Inviscid, incompressible, irrotational. Viscosity enters
only as the additive profile-drag terms described in
[Loads and Coefficients](./loads.md), which are corrections applied after the
fact and are not coupled back into the circulation.

**Thin surfaces.** Lifting surfaces are camber sheets. Thickness is carried on
the geometry for visualization and never affects the solve, so thickness drag,
thickness-induced interference, and transonic area ruling are all outside the
model.

**Attached flow.** The model cannot predict separation, stall or maximum lift.
The linear system can converge at angles of attack well beyond the
attached-flow regime.

**A fixed, planar wake.** The trailing legs run straight downstream from the
bound endpoints. There is no wake relaxation, no roll-up, and no force-free wake
iteration. Post-stall wakes, close formation flight, and strongly interacting
wakes are not modelled.

**Small-displacement boundary conditions.** Flow tangency is enforced on the
undeflected lattice with rotated normals. Control deflection rotates the
boundary condition, not the geometry, which is accurate for moderate
deflections and degrades as the deflection grows.

**Subsonic compressibility.** The Prandtl–Glauert correction cannot model
transonic flow or shocks. Zephyr rejects Mach numbers of 1 or higher.

**Quasi-steady rates.** Body rates contribute a steady rotational velocity.
The model omits reduced-frequency effects, apparent mass and indicial response.

## Specific consequences

| Quantity or effect | Model support |
| --- | --- |
| $C_{L,\max}$ or stall angle | The model assumes attached flow and has no lift limit. |
| Profile or form drag | Use `CDp` or `CDCL` polars for additive profile drag. The optional `bora` feature also supports strip profile drag. |
| Fuselage aerodynamics | Not modelled. `Body` geometry is inert — see below. Represent what you need as a `NOALBE` lifting shell. |
| Hinge moments | `Output::HingeMoment` of the selective analysis, with derivatives. `ControlDerivatives::hinge_moment` is still always zero. |
| Transonic drag rise | Outside the model. |
| Ground effect | Representable as a `SymmetryConfig` image plane in `z`, but note that image planes are unsupported by the geometry and strip-load adjoints. |
| Flutter or gust response | Not available; the aerodynamics are steady. |
| Near-field versus far-field drag | Far-field drag is less sensitive to chordwise resolution. Check convergence with spanwise refinement. |

## Fields with no effect on the solution {#present-but-inert}

The following settings and fields are present in the API but have no effect on
the solution.

| Item | Status |
| --- | --- |
| `Body`, `BodySection`, and the AVL `BODY`/`BSEC` blocks | parsed and stored; no contribution to the solution |
| `Surface::set_has_wake(false)` (`NOWAKE`) | recorded per panel; the solver does not act on it |
| `Surface::set_contributes_to_loads(false)` (`NOLOAD`) | recorded; the force integration does not exclude it |
| `ControlDerivatives::hinge_moment` | always zero; use `Output::HingeMoment` |
| `StripLoads::induced_angle`, `StripLoads::induced_velocity` | never filled; the VTK `InducedAlpha` array is zero with them |
| `TrimPresets::steady_turn`'s bank argument | accepted for signature parity; no turn kinematic relation is imposed |
| AVL's `INDEX` keyword | not recognized; use `COMPONENT` |

Per-panel induced velocity *is* available, in `SolutionState::induced_velocity`.

## Restrictions inside the library

**Geometry and strip-load adjoints** reject two configurations.

- lattices using `SymmetryConfig` image planes — duplicate explicitly instead;
- meshes carrying section drag polars, because the strip-area and quarter-chord
  tangents the viscous chain needs do not exist yet.

These restrictions do not apply to flight-condition or control derivatives.
Both `GradientCalculator` and `Analysis` support mesh-node and section
derivatives with deflected controls.

**Half-wing mode** requires surfaces duplicated about `y = 0`, zero sideslip,
zero roll and yaw rate, and symmetric control reflection signs; antisymmetric
derivatives are rejected. It never silently falls back to a full solve. The
complete list is in [Selective Analysis](./selective-analysis.md).

**Mesh-node and section gradients** hold reference quantities fixed. If your
reference area or chord depends on the design variables, that chain rule is
yours to supply.

**Trim** needs a nonsingular local Jacobian; bound-active control allocation is
not provided, and `MeshTrimSolver` reports a failure rather than approximating
one. There is no continuation warm start.

**Rolling and yawing moment coefficients** are normalized by the reference
chord, not the span. This differs from AVL — see
[Conventions](../getting-started/conventions.md).

## Verification cases {#what-has-been-checked}

Aerodynamic results are compared against **independent OptVL 2.1.1 fixtures**,
committed in `tests/fixtures/avl_reference/` together with the AVL geometry
files they were produced from and the OptVL version and commit they came from.
The cases are:

| Case | Condition | Panels |
| --- | --- | --- |
| `rectangular` | $\alpha = 4^\circ$, $\beta = 2^\circ$, $M = 0.2$ | 8 |
| `rectangular_claf` | the same, with a section lift-slope factor | 8 |
| `rectangular_sine` | the same, with sine chordwise spacing | 8 |
| `wing_tail` | $\alpha = 5^\circ$, $M = 0.3$ | 44 |
| `ucrm_5_8` | $\alpha = 2^\circ$, symmetric half model | 40 |
| `ucrm_17_40` | $\alpha = 2^\circ$, symmetric half model | 680 |

Each case checks lift, drag, and pitching moment, their alpha derivatives, and
the full circulation vector, in both full and half-wing modes where both apply.
Coefficients are required to agree to better than `2e-8` absolute and
derivatives to `2e-7`.

Within the library, selective and legacy paths are compared against each other
with a tolerance of `1e-10 + 1e-8 * |reference|`, and analytical gradients are
compared against directional finite differences with separate allowances for
truncation and roundoff. Those bounds apply to the tested cases, not to
arbitrarily ill-conditioned systems; the selective algorithms may differ in
rounding from the full solver.

The legacy fixtures in `tests/fixtures/parity/` cover span geometry and
dynamics. The original port contained errors in the aerodynamic loads, so
the load tests use OptVL as their reference.

- Normalwash includes every bound vortex at the control points, while force
  velocities exclude the self-bound leg and are evaluated at the bound-force
  points. Moments use those same points. The legacy solver used one operator for both.
- Section cosine spacing and `CLAF` follow AVL's CSPACER construction.
- Direct node meshes keep quarter/three-quarter panel placement and physically
  twisted nodes, so importing sections and supplying twisted nodes need not
  produce identical lattices.

The manifest in `tests/fixtures/parity/ctest-manifest.json` maps the original
non-Philote test cases to their Rust counterparts.

For benchmark results, see [Performance](../verification/performance.mdx). To
measure your own case, see [Tuning Performance](./performance.md).

## Reporting a disagreement

Before reporting a discrepancy with AVL or OptVL, check the reference area and
the length used to normalize roll and yaw moments. If the discrepancy
persists, include the geometry file, operating condition and reference results
so others can reproduce it.
