---
sidebar_position: 7
---

import Figure from "@site/src/components/figures/Figure";
import { TrimMappingFigure, TrimNewtonFigure } from "@site/src/components/figures/Trim";

# Trim

Choose a trim solver based on the geometry, the balances you need to enforce
and whether you need derivatives at trim.

| | `TrimSolver` | `MeshTrimSolver` |
| --- | --- | --- |
| Geometry | `Aircraft` sections | `MeshInput` direct mesh |
| Equations | coefficient targets on operating variables | coefficient targets **or** dimensional force and moment balances |
| External loads | none | prescribed `Fx`–`Mz` enter the residual |
| Result | `TrimResult`, nonconvergence as a status | `MeshTrimSolution`, nonconvergence as an error |
| Sensitivities | none | exact derivatives of the converged map |
| Use it for | a trimmed operating point in an analysis | trim inside an optimization or a coupled solve |

Use `MeshTrimSolver` when an optimizer needs the sensitivity of a trimmed
state or output.

## `TrimSolver`: constraints and presets

In `TrimConstraints`, assign a `VariableConstraint` to each of the five
operating variables and each named control. Each constraint specifies a type
and a target.

| `ConstraintType` | Equation |
| --- | --- |
| `Free` | omit this variable and its equation |
| `Fixed` | hold the variable at `target` |
| `Lift`, `Side` | match that force coefficient to `target` |
| `RollMoment`, `PitchMoment`, `YawMoment` | match that moment coefficient to `target` |

Each non-`Free` variable contributes one unknown and one equation, keeping the
system square.

```rust
use zephyr_vlm::trim::{TrimPresets, TrimSolver};

let result = TrimSolver::new().solve(
    aircraft,
    solver,
    &TrimPresets::level_flight(0.5),
    None,
);

println!("{:?} in {} iterations", result.status, result.iterations);
println!("alpha = {:.4} deg", result.state.alpha.to_degrees());
println!("residual = {:.3e}", result.residual_norm);
```

| Preset | Problem |
| --- | --- |
| `level_flight(CL)` | solve alpha for a lift target; sideslip and all rates fixed at zero |
| `level_trimmed_flight(CL, elevator)` | the same, plus the named control solved for zero pitching moment |
| `steady_sideslip(CL, beta)` | a lift target at a fixed, nonzero sideslip |
| `steady_turn(CL, bank)` | lift target with pitch and yaw rate left free. The bank argument is accepted for signature parity and is **not used**; the preset does not impose a turn kinematic relation. |

The Newton Jacobian uses exact derivatives of the active residuals, including
the induced-velocity response. The stability derivatives in the final report
use the frozen-induced-velocity convention.

Check `TrimResult::status` to determine whether the solver converged.

| Status | Meaning |
| --- | --- |
| `Converged` | residual norm under `tolerance` |
| `NotStarted` | the solve never ran |
| `NoConstraints` | every constraint was `Free` |
| `AerodynamicFailure` | a solve inside the iteration failed |
| `SingularJacobian` | the trim Jacobian could not be factored |
| `BoundsExceeded` | a variable left its `TrimOptions` limit |
| `MaximumIterations` | the iteration limit was reached first |

If the solve fails, inspect `diagnostic`, the last state, the aerodynamic
results and the derivatives in `TrimResult`.

By default, `TrimOptions` allows 20 iterations, with a residual tolerance of
`1e-6`, limits of 1.5 rad on angle of attack and sideslip, a rate limit of 5.0
and no relaxation. To supply a nonzero initial guess, pass
`OperatingVariables` as the fourth argument.

## `MeshTrimSolver`: trim you can differentiate

`MeshTrimSolver` solves a square system of balance equations on a prescribed
mesh. It then differentiates the converged equations with respect to mesh
nodes, targets, external loads and prescribed operating variables.

A problem is a `MeshTrimProblem`: independent variables, balance equations, an
optional control mixer, and numerical options.

```rust
use zephyr_vlm::trim::{
    AeroQuantity, MeshTrimProblem, MeshTrimSolver, TrimBalance, TrimVariable,
};

let mut alpha = TrimVariable::new("alpha", 0.03);
alpha.bounds = [-0.3, 0.3];
let mut elevator = TrimVariable::new("control_elevator", 0.0);
elevator.bounds = [-0.4, 0.4];

let problem = MeshTrimProblem {
    variables: vec![alpha, elevator],
    balances: vec![
        TrimBalance::new(AeroQuantity::Fz, 1000.0),
        TrimBalance::new(AeroQuantity::My, 1000.0),
    ],
    ..MeshTrimProblem::default()
};

let condition = FlightCondition {
    mach: 0.25,
    dynamic_pressure: 650.0,
    ..FlightCondition::default()
};
// Prescribed external body-z load. This case enforces Fz and My only.
let external = [0.0, 0.0, -1200.0, 0.0, 0.0, 0.0];

let solution = MeshTrimSolver.solve(mesh, &condition, &problem, &[0.0, 0.0], &external)?;
```

### Variables

Each `TrimVariable` specifies a name, initial guess, inclusive bounds and a
positive scale for the Newton iteration and rank check. The supported names
are `alpha`, `beta`, `roll_rate`, `pitch_rate`, `yaw_rate` and
`control_<name>`. Angles and control commands use radians. Rates use the
normalization in `FlightCondition`. Omit solved variables from the prescribed
inputs.

### Balances

A `TrimBalance` names an `AeroQuantity` and a positive residual scale in that
quantity's own units.

- **Coefficient balances** — `CL`, `CD`, `CY`, `Cl`, `Cm`, `Cn` — are
  *coefficient minus target*. They need no external loads.
- **Dimensional balances** — `Fx`, `Fy`, `Fz`, `Mx`, `My`, `Mz` — are
  *aerodynamic load plus prescribed external load minus target*. The axes are
  body axes and the moments are mathematical right-hand moments about the
  configured reference point, so `Mx` and `Mz` carry none of the conventional
  `Cl`/`Cn` sign flips. External loads must use the same axes and the same
  reference point.

A problem can combine coefficient and dimensional balances. Supply one
independent variable per distinct balance quantity.
`MeshTrimProblem::validate(&mesh)` checks that the system is square and
verifies control ownership before the solve.

### Control mixers

A `ControlMixer` is a fixed linear linkage, `delta = offsets + matrix * commands`,
reducing redundant physical surfaces to independent trim commands. Rows are
physical control names; columns are independent commands, each of which must
itself be a solved variable with a name distinct from any physical control.
Optional per-surface bounds limit the *realized* command.

The matrix and the offsets are configuration, not design variables. Both the
independent commands and the realized surface commands become outputs with trim
derivatives.

### Numerics

<Figure number={1} caption={<>The <code>MeshTrimSolver</code> Newton iteration. Each pass re-solves the lattice at the current states and takes a damped step on the analytical Jacobian. Convergence requires every scaled residual within tolerance; a small step alone never terminates the iteration.</>}>
    <TrimNewtonFigure />
</Figure>

The solver uses a scaled, damped Newton method with analytical derivatives and
backtracking. It enforces bounds on variables and realized controls and checks
the singular values of the scaled Jacobian. For each row, the convergence
threshold is the absolute tolerance plus the relative tolerance times the
magnitude of that row's initial scaled residual.

The defaults allow 30 iterations and 25 backtracks, with absolute and relative
tolerances of `1e-10` and a rank tolerance of `1e-12`. Each solve starts from
the configured initial guess.

A failed solve returns an error reporting the operating states and the unscaled
physical residuals. It never returns an approximate derivative.

`solve_with_solver` takes a preconfigured `VortexLatticeSolver`, so
`set_mirror_reuse` and `set_symmetric_factorization` reach every iteration of
the Newton solve and the returned solution's cached factorization.

### Reading the solution

| Field | Contents |
| --- | --- |
| `condition` | the solved `FlightCondition`, including realized surface commands |
| `solver` | the converged solver, factorization included |
| `states` | the solved independent variables |
| `values` | all twelve `AeroQuantity` values, coefficients then dimensional |
| `state_partials` | output derivatives with respect to the independent states |
| `jacobian` | the scaled residual Jacobian |
| `diagnostics` | iterations, **unscaled** physical residuals, and the scaled singular-value ratio |

### Sensitivities

For physical inputs $p$, solved states $z$, residual $r$, and an output $f$:

<Figure number={2} caption={<>Trim as an explicit map from the inputs <i>p</i> to the outputs <i>f</i>. The outputs depend on <i>p</i> directly and through the solved states <i>z</i>(<i>p</i>), and the returned derivative includes both paths through the implicit function theorem rather than by differentiating the Newton iterations.</>}>
    <TrimMappingFigure />
</Figure>

$$
r(p, z) = 0,
\qquad
\frac{dz}{dp} = -\left(\frac{\partial r}{\partial z}\right)^{\!-1}\frac{\partial r}{\partial p},
\qquad
\frac{df}{dp} = \frac{\partial f}{\partial p} + \frac{\partial f}{\partial z}\frac{dz}{dp}
$$

```rust
let partials = solution.compute_partials(
    mesh,
    &[AeroQuantity::CL, AeroQuantity::CD],
    true, // include mesh-node blocks
)?;

let d_cd_d_q = partials[&("CD".into(), "dynamic_pressure".into())][0];
let d_alpha_d_fz = partials[&("alpha".into(), "external_Fz".into())][0];
```

`compute_partials` returns a `TrimPartials`, a map from `(output, input)` to a
flattened block. Every solved trim state is an output as well as the functions
you requested. Input blocks include the prescribed operating variables, balance
targets, the six external loads when a dimensional balance is present, dynamic
pressure, reference quantities, and — unless you pass `false` — the mesh nodes.

Each block includes the response of the trimmed state. For example, dynamic
pressure can change the angle of attack required for vertical force balance
and thus change `CL`, even though its direct derivative at fixed state is
zero. The derivatives depend on the converged equations, independent of the
iteration history.

`compute_partials_adjoint` uses transpose solves to compute the same
derivatives. This usually costs less when there are many inputs and few
outputs.

### Trim on one semispan

To trim a symmetric aircraft in symmetric flight, call
`MeshTrimSolver::solve_selective` with `SolverMode::HalfWing`. Each Newton
step then requires a solve on only one semispan.

```rust
use zephyr_vlm::analysis::{Analysis, SolverMode};

let mut solution = MeshTrimSolver.solve_selective(
    Analysis::from_mesh(&mesh),
    SolverMode::HalfWing,
    &condition,
    &problem,
    &targets,
    &external,
)?;
let partials = solution.compute_partials(&[AeroQuantity::CD], true)?;
```

Half-wing trim supports `alpha`, `pitch_rate` and symmetric controls as
unknowns. The allowed balances are `CL`, `CD`, `Cm`, `Fx`, `Fz` and `My`.
Results and sensitivities agree with a full-span solve for these longitudinal
cases. For lateral states or balances and antisymmetric controls, use
`SolverMode::Full` or `solve`. See [Selective
Analysis](./selective-analysis.md#trim-on-the-selective-path) for the
corresponding Philote options.

### Trim assumptions and limits {#what-this-does-not-do}

The local trim Jacobian must be nonsingular. Ineffective controls, infeasible
bounds or a change of solution branch can prevent a differentiable solution.
The solver does not perform optimal control allocation at active bounds.

The surrounding model supplies airspeed, Mach number, dynamic pressure and any
rates held fixed. It also handles atmosphere, propulsion, gravity, attitude
and overall equilibrium. The trim variable `alpha` is the aerodynamic angle of
attack.

Run `cargo run --example trim_flight` for section trim or `cargo run --example
mesh_trim` for mesh trim with sensitivities. See [MDO
Integration](./mdo-integration.md) for trim over gRPC.
