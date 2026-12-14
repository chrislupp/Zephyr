---
sidebar_position: 8
---

# Analysis

`analysis::Analysis` evaluates the scalar outputs, detail arrays and `(output,
input)` derivative pairs listed in a request. It skips unnecessary
calculations and can solve a symmetric model on one semispan.

See [Selective Analysis](../guide/selective-analysis.md) for request examples,
symmetry restrictions, caching and Philote options.

```rust
use zephyr_vlm::analysis::{Analysis, AnalysisRequest, GradientRequest, Input, Output, SolverMode};

let mut analysis = Analysis::from_mesh(input);
let request = AnalysisRequest {
    mode: SolverMode::HalfWing,
    outputs: vec![Output::Lift, Output::FarFieldInducedDrag],
    gradients: vec![GradientRequest { output: Output::Lift, input: Input::Alpha }],
    ..AnalysisRequest::default()
};
let result = analysis.evaluate(condition, &request)?;
```

## Construction

Use explicit duplication for mirrored surfaces. A section model with an image
plane returns `ZephyrError::InvalidGeometry` on the first evaluation.

| Method | Effect |
| --- | --- |
| `from_mesh(&MeshInput)`, `from_aircraft(&Aircraft)` | build a context |
| `set_mesh`, `set_aircraft` | replace the geometry, dropping every cache but keeping the opt-in settings |
| `set_mirror_reuse(bool)`, `set_symmetric_factorization(bool)` | the solver accelerations; changing either discards operators, factorization, and cached results |
| `symmetric_factorization_applies()` | which factorization the last solve used |
| `evaluate(&FlightCondition, &AnalysisRequest)` | run a request |

Reuse the same `Analysis` across requests to retain cached results.

## `AnalysisRequest`

| Field | Meaning |
| --- | --- |
| `mode` | `SolverMode::Full` (default) or `HalfWing` |
| `outputs` | the scalars wanted |
| `gradients` | `(output, input)` pairs |
| `details` | optional full-span arrays |

`AnalysisRequest::default()` requests **nothing** and performs no aerodynamic
work. `all_outputs()` requests all twelve scalars with no gradients and no
details. Requesting a gradient does not implicitly request its scalar output.
Duplicate requests are evaluated once.

## `Output`

`Lift`, `Drag`, `Side`, `Roll`, `Pitch`, `Yaw`, `NearFieldInducedDrag`,
`ViscousDrag`, `FarFieldLift`, `FarFieldSide`, `FarFieldInducedDrag`,
`SpanEfficiency`. `Output::ALL` is the array of all twelve.

`HingeMoment(k)` is the hinge-moment coefficient of the `k`-th control name,
in the order `Analysis::control_names()` returns them (sorted, each once). It
is the moment of the loads on the control's panels about its hinge line,
weighted by the control's gain and referenced to $q\,S\,c$: the generalized
force conjugate to the command, summed over every surface carrying the name.
An index past the last control is `ZephyrError::InvalidGeometry`.

Every one uses the full-aircraft normalization, half-wing mode included — the
references are not rescaled for you.

## `Input`

`Alpha`, `Beta`, `RollRate`, `PitchRate`, `YawRate`, `Mach`,
`DynamicPressure`, `MomentReference(index)`, `ReferenceArea`,
`ReferenceChord`, `ReferenceSpan`, `Control(name)`, `MeshNodes(surface_index)`,
`Section { surface, section, variable }`, and, for one control of a
direct-mesh surface, `ControlGain { surface, control }` and
`ControlHinge { surface, control }`.

`ControlGain` returns a scalar and needs a nonzero gain. `ControlHinge` returns
`GradientValue::Values`, one entry per spanwise node of the hinge line. Moving
a hinge across a panel changes the fraction of it that deflects, so that
gradient is piecewise smooth. Where a hinge sits exactly on a node row it is
the one-sided derivative toward the panels the control deflects: the hinge
moving aft for a trailing-edge control, forward for a leading-edge one.

Angles and controls are radians; section twist is degrees. `MeshNodes` and
`Section` derivatives hold with controls deflected, and include the hinge axes
that move with the geometry; they are rejected only for lattices carrying
section drag polars. Analytically known
zeros — the dynamic-pressure derivative of a coefficient, for instance — are
returned as exact zero without a flow solve when they are the only requests.

## `Details`

`circulation`, `induced_velocity`, and `surface_loads`, each independently
selectable. Scalar-only requests do not build the load records. Returned
ordering matches the lattice, and half-wing mode expands only the arrays you
asked for.

## `AnalysisResult`

| Field | Contents |
| --- | --- |
| `outputs` | a `BTreeMap<Output, Scalar>` of **only** the requested scalars |
| `gradients` | one `GradientResult` per request, each carrying the request and a `GradientValue` |
| `circulation`, `induced_velocity`, `surface_loads` | `Option`s, present only when requested |
| `work` | what this call actually did |

The result omits unrequested quantities. A zero entry represents a computed or
analytically known zero.

`GradientValue` matches the input shape. `Scalar` holds one derivative,
`MeshNodes` holds a vector of coordinate derivatives per node and `Values`
holds one derivative per array entry, such as a hinge coordinate.

## `Work`

Counters for the current call, zero on a cache hit: `unknowns`,
`operator_bytes`, `influence_evaluations`, `factorizations`, `primal_solves`,
`adjoint_solves`, `velocity_products`, `near_field_panels`, `moment_panels`,
`force_derivative_panels`, `trefftz_interactions`, `mach_interactions`,
`geometry_interactions`, `alpha_derivative_panels`, `beta_derivative_panels`.

Use the counters to identify the operations performed by a request. For timing
measurements, see [Tuning Performance](../guide/performance.md).

[`analysis` rustdoc](https://docs.rs/zephyr-vlm/latest/zephyr_vlm/analysis/index.html)
