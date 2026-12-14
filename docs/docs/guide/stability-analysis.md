---
sidebar_position: 6
---

import Figure from "@site/src/components/figures/Figure";
import { DerivativeGroupingFigure, NeutralPointFigure } from "@site/src/components/figures/StabilityAnalysis";

# Stability and Control Derivatives

`StabilityDerivativeCalculator` reports how the six aerodynamic coefficients
vary with angle of attack, sideslip, body rates and named controls. It
combines the solver's six unit responses to compute angle and rate
derivatives.

```rust
use zephyr_vlm::aero::StabilityDerivativeCalculator;

solver.solve(condition)?;
let derivatives = StabilityDerivativeCalculator.compute(aircraft, solver, condition)?;

println!("CL_alpha = {:.5} /rad", derivatives.by_alpha.lift);
println!("Cm_alpha = {:.5} /rad", derivatives.by_alpha.pitch);
println!("Cn_beta  = {:.5} /rad", derivatives.by_beta.yaw);
println!("Cl_p     = {:.5}", derivatives.by_roll_rate.roll);
println!("neutral point x = {:.4}", derivatives.neutral_point_x);
println!("static margin   = {:.4}", derivatives.static_margin);
```

`compute` reuses the solution when the condition matches and the unit
responses are current. Otherwise it solves the requested condition before
evaluating the derivatives.

## Grouping

Each input has a `Coefficients` record with all six derivatives.

| Field | Derivative with respect to |
| --- | --- |
| `by_alpha` | angle of attack, per radian |
| `by_beta` | sideslip, per radian |
| `by_roll_rate`, `by_pitch_rate`, `by_yaw_rate` | the dimensionless body rates |
| `control_derivatives` | one `ControlDerivatives` per named command, per radian |

<Figure number={1} caption={<>Layout of the derivatives: each input is one row, a full <code>Coefficients</code>, and each column is one coefficient across all inputs. Highlighted: <code>by_alpha.lift</code> (<i>C</i><sub>Lα</sub>) and <code>by_beta.roll</code> (<i>C</i><sub>lβ</sub>). Each control adds a row through its <code>ControlDerivatives</code>.</>}>
    <DerivativeGroupingFigure />
</Figure>

For example, `derivatives.by_alpha.lift` gives $C_{L\alpha}$ and
`derivatives.by_beta.roll` gives $C_{l\beta}$. The fields `lift` and `roll`
distinguish $C_L$ from $C_l$.

`compute_body_axis` returns the same information as `BodyAxisDerivatives`:
force and moment **vectors** per input, in body axes, without the stability-axis
rotation and without the conventional roll and yaw sign flips.

## How the angle derivatives are formed

The unit responses are with respect to the freestream components, so the angle
derivatives come from the chain rule through

$$
\hat{\mathbf{V}}_\infty =
(\cos\alpha\cos\beta,\; \sin\beta,\; \sin\alpha\cos\beta)
$$

giving, for example, $\partial u/\partial\alpha = -\sin\alpha\cos\beta$ and
$\partial w/\partial\alpha = \cos\alpha\cos\beta$. The rate derivatives are the
rate unit responses directly.

The report uses the linearized force response with induced velocity held
fixed. For derivatives that include the induced-velocity response, use
`GradientCalculator` or `Analysis`. The underlying flow assumptions are
described in [Validity and Limits](./limitations.md).

## Neutral point and static margin

$$
x_{\text{np}} = x_{\text{ref}} - \frac{C_{m\alpha}}{C_{L\alpha}}\,c_{\text{ref}},
\qquad
\text{SM} = \frac{x_{\text{np}} - x_{\text{ref}}}{c_{\text{ref}}}
$$

<Figure number={2} caption={<>The lift increment due to <i>α</i> acts at the neutral point. With <i>x</i> aft, a neutral point behind the moment reference gives <i>C</i><sub>mα</sub> &lt; 0 and a positive static margin.</>}>
    <NeutralPointFigure />
</Figure>

Both are computed only when $|C_{L\alpha}|$ is above the comparison epsilon, and
are left at zero otherwise. With `x` aft, a neutral point behind the moment
reference point is a positive static margin.

## Control derivatives

One `ControlDerivatives` per command the lattice knows about, whether or not it
appears in the flight condition's deflection list:

| Field | Meaning |
| --- | --- |
| `name` | the command |
| `deflection` | the deflection it was evaluated at, summed over repeated entries |
| `gain` | linkage gain; unity when unconfigured |
| `coefficients` | coefficient derivatives per radian |
| `body_force` | body-axis force derivative |
| `hinge_moment` | **not computed** here; always zero. Use `analysis::Output::HingeMoment`, described in [Control Surfaces](./control-surfaces.md#hinge-moments) |

Each command's derivative comes from an analytical circulation derivative
(`VortexLatticeSolver::control_circulation_derivative`) through the same force
kernel, so it costs one triangular solve per command rather than a re-solve.

## Choosing a derivative interface {#the-other-route-to-the-same-numbers}

For optimization, choose a gradient interface according to the outputs you
need.

| Want | Use |
| --- | --- |
| A conventional derivative table for a report or an eigenmode analysis | `StabilityDerivativeCalculator` |
| A single output–input derivative pair | `analysis::Analysis` with a `GradientRequest` |
| Flight-condition derivatives including Mach and the moment reference point | `GradientCalculator::compute_flight_condition_gradients` |
| Derivatives with respect to geometry | `GradientCalculator`, section or mesh-node |

`FullGradients` includes derivatives with respect to angle of attack,
sideslip, all three rates, Mach number and the three coordinates of the
moment reference point. Use `OutputSelection` to restrict the calculation
to the outputs of interest, such as lift and pitching moment.

## Inputs to eigenmode analysis {#feeding-the-dynamics}

`EigenmodeAnalysis` takes `StabilityDerivatives`, `MassProperties` and a
`FlightState`. Before computing dimensional frequencies, check the rate
scaling in [Dynamic Modes](./dynamic-modes.md).

## Through Philote

Set `stability_outputs` to request one array of six derivatives for each
angle, rate and control, plus `neutral_point_x` and `static_margin`. With trim
enabled, the report describes the converged state. See [MDO
Integration](./mdo-integration.md#stability-derivatives-and-dynamic-modes) for
output names.

The report has no partials of its own. If an optimizer needs the gradient of a
force or moment coefficient, request that coefficient's partials directly.

Run [Stability Modes](../examples/stability-modes.md) with `python
examples/stability_analysis.py` or `cargo run --example stability_analysis`.
