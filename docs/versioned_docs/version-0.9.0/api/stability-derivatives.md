---
sidebar_position: 9
---

# StabilityDerivativeCalculator

`aero::StabilityDerivativeCalculator` reports the derivatives of all six
coefficients with respect to angle of attack, sideslip, the three body rates,
and every named control command — plus the neutral point and static margin.

Angle and rate derivatives are linear combinations of the six unit responses.
Once those responses are available, the calculation requires no additional
factorization.

```rust
use zephyr_vlm::aero::StabilityDerivativeCalculator;

solver.solve(condition)?;
let d = StabilityDerivativeCalculator.compute(aircraft, solver, condition)?;
println!("CL_alpha = {:.5} /rad", d.by_alpha.lift);
println!("static margin = {:.4}", d.static_margin);
```

`compute` reuses a matching solution with current unit responses. Otherwise it
solves the requested condition automatically.

## Methods

| Method | Returns |
| --- | --- |
| `compute` | `StabilityDerivatives`: stability-axis coefficient groups, controls, neutral point, static margin |
| `compute_body_axis` | `BodyAxisDerivatives`: body-axis force and moment **vectors** per input, without the stability-axis rotation and without the roll and yaw sign flips |

## `StabilityDerivatives`

Each input has a `Coefficients` record containing all six derivatives.

| Field | With respect to |
| --- | --- |
| `by_alpha`, `by_beta` | the flight angles, per radian |
| `by_roll_rate`, `by_pitch_rate`, `by_yaw_rate` | the dimensionless body rates |
| `control_derivatives` | one `ControlDerivatives` per named command, per radian |

For example, `by_alpha.lift` gives $C_{L\alpha}$ and `by_beta.roll` gives
$C_{l\beta}$.

The report also includes `is_valid`, the reference quantities, `velocity`, the
operating angles `alpha` and `beta`, the neutral point `neutral_point_x` and
the static margin `static_margin`.

$$
x_{\text{np}} = x_{\text{ref}} - \frac{C_{m\alpha}}{C_{L\alpha}}c_{\text{ref}},
\qquad
\text{SM} = \frac{x_{\text{np}} - x_{\text{ref}}}{c_{\text{ref}}}
$$

Both are left at zero when $|C_{L\alpha}|$ is below the comparison epsilon.

## `ControlDerivatives`

Each record includes the command `name`, its total `deflection` across
repeated entries, `gain` (default 1), `coefficients` and `body_force`. The
calculator leaves `hinge_moment` at zero. To compute hinge moments and their
derivatives, request [`Output::HingeMoment`](./analysis.md#output).

The report includes every named control, including those omitted from the
flight condition.

## Rate normalization

The rate derivatives are per unit of the solver's dimensionless rate, which is
an angular velocity against a unit freestream and one geometry length unit — not
the conventional $pb/2V$. `EigenmodeAnalysis` applies the conventional $b/2V$
and $c/2V$ factors when forming its dimensional system. Read the note in
[Dynamic Modes](../guide/dynamic-modes.md) before taking an absolute mode
frequency.

## When to use the gradient module instead

The stability report holds induced velocity fixed in the force linearization.
Use [GradientCalculator](./gradient-calculator.md) for coefficient derivatives
that include the induced-velocity response. It also supports Mach and
moment-reference coordinates as inputs. Use `OutputSelection` to limit the
calculation to the coefficients you need.

[`StabilityDerivativeCalculator` rustdoc](https://docs.rs/zephyr-vlm/latest/zephyr_vlm/aero/struct.StabilityDerivativeCalculator.html)
