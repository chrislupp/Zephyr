---
sidebar_position: 3
---

import Tabs from "@theme/Tabs";
import TabItem from "@theme/TabItem";
import Figure from "@site/src/components/figures/Figure";
import { StabilityWingFigure, StabilityEigenFigure } from "@site/src/components/figures/StabilityModes";

# Stability Modes

Stability derivatives from a solved wing, the neutral point they imply, and the
longitudinal eigenproblem they feed.

## Running it

<Tabs groupId="language" queryString>
<TabItem value="python" label="Python">

Start a fresh VLM discipline server, then run the script in a second terminal:

```bash
cargo run --release --features philote --example philote_vlm_server
```

```bash
python examples/stability_analysis.py
```

</TabItem>
<TabItem value="rust" label="Rust">

```bash
cargo run --example stability_analysis
```

</TabItem>
</Tabs>

## What it does

<Tabs groupId="language" queryString>
<TabItem value="python" label="Python">

```python title="examples/stability_analysis.py"
import argparse

import grpc
import numpy as np
import philote_mdo.general as pm

NX, NY = 4, 12
CHORD, SPAN = 1.2, 8.0
MOMENT_REF_X = 0.3
AIRSPEED, DENSITY = 50.0, 1.225


def wing_nodes():
    x = np.linspace(0.0, CHORD, NX + 1)
    y = np.linspace(-SPAN / 2, SPAN / 2, NY + 1)
    X, Y = np.meshgrid(x, y, indexing="ij")
    return np.stack([X, Y, np.zeros_like(X)], axis=-1).ravel()


def scalars(**values):
    return {name: np.array([float(value)]) for name, value in values.items()}


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--server", default="localhost:50051")
    args = parser.parse_args()

    vlm = pm.ExplicitClient(channel=grpc.insecure_channel(args.server))
    vlm.send_options(
        {
            "surface_names": "Wing",
            "surface_nx": str(NX),
            "surface_ny": str(NY),
            # The conventional derivative report, and the mode eigenvalues.
            "stability_outputs": True,
            "dynamic_modes": True,
        }
    )
    vlm.run_setup()
    vlm.get_variable_definitions()
    vlm.get_partials_definitions()

    inputs = {
        "Wing": wing_nodes(),
        **scalars(
            reference_area=CHORD * SPAN,
            reference_chord=CHORD,
            reference_span=SPAN,
            moment_ref_x=MOMENT_REF_X,
            moment_ref_y=0.0,
            moment_ref_z=0.0,
            dynamic_pressure=0.5 * DENSITY * AIRSPEED**2,
            mach=0.0,
            alpha=np.radians(4.0),
            beta=0.0,
            roll_rate=0.0,
            pitch_rate=0.0,
            yaw_rate=0.0,
            # What the modes need beyond the aerodynamics. The centre of
            # gravity is the moment reference point.
            mass=900.0,
            inertia_xx=800.0,
            inertia_yy=1400.0,
            inertia_zz=1900.0,
            air_density=DENSITY,
            gravity=9.81,
            pitch_attitude=0.0,
        ),
    }
    out = vlm.run_compute(inputs)
    d = vlm.run_compute_partials(inputs)

    def derivative(output, wrt):
        return d[output, wrt].item()

    cl_alpha = derivative("CL", "alpha")
    cm_alpha = derivative("Cm", "alpha")
    print(f"CL       = {out['CL'][0]:.5f}")
    print(f"CL_alpha = {cl_alpha:.5f} /rad")
    print(f"Cm_alpha = {cm_alpha:.5f} /rad")
    print(f"Cl_p     = {derivative('Cl', 'roll_rate'):.5f}")

    # Moving the moment reference to the neutral point zeroes Cm_alpha.
    neutral_point = MOMENT_REF_X - cm_alpha / cl_alpha * CHORD
    print(f"neutral point x = {neutral_point:.4f} m")
    print(f"static margin   = {100 * (neutral_point - MOMENT_REF_X) / CHORD:.2f} % MAC")

    # The conventional report linearizes about the solved state, as AVL does.
    # Each array holds the derivatives of CL, CD, CY, Cl, Cm, Cn.
    by_alpha = out["stability_alpha"]
    print(f"linearized CL_alpha = {by_alpha[0]:.5f} /rad")
    print(f"linearized Cm_alpha = {by_alpha[4]:.5f} /rad")

    # The longitudinal eigenvalues, in 1/s. Both members of a conjugate pair
    # are returned; print the one with the positive imaginary part.
    real = out["longitudinal_eigenvalues_real"]
    imag = out["longitudinal_eigenvalues_imag"]
    for re, im in zip(real, imag):
        if im >= 0.0:
            zeta = -re / np.hypot(re, im)
            print(f"lambda={re:.5f}{im:+.5f}i, zeta={zeta:.3f}")


if __name__ == "__main__":
    main()
```

The first six lines need no stability-derivative call. The discipline's
partials are exact derivatives of all six coefficients with respect to every
input, so a stability derivative is simply a partial with respect to a
flight-condition input: `d["CL", "alpha"]` is $C_{L\alpha}$ and
`d["Cl", "roll_rate"]` is $C_{l_p}$. One `run_compute_partials` returns all of
them.

Two options add the rest. `stability_outputs` returns the conventional
derivative report as outputs, one array of six per angle and rate, and
`dynamic_modes` returns the eigenvalues of the rigid-body modes built from that
report. The modes need a mass, three inertias, the air density, gravity and the
pitch attitude, which become inputs.

It prints:

```text
CL       = 0.31839
CL_alpha = 4.54408 /rad
Cm_alpha = 0.03626 /rad
Cl_p     = -14.07283
neutral point x = 0.2904 m
static margin   = -0.80 % MAC
linearized CL_alpha = 4.55774 /rad
linearized Cm_alpha = 0.03643 /rad
lambda=-0.72136+1.11528i, zeta=0.543
lambda=-0.26766+0.00000i, zeta=1.000
lambda=0.28399+0.00000i, zeta=-1.000
```

</TabItem>
<TabItem value="rust" label="Rust">

```rust title="examples/stability_analysis.rs"
use zephyr_vlm::aero::StabilityDerivativeCalculator;
use zephyr_vlm::core::{DEGREES_TO_RADIANS, SpacingType, Vec3};
use zephyr_vlm::dynamics::{EigenmodeAnalysis, FlightState, MassProperties};
use zephyr_vlm::geometry::{Aircraft, Section, Surface};
use zephyr_vlm::solver::{FlightCondition, VortexLatticeSolver};

fn main() -> zephyr_vlm::Result<()> {
    let mut wing = Surface::new("Wing");
    wing.set_chordwise_panel_count(4);
    wing.set_spanwise_panel_count(12);
    wing.set_chordwise_spacing(SpacingType::Uniform);
    wing.set_spanwise_spacing(SpacingType::Uniform);
    wing.add_section(Section::new(Vec3::new(0.0, -4.0, 0.0), 1.2, 0.0));
    wing.add_section(Section::new(Vec3::new(0.0, 4.0, 0.0), 1.2, 0.0));
    let mut aircraft = Aircraft::new("Stability example");
    aircraft.set_reference_area(9.6);
    aircraft.set_reference_chord(1.2);
    aircraft.set_reference_span(8.0);
    aircraft.set_moment_reference_point(Vec3::new(0.3, 0.0, 0.0));
    aircraft.add_surface(wing);

    let condition = FlightCondition {
        alpha: 4.0 * DEGREES_TO_RADIANS,
        ..FlightCondition::default()
    };
    let mut solver = VortexLatticeSolver::new();
    solver.set_aircraft(&aircraft)?;
    let derivatives = StabilityDerivativeCalculator.compute(&aircraft, &mut solver, &condition)?;
    println!("CL_alpha = {:.5} /rad", derivatives.by_alpha.lift);
    println!("Cm_alpha = {:.5} /rad", derivatives.by_alpha.pitch);
    println!("Cl_p     = {:.5}", derivatives.by_roll_rate.roll);

    let mass = MassProperties {
        mass: 900.0,
        i_xx: 800.0,
        i_yy: 1_400.0,
        i_zz: 1_900.0,
        ..MassProperties::default()
    };
    let flight = FlightState {
        velocity: 50.0,
        ..FlightState::default()
    };
    let modes =
        EigenmodeAnalysis::new().analyze_longitudinal(&aircraft, &mass, &derivatives, &flight)?;
    for mode in modes.modes {
        println!(
            "{}: lambda={:.5}{:+.5}i, zeta={:.3}",
            mode.mode_type.name(),
            mode.eigenvalue.re,
            mode.eigenvalue.im,
            mode.damping_ratio()
        );
    }
    Ok(())
}
```

`StabilityDerivativeCalculator::compute` takes the solver mutably and solves for
itself if needed — but the solution it uses must match the condition you pass,
or it returns `ZephyrError::InvalidSolution`. Derivatives are grouped by input,
so `by_alpha.lift` is $C_{L\alpha}$ and `by_alpha.pitch` is $C_{m\alpha}$, and
`derivatives.static_margin` reports the static margin in reference chords.

It prints:

```text
CL_alpha = 4.55774 /rad
Cm_alpha = 0.03643 /rad
Cl_p     = -14.07283
Short Period: lambda=-0.72136+1.11528i, zeta=0.543
Unknown: lambda=-0.26766+0.00000i, zeta=1.000
Unknown: lambda=0.28399+0.00000i, zeta=-1.000
```

</TabItem>
</Tabs>

## Reading the derivatives

A wing-alone model at a moment reference ahead of the aerodynamic centre gives a
negative $C_{m\alpha}$ and therefore a positive static margin. This example puts
the moment reference at the quarter chord, a hair *behind* the neutral point, so
it reports a small positive $C_{m\alpha}$ of 0.036 per radian and a static
margin of −0.80 % of the chord.

<Figure number={1} caption={<>Wing planform, with the root chord enlarged around the moment reference (<i>x</i> = 0.3 m) and the neutral point (<i>x</i> = 0.290 m). The neutral point lies ahead of the reference: <i>C</i><sub>mα</sub> = +0.036 rad⁻¹, a static margin of −0.80 % of the chord.</>}>
  <StabilityWingFigure />
</Figure>

$C_{l_p}$ — roll damping — is negative for any sane wing. Its magnitude is the
quantity most sensitive to spanwise resolution here, because it is dominated by
the outboard strips.

There are two values of $C_{L\alpha}$ on this page, 4.54408 and 4.55774, 0.3 %
apart. They are different definitions, not a discrepancy. The discipline's
partial is the exact derivative of the $C_L$ it returns — a finite difference
of $C_L$ in alpha converges to 4.54408. `StabilityDerivativeCalculator`, which
is what the Rust example calls and what `stability_outputs` returns, builds its
derivatives the way AVL does, by combining the solver's unit responses at the
solved condition, and that linearization is not quite the derivative of the
reported coefficient. The two agree on $C_{l_p}$.

Use the partial wherever a gradient-based method consumes the derivative. The
linearized report is the conventional table, and it is what the mode analysis
is built on. The `stability_*` arrays have no partials of their own.

## The modes

Both versions feed the linearized derivatives, a mass and a flight state into
the longitudinal eigenproblem, and print the same three eigenvalues.

Through the discipline, `dynamic_modes` takes `mass`, `inertia_xx`,
`inertia_yy`, `inertia_zz`, `air_density`, `gravity` and `pitch_attitude` as
inputs. It has no airspeed input: the airspeed follows from the dynamic
pressure and the density, which is why the script sets the dynamic pressure to
$\tfrac12\rho V^2$ for 50 m/s. The centre of gravity is the moment reference
point. The eigenvalues come back as `longitudinal_eigenvalues_real` and
`longitudinal_eigenvalues_imag`, four values each with both members of a
conjugate pair, and the lateral ones as `lateral_eigenvalues_real` and
`lateral_eigenvalues_imag`.

In Rust, `EigenmodeAnalysis::analyze_longitudinal` takes a `MassProperties`
and a `FlightState`, and returns each mode with a name and a damping ratio as
well as its eigenvalue. The discipline returns eigenvalues only, so the script
computes the damping ratio itself.

This example is a **wing alone**. It has no tail, so it has no meaningful
pitch-rate damping, and the longitudinal modes it produces are illustrative
rather than physical. The point of that half of the example is the plumbing.

<Figure number={2} caption={<>Longitudinal eigenvalues of the wing-alone model: a short-period pair at −0.721 ± 1.115i (<i>ζ</i> = 0.54) and two real roots. The root at +0.28 s⁻¹ is the static divergence that the negative margin implies. Rust labels both real roots Unknown, because its classifier names only oscillatory longitudinal modes.</>}>
  <StabilityEigenFigure />
</Figure>

Separately, read the rate-derivative scaling note in
[Dynamic Modes](../guide/dynamic-modes.md) before taking an absolute frequency
from any model. `EigenmodeAnalysis` applies the conventional $b/2V$ and $c/2V$
factors to the rate derivatives, which is a different normalization from the one
the solver's raw rates use. Mode *signs*, and therefore stability conclusions,
are unaffected.

## Variations

- **Sideslip and yaw**: ask for `d["Cn", "beta"]` and `d["Cn", "yaw_rate"]` the
  same way. A flat wing alone has almost none; add a vertical fin as a second
  surface.
- **The rest of the report**: `stability_outputs` also returns
  `stability_beta`, the three `stability_*_rate` arrays, one
  `stability_control_<name>` per declared control, and the scalars
  `neutral_point_x` and `static_margin`.
- **Lateral modes**: read `lateral_eigenvalues_real` and
  `lateral_eigenvalues_imag`, or in Rust call `analyze_lateral`, which builds
  the $\beta$, $p$, $r$, $\phi$ system. Add a vertical fin, or the Dutch roll
  will be meaningless.
- **At a trimmed condition**: configure the discipline's `trim` option as
  well, and both options report at the trimmed state.
- **The full system** (Rust): `analyze_full` gives the 12-state matrix. It is
  block-decoupled by construction; there is no inertial or aerodynamic
  cross-coupling between the longitudinal and lateral blocks.
- **The matrix itself** (Rust): `longitudinal_matrix` and friends return the
  system without solving it, and `EigenmodeResults::system_matrix` is the exact
  matrix the reported eigenvalues came from — so you can modify it, add
  coupling, and solve it yourself.
- **Mass from a file** (Rust):
  `MassReader::read_path("aircraft.mass")?.total_properties()` gives a
  `MassProperties` with the parallel-axis transfer already done. See
  [AVL Input Files](../guide/avl-files.md).
