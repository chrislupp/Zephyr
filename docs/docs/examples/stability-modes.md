---
sidebar_position: 3
---

import Tabs from "@theme/Tabs";
import TabItem from "@theme/TabItem";
import Figure from "@site/src/components/figures/Figure";
import { StabilityWingFigure, StabilityEigenFigure } from "@site/src/components/figures/StabilityModes";

# Stability Modes

Stability derivatives from a solved wing, the neutral point they imply, and — in
Rust — the longitudinal eigenproblem they feed.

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
        {"surface_names": "Wing", "surface_nx": str(NX), "surface_ny": str(NY)}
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
            dynamic_pressure=1.0,
            mach=0.0,
            alpha=np.radians(4.0),
            beta=0.0,
            roll_rate=0.0,
            pitch_rate=0.0,
            yaw_rate=0.0,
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


if __name__ == "__main__":
    main()
```

There is no stability-derivative call. The discipline's partials are exact
derivatives of all six coefficients with respect to every input, so a stability
derivative is simply a partial with respect to a flight-condition input:
`d["CL", "alpha"]` is $C_{L\alpha}$ and `d["Cl", "roll_rate"]` is $C_{l_p}$. One
`run_compute_partials` returns all of them.

It prints:

```text
CL       = 0.31839
CL_alpha = 4.54408 /rad
Cm_alpha = 0.03626 /rad
Cl_p     = -14.07283
neutral point x = 0.2904 m
static margin   = -0.80 % MAC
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

</TabItem>
</Tabs>

## Reading the derivatives

A wing-alone model at a moment reference ahead of the aerodynamic centre gives a
negative $C_{m\alpha}$ and therefore a positive static margin. This example puts
the moment reference at the quarter chord, a hair *behind* the neutral point, so
it reports a small positive $C_{m\alpha}$ of 0.036 per radian and a static
margin of −0.80 % of the chord.

<Figure number={1} caption="The wing the example solves, with its root chord magnified around the moment reference (0.3 m) and the neutral point the derivatives imply (0.290 m). The neutral point is ahead of the reference, so the static margin is negative.">
  <StabilityWingFigure />
</Figure>

$C_{l_p}$ — roll damping — is negative for any sane wing. Its magnitude is the
quantity most sensitive to spanwise resolution here, because it is dominated by
the outboard strips.

The two versions agree on $C_{l_p}$ and differ by 0.3 % in the alpha
derivatives: the Rust example prints $C_{L\alpha} = 4.55774$ where the
discipline reports 4.54408. They are different definitions, not a discrepancy.
The discipline's partial is the exact derivative of the $C_L$ it returns — a
finite difference of $C_L$ in alpha converges to 4.54408.
`StabilityDerivativeCalculator` builds its derivatives the way AVL does, by
combining the solver's unit responses at the solved condition, and that
linearization is not quite the derivative of the reported coefficient. Use the
discipline's value wherever a gradient-based method consumes it.

## The modes (Rust)

The eigenmode analysis is part of the Rust library's `dynamics` module, which
the Philote discipline does not expose. The Rust example feeds its derivatives,
a mass and a flight state into the longitudinal eigenproblem.

This example is a **wing alone**. It has no tail, so it has no meaningful
pitch-rate damping, and the longitudinal modes it produces are illustrative
rather than physical. The point of that half of the example is the plumbing.

<Figure number={2} caption="The longitudinal eigenvalues the Rust example prints, with the short-period pair drawn as both conjugates. The real root at +0.28 1/s is the negative static margin showing up as a divergence. The two real roots print as Unknown because the classifier names only oscillatory longitudinal modes.">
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
- **Lateral modes** (Rust): `analyze_lateral` builds the $\beta$, $p$, $r$,
  $\phi$ system. Add a vertical fin, or the Dutch roll will be meaningless.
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
