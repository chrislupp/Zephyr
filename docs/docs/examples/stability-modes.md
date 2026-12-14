---
sidebar_position: 3
---

import Tabs from "@theme/Tabs";
import TabItem from "@theme/TabItem";
import Figure from "@site/src/components/figures/Figure";
import { StabilityWingFigure, StabilityEigenFigure } from "@site/src/components/figures/StabilityModes";

# Stability Modes

Compute the wing's stability derivatives and neutral point, then combine the
derivatives with mass properties and a flight state to obtain the longitudinal
modes.

## Running it

<Tabs groupId="language" queryString>
<TabItem value="python" label="Python">

Start a fresh VLM server. Run the Python script in a second terminal.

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

## Implementation {#what-it-does}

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

One call to `run_compute_partials` returns the coefficient derivatives in the
first part of the output. For example, `d["CL", "alpha"]` gives the lift-curve
slope $C_{L\alpha}$ and `d["Cl", "roll_rate"]` gives the roll damping
derivative $C_{l_p}$.

Enable `stability_outputs` to obtain the linearized report, with six
coefficient derivatives per angle and rate. Enable `dynamic_modes` to compute
the rigid-body eigenvalues from that report. This adds inputs for mass, the
three moments of inertia, air density, gravity and pitch attitude.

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

`StabilityDerivativeCalculator::compute` reuses a matching solution or solves
the requested condition. Derivatives are grouped by input. For example,
`by_alpha.lift` is $C_{L\alpha}$ and `by_alpha.pitch` is $C_{m\alpha}$.
`derivatives.static_margin` gives the static margin in reference chords.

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

The quarter-chord moment reference lies slightly aft of the neutral point. The
resulting $C_{m\alpha}$ is +0.036 per radian, corresponding to a static margin
of −0.80 % of the reference chord.

<Figure number={1} caption={<>Wing planform, with the root chord enlarged around the moment reference (<i>x</i> = 0.3 m) and the neutral point (<i>x</i> = 0.290 m). The neutral point lies ahead of the reference: <i>C</i><sub>mα</sub> = +0.036 rad⁻¹, a static margin of −0.80 % of the chord.</>}>
  <StabilityWingFigure />
</Figure>

The negative $C_{l_p}$ indicates roll damping. The outboard strips contribute
most of the rolling moment, making this derivative particularly sensitive to
spanwise resolution.

The two values of $C_{L\alpha}$ differ by 0.3 %. The discipline's coefficient
partial, 4.54408, includes the induced-velocity response and agrees with
finite differences of the reported $C_L$. The stability report, 4.55774, uses
the linearized response with induced velocity held fixed. Both methods give
the same $C_{l_p}$ for this case.

Use the coefficient partials for optimization and the linearized report for
mode analysis. The `stability_*` arrays have no partials of their own.

## The modes

Both programs combine the linearized derivatives with mass properties and a
flight state. They print the two real longitudinal roots and the member of the
complex pair with positive imaginary part.

With `dynamic_modes` enabled, supply `mass`, `inertia_xx`, `inertia_yy`,
`inertia_zz`, `air_density`, `gravity` and `pitch_attitude`. The server
derives airspeed from dynamic pressure and density, so the script sets $q =
\tfrac12\rho V^2$ with $V = 50$ m/s. The moment reference point serves as the
centre of gravity.

`longitudinal_eigenvalues_real` and `longitudinal_eigenvalues_imag` contain
the real and imaginary parts of all four longitudinal roots, including both
members of the conjugate pair. The corresponding lateral arrays are
`lateral_eigenvalues_real` and `lateral_eigenvalues_imag`.

In Rust, `EigenmodeAnalysis::analyze_longitudinal` takes a `MassProperties`
and a `FlightState`, and returns each mode with a name and a damping ratio as
well as its eigenvalue. The discipline returns eigenvalues only, so the script
computes the damping ratio itself.

The model includes only the wing. Without a tail contribution to pitch
damping, these modes illustrate the eigenvalue calculation but cannot predict
the longitudinal response of a complete aircraft.

<Figure number={2} caption={<>Longitudinal eigenvalues of the wing-alone model: a short-period pair at −0.721 ± 1.115i (<i>ζ</i> = 0.54) and two real roots. The root at +0.28 s⁻¹ is the static divergence that the negative margin implies. Rust labels both real roots Unknown, because its classifier names only oscillatory longitudinal modes.</>}>
  <StabilityEigenFigure />
</Figure>

Check the [rate normalization](../guide/dynamic-modes.md) before interpreting
the eigenvalues. `EigenmodeAnalysis` uses the conventional $b/2V$ and $c/2V$
factors, while the solver normalizes rates using one geometry length unit.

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
