---
sidebar_position: 2
---

import Tabs from "@theme/Tabs";
import TabItem from "@theme/TabItem";
import Figure from "@site/src/components/figures/Figure";
import { TrimAircraftFigure, TrimSolutionFigure, TrimLoadingFigure } from "@site/src/components/figures/TrimFlight";

# Trim Flight

Solve for the angle of attack that gives a wing–tail aircraft a lift
coefficient of 0.5. Then add elevator deflection as a second unknown to
balance the pitching moment.

## Running it

<Tabs groupId="language" queryString>
<TabItem value="python" label="Python">

Start a fresh VLM server. Run the Python script in a second terminal.

```bash
cargo run --release --features philote --example philote_vlm_server
```

```bash
python examples/trim_flight.py
```

</TabItem>
<TabItem value="rust" label="Rust">

```bash
cargo run --example trim_flight
```

</TabItem>
</Tabs>

## Implementation {#what-it-does}

<Tabs groupId="language" queryString>
<TabItem value="python" label="Python">

```python title="examples/trim_flight.py"
import argparse

import grpc
import numpy as np
import philote_mdo.general as pm


def surface_nodes(nx, ny, x_le, halfspan, root_chord, tip_chord):
    """A flat surface with an unswept leading edge, tapered linearly from the
    root chord at y = 0 to the tip chord at each tip, nodes in (i, j) order."""
    y = np.linspace(-halfspan, halfspan, ny + 1)
    xi = np.linspace(0.0, 1.0, nx + 1)
    chord = root_chord + (tip_chord - root_chord) * np.abs(y) / halfspan
    x = x_le + np.outer(xi, chord)
    return np.stack([x, np.broadcast_to(y, x.shape), np.zeros_like(x)], axis=-1).ravel()


def scalars(**values):
    return {name: np.array([float(value)]) for name, value in values.items()}


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--server", default="localhost:50051")
    args = parser.parse_args()

    vlm = pm.ExplicitClient(channel=grpc.insecure_channel(args.server))
    vlm.send_options(
        {
            "num_surfaces": 2,
            "surface_names": "Wing,Tail",
            "surface_nx": "5,3",
            "surface_ny": "16,8",
            # Solve alpha so that CL equals the trim_target_CL input.
            "trim": {"variables": ["alpha"], "balances": [{"quantity": "CL"}]},
        }
    )
    vlm.run_setup()
    vlm.get_variable_definitions()

    inputs = {
        "Wing": surface_nodes(5, 16, 0.0, 5.0, 1.5, 1.5),
        "Tail": surface_nodes(3, 8, 4.0, 1.5, 0.6, 0.4),
        **scalars(
            reference_area=15.0,
            reference_chord=1.5,
            reference_span=10.0,
            moment_ref_x=0.375,
            moment_ref_y=0.0,
            moment_ref_z=0.0,
            dynamic_pressure=1.0,
            mach=0.0,
            beta=0.0,
            roll_rate=0.0,
            pitch_rate=0.0,
            yaw_rate=0.0,
            trim_target_CL=0.5,
        ),
    }
    out = vlm.run_compute(inputs)
    print(f"alpha: {np.degrees(out['alpha'][0]):.4f} deg")
    print(f"CL: {out['CL'][0]:.6f}")
    print(f"Cm: {out['Cm'][0]:.6f}")


if __name__ == "__main__":
    main()
```

Each name in `trim.variables` becomes a solved output. Each entry in
`balances` adds a target input. Here the script supplies `trim_target_CL` and
reads back `alpha`.

</TabItem>
<TabItem value="rust" label="Rust">

```rust title="examples/trim_flight.rs"
use zephyr_vlm::core::{SpacingType, Vec3};
use zephyr_vlm::geometry::{Aircraft, Section, Surface};
use zephyr_vlm::solver::VortexLatticeSolver;
use zephyr_vlm::trim::{TrimPresets, TrimSolver};

fn main() -> zephyr_vlm::Result<()> {
    let mut wing = Surface::new("Wing");
    wing.set_chordwise_panel_count(5);
    wing.set_spanwise_panel_count(16);
    wing.set_chordwise_spacing(SpacingType::Uniform);
    wing.set_spanwise_spacing(SpacingType::Uniform);
    wing.add_section(Section::new(Vec3::new(0.0, -5.0, 0.0), 1.5, 0.0));
    wing.add_section(Section::new(Vec3::new(0.0, 5.0, 0.0), 1.5, 0.0));

    let mut tail = Surface::new("Horizontal tail");
    tail.set_chordwise_panel_count(3);
    tail.set_spanwise_panel_count(8);
    tail.set_chordwise_spacing(SpacingType::Uniform);
    tail.set_spanwise_spacing(SpacingType::Uniform);
    tail.add_section(Section::new(Vec3::new(4.0, -1.5, 0.0), 0.4, 0.0));
    tail.add_section(Section::new(Vec3::new(4.0, 0.0, 0.0), 0.6, 0.0));
    tail.add_section(Section::new(Vec3::new(4.0, 1.5, 0.0), 0.4, 0.0));

    let mut aircraft = Aircraft::new("Wing-tail trim example");
    aircraft.set_reference_area(15.0);
    aircraft.set_reference_chord(1.5);
    aircraft.set_reference_span(10.0);
    aircraft.set_moment_reference_point(Vec3::new(0.375, 0.0, 0.0));
    aircraft.add_surface(wing);
    aircraft.add_surface(tail);

    let mut solver = VortexLatticeSolver::new();
    solver.set_aircraft(&aircraft)?;
    let result = TrimSolver::new().solve(
        &aircraft,
        &mut solver,
        &TrimPresets::level_flight(0.5),
        None,
    );
    println!("status: {:?}", result.status);
    println!("alpha: {:.4} deg", result.state.alpha.to_degrees());
    println!("CL: {:.6}", result.aerodynamic_results.coefficients.lift);
    println!("residual: {:.3e}", result.residual_norm);
    Ok(())
}
```

`TrimPresets::level_flight(0.5)` is a one-equation problem: solve alpha for
$C_L = 0.5$, with sideslip and all three rates held at zero. The last argument
of `solve` is an optional initial guess; `None` starts from zero.

</TabItem>
</Tabs>

<Figure number={1} caption={<>Wing–tail configuration: a rectangular 10 m × 1.5 m wing and, 4 m aft, a 3 m tail tapering from a 0.6 m root chord to 0.4 m tips. Moment reference at <i>x</i> = 0.375 m.</>}>
  <TrimAircraftFigure />
</Figure>

Both versions reach $C_L = 0.5$ at $\alpha = 5.9525^\circ$. The undeflected
tail contributes to lift and pitching moment, but the solver imposes no moment
constraint.

<Figure number={2} caption={<>One-equation trim for <i>C</i><sub>L</sub> = 0.5. Left: <i>C</i><sub>L</sub>(<i>α</i>) crosses the target at <i>α</i> = 5.95°. Right: <i>C</i><sub>m</sub>(<i>α</i>), which is −0.069 at that angle. Pitch is not a trim equation here; balancing it needs the elevator as a second unknown.</>}>
  <TrimSolutionFigure />
</Figure>

## Checking the result

<Tabs groupId="language" queryString>
<TabItem value="python" label="Python">

If trim fails, `run_compute` raises `PhiloteServerError` with the solver's
diagnostic. A successful call returns the converged state.

</TabItem>
<TabItem value="rust" label="Rust">

Check `status` before using the results. `TrimResult` retains the last iterate
even if the solver failed to converge, so the reported angle can still have a
large lift residual.

```rust
if result.status != TrimStatus::Converged {
    eprintln!("trim failed: {} ({:?})", result.diagnostic, result.status);
}
```

After convergence, use `TrimResult` to access the aerodynamic loads and
stability derivatives at the trimmed condition.

</TabItem>
</Tabs>

<Figure number={3} caption={<>Span loading at the trimmed state. The wing carries nearly all the lift; the undeflected tail's loading peaks at the root at about a fifth of the wing's.</>}>
  <TrimLoadingFigure />
</Figure>

## Adding the elevator

To enforce both $C_L = 0.5$ and $C_m = 0$, solve for elevator deflection and
angle of attack together.

<Tabs groupId="language" queryString>
<TabItem value="python" label="Python">

```python
vlm.send_options(
    {
        "num_surfaces": 2,
        "surface_names": "Wing,Tail",
        "surface_nx": "5,3",
        "surface_ny": "16,8",
        # Hinged 2.1 of 3 chordwise panels back, along the whole tail.
        "controls": [
            {
                "surface": "Tail",
                "name": "elevator",
                "span_start": 0,
                "span_end": 8,
                "hinge": 2.1,
            }
        ],
        "trim": {
            "variables": ["alpha", "control_elevator"],
            "balances": [{"quantity": "CL"}, {"quantity": "Cm"}],
        },
    }
)
```

Add `trim_target_Cm=0.0` to the inputs. Convert the returned `alpha`
and `control_elevator` from radians to degrees. The trimmed angle of attack
is 6.3284° and the elevator deflection is −6.3112°.

</TabItem>
<TabItem value="rust" label="Rust">

```rust
let mut port_tip = Section::new(Vec3::new(4.0, -1.5, 0.0), 0.4, 0.0);
let mut root = Section::new(Vec3::new(4.0, 0.0, 0.0), 0.6, 0.0);
let mut starboard_tip = Section::new(Vec3::new(4.0, 1.5, 0.0), 0.4, 0.0);

let elevator = ControlSurfaceDefinition {
    name: "elevator".into(),
    hinge_x_fraction: 0.7,
    hinge_vector: Vec3::zeros(),
    sign: 1.0,
    gain: 1.0,
};
// Every section bounding a deflected interval needs the definition.
port_tip.add_control_surface(elevator.clone());
root.add_control_surface(elevator.clone());
starboard_tip.add_control_surface(elevator);

let constraints = TrimPresets::level_trimmed_flight(0.5, "elevator");
```

Add all three sections to the tail in spanwise order. Each interval responds
only if both bounding sections define the elevator. See [Control
Surfaces](../guide/control-surfaces.md).

</TabItem>
</Tabs>

## Two trim solvers

The discipline uses `MeshTrimSolver` for coefficient targets and dimensional
balances with prescribed external loads. Its partials include the response of
the converged trim. See [Mesh Trim](./mesh-trim.md).

The Rust example uses `TrimSolver`, which solves coefficient targets on a
section model and reports a trimmed state with no sensitivities. See
[Trim](../guide/trim.md) for both.
