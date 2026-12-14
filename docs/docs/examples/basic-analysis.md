---
sidebar_position: 1
---

import Tabs from "@theme/Tabs";
import TabItem from "@theme/TabItem";
import Figure from "@site/src/components/figures/Figure";
import { BasicLatticeFigure, BasicSweepFigure, BasicSpanLoadingFigure } from "@site/src/components/figures/BasicAnalysis";

# Basic Analysis

Sweep a rectangular wing through six angles of attack and compute lift,
induced drag and span efficiency with a single matrix factorization.

## Running it

<Tabs groupId="language" queryString>
<TabItem value="python" label="Python">

Follow the [Python setup
instructions](../getting-started/installation.md#python-and-philote). Start
the VLM server from the repository root and run the script in a second
terminal.

```bash
cargo run --release --features philote --example philote_vlm_server
```

```bash
python examples/basic_analysis.py
```

Restart the server before running another example. The first client fixes the
configuration at setup.

</TabItem>
<TabItem value="rust" label="Rust">

```bash
cargo run --example basic_analysis
```

</TabItem>
</Tabs>

## Implementation {#what-it-does}

<Tabs groupId="language" queryString>
<TabItem value="python" label="Python">

```python title="examples/basic_analysis.py"
import argparse

import grpc
import numpy as np
import philote_mdo.general as pm

NX, NY = 6, 20  # chordwise and spanwise panels
CHORD, SPAN = 1.0, 10.0


def wing_nodes():
    """A flat rectangular wing from y = -5 to y = 5, nodes in (i, j) order."""
    x = np.linspace(0.0, CHORD, NX + 1)
    y = np.linspace(-SPAN / 2, SPAN / 2, NY + 1)
    X, Y = np.meshgrid(x, y, indexing="ij")
    return np.stack([X, Y, np.zeros_like(X)], axis=-1).ravel()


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
            # Lift, far-field induced drag and span efficiency, and nothing else.
            "analysis_outputs": "CL,CDi,e",
        }
    )
    vlm.run_setup()
    vlm.get_variable_definitions()

    inputs = {
        "Wing": wing_nodes(),
        "reference_area": np.array([CHORD * SPAN]),
        "reference_chord": np.array([CHORD]),
        "reference_span": np.array([SPAN]),
        "moment_ref_x": np.array([0.25]),
        "moment_ref_y": np.array([0.0]),
        "moment_ref_z": np.array([0.0]),
        "dynamic_pressure": np.array([1.0]),
        "mach": np.array([0.0]),
        "beta": np.array([0.0]),
        "roll_rate": np.array([0.0]),
        "pitch_rate": np.array([0.0]),
        "yaw_rate": np.array([0.0]),
    }

    # The server keeps the factorized lattice between calls: only alpha
    # changes, so the sweep pays for one assembly and one factorization.
    print("alpha_deg,CL,CDi,e")
    for alpha_degrees in [-2.0, 0.0, 2.0, 4.0, 6.0, 8.0]:
        inputs["alpha"] = np.array([np.radians(alpha_degrees)])
        out = vlm.run_compute(inputs)
        cl, cdi, e = out["CL"][0], out["CDi"][0], out["e"][0]
        print(f"{alpha_degrees:.1f},{cl:.6f},{cdi:.6f},{e:.4f}")


if __name__ == "__main__":
    main()
```

The script builds the wing as a grid of nodes, `(nx + 1) × (ny + 1)` points in
`(i, j)` order with `i` running chordwise, and hands it to the discipline as the
input named after the surface. The options say how to read that array — one
surface called `Wing`, 6 by 20 panels — and `analysis_outputs` asks for exactly
the three numbers the table needs.

</TabItem>
<TabItem value="rust" label="Rust">

```rust title="examples/basic_analysis.rs"
use zephyr_vlm::aero::ForceCalculator;
use zephyr_vlm::core::{DEGREES_TO_RADIANS, SpacingType, Vec3};
use zephyr_vlm::geometry::{Aircraft, Section, Surface};
use zephyr_vlm::solver::{FlightCondition, VortexLatticeSolver};

fn main() -> zephyr_vlm::Result<()> {
    let mut wing = Surface::new("Wing");
    wing.set_chordwise_panel_count(6);
    wing.set_spanwise_panel_count(20);
    wing.set_chordwise_spacing(SpacingType::Uniform);
    wing.set_spanwise_spacing(SpacingType::Uniform);
    wing.add_section(Section::new(Vec3::new(0.0, -5.0, 0.0), 1.0, 0.0));
    wing.add_section(Section::new(Vec3::new(0.0, 5.0, 0.0), 1.0, 0.0));

    let mut aircraft = Aircraft::new("Rectangular wing");
    aircraft.set_reference_area(10.0);
    aircraft.set_reference_chord(1.0);
    aircraft.set_reference_span(10.0);
    aircraft.set_moment_reference_point(Vec3::new(0.25, 0.0, 0.0));
    aircraft.add_surface(wing);

    let mut solver = VortexLatticeSolver::new();
    solver.set_aircraft(&aircraft)?;
    println!("alpha_deg,CL,CDi,e");
    for alpha_degrees in [-2.0_f64, 0.0, 2.0, 4.0, 6.0, 8.0] {
        let condition = FlightCondition {
            alpha: alpha_degrees * DEGREES_TO_RADIANS,
            ..FlightCondition::default()
        };
        let solution = solver.solve(&condition)?;
        let result = ForceCalculator::new().compute_for_aircraft(
            &aircraft,
            solver.mesh(),
            &solution,
            &condition,
        );
        println!(
            "{alpha_degrees:.1},{:.6},{:.6},{:.4}",
            result.coefficients.lift, result.far_field_induced_drag, result.span_efficiency
        );
    }
    Ok(())
}
```

The wing is two `Section`s, at $y = -5$ and $y = 5$; the lattice is generated
from them, with uniform spacing so that it is the same lattice the Python
script sends. Without the two `set_*_spacing` calls a `Surface` is cosine
spaced in both directions.

</TabItem>
</Tabs>

The unit-chord wing extends from $y = -5$ to $y = 5$, so its span and
reference area are both 10. Six chordwise panels in each of 20 strips give 120
horseshoe vortices. Moments are taken about the quarter chord.

<Figure number={1} caption={<>Starboard half of the rectangular wing's lattice: unit chord, AR 10, 6 chordwise × 20 spanwise uniform panels over the full span. The port half is its mirror image.</>}>
  <BasicLatticeFigure />
</Figure>

Both programs write the same CSV table to standard output.

## Reusing the factorization {#the-part-worth-copying}

Angle of attack changes only the right-hand side of the circulation equation.
All six operating points share the lattice, influence operators and LU
factors.

In Python, the server caches the `analysis_*` calculation while the nodes and
reference quantities remain fixed. In Rust, create one `VortexLatticeSolver`
before the loop. [Solver Workflow](../guide/solver-workflow.md) lists the
inputs that invalidate each part of the cache.

## Induced drag and span efficiency {#reading-the-numbers}

`CDi` (`far_field_induced_drag` in Rust) is the Trefftz-plane estimate of
induced drag. Here the 20 uniform strips slightly underestimate drag, giving a
span efficiency just above unity.

Compare the result with the elliptical loading limit
$C_L^2/(\pi\,\mathrm{AR})$ (`AerodynamicResults::ideal_induced_drag()` in
Rust). Refine the spanwise mesh before interpreting small differences from
that limit.

<Figure number={2} caption={<>Alpha sweep from −2° to 8°. Left: <i>C</i><sub>L</sub>, linear with a slope of about 5.0 rad⁻¹. Right: Trefftz-plane <i>C</i><sub>Di</sub> against <i>C</i><sub>L</sub>, with <i>C</i><sub>L</sub>²/π<i>AR</i> dashed. The span efficiency is 1.008 at every angle. A rectangular planform cannot physically exceed 1, so the excess is the discretization error of 20 uniform strips.</>}>
  <BasicSweepFigure />
</Figure>

## Variations

- **Taper and twist**: in Python, move the trailing-edge nodes — the chord and
  the twist are the node positions. In Rust, change the tip section's chord and
  twist; twist there is in degrees.
- **A half model**: give the surface `"surface_y_duplicated": "true"` (Rust:
  `set_y_duplicate(0.0)`) and describe only $y \ge 0$. The lattice is the same
  size; what changes is that the symmetry accelerations in
  [Tuning Performance](../guide/performance.md) become available.
- **Spanwise loading**: add `"panel_outputs": True` to the options, and the
  discipline adds `Wing_span_loading`, the strip loading
  $c\,c_n$, one value per strip. In Rust, read
  `results.surface_loads[0].strip_loads` and plot `normal_span_loading` against
  the strip's `quarter_chord_position.y`. Figure 3 is that plot at 6°.
- **Camber** (Rust): `root.set_airfoil(Airfoil::naca4(2412, 61)?)`. Expect a
  nonzero $C_L$ at zero alpha. Through Philote, camber is node geometry like
  everything else.

<Figure number={3} caption={<>Span loading at <i>α</i> = 6° against the elliptic loading of equal lift. The rectangular planform loads its tips more heavily than the elliptic distribution does.</>}>
  <BasicSpanLoadingFigure />
</Figure>
