---
sidebar_position: 6
---

import Tabs from "@theme/Tabs";
import TabItem from "@theme/TabItem";
import Figure from "@site/src/components/figures/Figure";
import { MeshTrimSetupFigure, MeshTrimSweepFigure } from "@site/src/components/figures/MeshTrim";

# Mesh Trim

Solve for the angle of attack and elevator deflection that balance vertical
force and pitching moment on a deformed wing and tail. Then compute the
sensitivity of the trimmed solution to changes in the inputs.

## Running it

<Tabs groupId="language" queryString>
<TabItem value="python" label="Python">

Start a fresh VLM server. Run the Python script in a second terminal.

```bash
cargo run --release --features philote --example philote_vlm_server
```

```bash
python examples/mesh_trim.py
```

</TabItem>
<TabItem value="rust" label="Rust">

```bash
cargo run --example mesh_trim
```

</TabItem>
</Tabs>

## Implementation {#what-it-does}

<Tabs groupId="language" queryString>
<TabItem value="python" label="Python">

```python title="examples/mesh_trim.py"
import argparse

import grpc
import numpy as np
import philote_mdo.general as pm

NX, NY = 2, 3


def surface_nodes(x_le, halfspan, chord):
    """A half surface with a prescribed bending deflection z = 0.08 eta^2."""
    xi = np.linspace(0.0, 1.0, NX + 1)[:, None]
    eta = np.linspace(0.0, 1.0, NY + 1)[None, :]
    x = x_le + chord * xi + 0 * eta
    y = halfspan * eta + 0 * xi
    z = 0.08 * eta**2 + 0 * xi
    return np.stack([x, y, z], axis=-1).ravel()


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
            "surface_nx": f"{NX},{NX}",
            "surface_ny": f"{NY},{NY}",
            "surface_y_duplicated": "true,true",
            # A trailing-edge elevator across the whole tail, hinged at 1.2
            # chordwise panels from the leading edge.
            "controls": [
                {
                    "surface": "Tail",
                    "name": "elevator",
                    "span_start": 0,
                    "span_end": NY,
                    "hinge": 1.2,
                }
            ],
            "outputs": "CL,CD",
            "trim": {
                "variables": ["alpha", "control_elevator"],
                "balances": [
                    {"quantity": "Fz", "scale": 1000.0},
                    {"quantity": "My", "scale": 1000.0},
                ],
                "initial_guess": {"alpha": 0.03},
                "bounds": {"alpha": [-0.3, 0.3], "control_elevator": [-0.4, 0.4]},
            },
        }
    )
    vlm.run_setup()
    vlm.get_variable_definitions()
    vlm.get_partials_definitions()

    inputs = {
        "Wing": surface_nodes(0.0, 3.0, 1.0),
        "Tail": surface_nodes(3.0, 1.3, 0.65),
        **scalars(
            reference_area=7.0,
            reference_chord=0.9,
            reference_span=6.0,
            moment_ref_x=0.3,
            moment_ref_y=0.0,
            moment_ref_z=0.0,
            dynamic_pressure=650.0,
            mach=0.25,
            beta=0.0,
            roll_rate=0.0,
            pitch_rate=0.0,
            yaw_rate=0.0,
            # The prescribed external load; this case balances Fz and My only.
            external_Fx=0.0,
            external_Fy=0.0,
            external_Fz=-1200.0,
            external_Mx=0.0,
            external_My=0.0,
            external_Mz=0.0,
            trim_target_Fz=0.0,
            trim_target_My=0.0,
        ),
    }
    out = vlm.run_compute(inputs)
    d = vlm.run_compute_partials(inputs)
    alpha, elevator = out["alpha"].item(), out["control_elevator"].item()
    print(f"alpha = {alpha:.6f} rad, elevator = {elevator:.6f} rad")
    print(f"CL = {out['CL'].item():.6f}, CD = {out['CD'].item():.6f}")
    dcd_dq = d["CD", "dynamic_pressure"].item()
    print(f"dCD/d(dynamic_pressure) through trim = {dcd_dq:.9f} /Pa")
    print(f"dalpha/d(external_Fz) = {d['alpha', 'external_Fz'].item():.9f} rad/N")


if __name__ == "__main__":
    main()
```

It prints:

```text
alpha = 0.063839 rad, elevator = -0.057291 rad
CL = 0.264039, CD = 0.003692
dCD/d(dynamic_pressure) through trim = -0.000011392 /Pa
dalpha/d(external_Fz) = -0.000053491 rad/N
```

</TabItem>
<TabItem value="rust" label="Rust">

```rust title="examples/mesh_trim.rs"
use zephyr_vlm::{
    core::Vec3,
    geometry::{MeshControlSurface, MeshInput, SurfaceMesh},
    solver::FlightCondition,
    trim::{AeroQuantity, MeshTrimProblem, MeshTrimSolver, TrimBalance, TrimVariable},
};

fn main() -> zephyr_vlm::Result<()> {
    let mut mesh = MeshInput::default();
    for (name, xle, span, chord) in [("Wing", 0.0, 3.0, 1.0), ("Tail", 3.0, 1.3, 0.65)] {
        let mut surface = SurfaceMesh::new(name, 2, 3);
        surface.y_duplicated = true;
        for i in 0..=2 {
            for j in 0..=3 {
                let eta = j as f64 / 3.0;
                surface.set_node(
                    i,
                    j,
                    Vec3::new(xle + chord * i as f64 / 2.0, span * eta, 0.08 * eta * eta),
                )?;
            }
        }
        if name == "Tail" {
            surface.controls.push(MeshControlSurface::trailing_edge(
                "elevator",
                0..3,
                vec![1.2; 4],
            ));
        }
        mesh.surfaces.push(surface);
    }
    mesh.reference.area = 7.0;
    mesh.reference.chord = 0.9;
    mesh.reference.span = 6.0;
    mesh.reference.moment_reference_point = Vec3::new(0.3, 0.0, 0.0);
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
    // Prescribed external body-z load; this case enforces Fz and My only.
    let external = [0.0, 0.0, -1200.0, 0.0, 0.0, 0.0];
    let solution = MeshTrimSolver.solve(&mesh, &condition, &problem, &[0.0, 0.0], &external)?;
    let partials = solution.compute_partials(&mesh, &[AeroQuantity::CL, AeroQuantity::CD], true)?;
    println!(
        "alpha = {:.6} rad, elevator = {:.6} rad",
        solution.states[0], solution.states[1]
    );
    println!(
        "CL = {:.6}, CD = {:.6}",
        solution.values[0], solution.values[1]
    );
    println!(
        "physical balance residuals = {:?}",
        solution.diagnostics.residuals
    );
    println!(
        "dCD/d(dynamic_pressure) through trim = {:.9} /Pa",
        partials[&("CD".into(), "dynamic_pressure".into())][0]
    );
    println!(
        "dalpha/d(external_Fz) = {:.9} rad/N",
        partials[&("alpha".into(), "external_Fz".into())][0]
    );
    Ok(())
}
```

</TabItem>
</Tabs>

<Figure number={1} caption={<>Wing–tail trim. Left: the two mirrored meshes, with the elevator shaded aft of its hinge. Right: the balances in side view, <i>F</i><sub>z</sub> + <i>F</i><sub>z,ext</sub> = 0 with <i>F</i><sub>z,ext</sub> = −1200 N, and <i>M</i><sub>y</sub> = 0 about <i>x</i> = 0.3 m. Newton converges in three iterations to <i>α</i> = 0.0638 rad, <i>δ</i><sub>e</sub> = −0.0573 rad.</>}>
  <MeshTrimSetupFigure />
</Figure>

## The problem

Each surface is a mirrored half model with a quadratic dihedral term. The tail
carries the elevator. The two independent trim variables match the two balance
equations.

The discipline returns `alpha` and `control_elevator` as solved outputs.
Supply `trim_target_Fz`, `trim_target_My` and all six `external_*` loads. In
Rust, pass the `MeshTrimProblem`, targets and external-load array to
`MeshTrimSolver::solve`.

Each dimensional residual equals the aerodynamic load plus the external load
minus the target. With an external $F_z$ of $-1200$ N and a zero target, the
aerodynamic force must reach $+1200$ N. The two values of `1000.0` scale the
residuals in N and N·m, respectively.

Express external loads in body axes and take moments about the configured
reference point using the right-hand rule. The sign reversals for `Cl` and
`Cn` do not apply to `Mx` and `Mz`.

Airspeed, Mach number, dynamic pressure and body rates remain fixed. This case
enforces only two of the six equilibrium equations.

## Reading the result

If trim fails, `run_compute` raises an exception and `MeshTrimSolver::solve`
returns `Err`. Neither interface returns derivatives for an unconverged state.

In Rust, `solution.values` contains the six coefficients followed by the six
dimensional loads. Check `diagnostics.residuals` for the **unscaled** errors
in physical units. A small `diagnostics.singular_value_ratio` indicates that
the scaled Jacobian is close to singular.

## Derivatives through trim

Every partial the trimmed discipline reports includes the response of the
converged trim. In Rust, `MeshTrimSolution::compute_partials` returns the same
blocks.

At a fixed operating state, $C_D$ has zero direct derivative with respect to
dynamic pressure. At trim, changing dynamic pressure shifts the angle of
attack required to balance $F_z$. That change in angle of attack gives a
nonzero drag sensitivity.

Because the solved states are outputs, you can also request
$\partial\alpha/\partial F_{z,\text{external}}$.

<Figure number={2} caption={<>Trimmed <i>α</i> and <i>δ</i><sub>e</sub> against <i>F</i><sub>z,ext</sub>. Dots: thirteen independent re-trims. Dashed: the tangent at −1200 N from the reported partials, ∂<i>α</i>/∂<i>F</i><sub>z,ext</sub> = −5.35×10⁻⁵ rad/N and ∂<i>δ</i><sub>e</sub>/∂<i>F</i><sub>z,ext</sub> = 4.82×10⁻⁵ rad/N.</>}>
  <MeshTrimSweepFigure />
</Figure>

For fixed geometry, list the node inputs in `fixed_inputs` to skip their
derivatives. In Rust, pass `false` as the third argument to
`compute_partials`. For many inputs and few outputs,
`compute_partials_adjoint` can reduce the cost by using transpose solves.

## Variations

- **A trimmed induced drag**: add `CDi` or `e` to `outputs`. The far-field
  values are evaluated on the trimmed state and their partials carry the trim
  response, so a trimmed Trefftz-plane drag can be an objective.
- **A rate as the unknown**: `roll_rate`, `pitch_rate` and `yaw_rate` are trim
  variables like the angles. A `roll_rate` variable against a `Cl` balance
  finds the steady roll rate an aileron deflection produces.
- **Hinge moments and strip loads at trim**: `Ch_elevator` in `outputs` is the
  elevator's hinge moment at the trimmed deflection, and
  `"strip_loads": True` adds the trimmed strip forces and moments. Both have
  partials through the trim.
- **Half the unknowns**: this case is symmetric, so it can be trimmed on one
  semispan. Replace `outputs` with `analysis_outputs` and `analysis_gradients`,
  set `"analysis_mode": "half_wing"`, and the Newton iteration runs on the
  half-size system. In Rust that is `MeshTrimSolver::solve_selective` with
  `SolverMode::HalfWing`. See
  [Trim](../guide/trim.md#trim-on-one-semispan).

## Next

- [Trim](../guide/trim.md) for control mixers, the numerics, and what makes the
  mapping differentiable.
- [MDO Integration](../guide/mdo-integration.md) for every discipline option.
- [Trimmed Sizing](./philote-optimization.md) for an optimizer driving
  this trim.
