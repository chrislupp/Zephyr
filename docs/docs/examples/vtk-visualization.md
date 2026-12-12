---
sidebar_position: 4
---

import Tabs from "@theme/Tabs";
import TabItem from "@theme/TabItem";
import Figure from "@site/src/components/figures/Figure";
import { VtkProductsFigure, VtkSpanwiseFigure } from "@site/src/components/figures/VtkVisualization";

# VTK Visualization

A solved wing written to VTK files for ParaView or VisIt, with no system VTK
library involved.

## Running it

<Tabs groupId="language" queryString>
<TabItem value="python" label="Python">

Start a fresh VLM discipline server, then run the script in a second terminal:

```bash
cargo run --release --features philote --example philote_vlm_server
```

```bash
python examples/vtk_visualization.py vtk_output
```

</TabItem>
<TabItem value="rust" label="Rust">

```bash
cargo run --example vtk_visualization -- vtk_output
```

</TabItem>
</Tabs>

The argument is the output directory and defaults to `vtk_output`.

## What it writes

<Tabs groupId="language" queryString>
<TabItem value="python" label="Python">

One file, `surface_mesh.vtk`: the panel mesh of both halves as legacy-format
polydata, with two per-panel arrays.

| Array | Contents |
| --- | --- |
| `Circulation` | the solver's panel circulation |
| `SpanLoading` | the strip loading $c\,c_n$, repeated on each panel of the strip |

The legacy format is plain text and needs no library to write; ParaView, VisIt
and every VTK reader open it.

</TabItem>
<TabItem value="rust" label="Rust">

Four VTK XML products:

| File | Format | Contents |
| --- | --- | --- |
| `surface_mesh.vtu` | unstructured grid | the panel mesh with per-cell fields |
| `spanwise_loads.vtp` | polydata | the spanwise load distribution as lines |
| `wake.vtp` | polydata | trailing wake lines |
| `velocity_field.vtp` | polydata | induced velocity at the panel points |

`VtkExporter::export_all` writes all four into a directory it creates. The
individual `export_surface_mesh`, `export_spanwise_loads`, `export_wake`, and
`export_velocity_field` functions take a file path each.

Every export is written to a temporary sibling file and renamed only after
serialization succeeds, so a failed export never leaves a half-written file for
ParaView to choke on.

</TabItem>
</Tabs>

## What it does

<Tabs groupId="language" queryString>
<TabItem value="python" label="Python">

```python title="examples/vtk_visualization.py"
import argparse
from pathlib import Path

import grpc
import numpy as np
import philote_mdo.general as pm

NX, NY = 6, 16


def section(le, chord, twist_degrees):
    """A section's leading and trailing edge. Positive twist is nose up."""
    twist = np.radians(twist_degrees)
    le = np.array(le, dtype=float)
    return le, le + chord * np.array([np.cos(twist), 0.0, -np.sin(twist)])


def wing_nodes():
    """A tapered, swept half wing, twisted from 2 deg at the root to -1 deg at the tip.

    The surface is ruled: leading and trailing edges run straight from root to
    tip, which is how a section-based wing lofts between two sections.
    """
    root_le, root_te = section([0.0, 0.0, 0.0], 1.0, 2.0)
    tip_le, tip_te = section([0.25, 5.0, 0.0], 0.5, -1.0)
    eta = np.linspace(0.0, 1.0, NY + 1)[None, :, None]
    xi = np.linspace(0.0, 1.0, NX + 1)[:, None, None]
    le = root_le + eta * (tip_le - root_le)
    te = root_te + eta * (tip_te - root_te)
    return le + xi * (te - le)


def write_vtk(path, nodes, cell_data):
    """A structured quad surface as legacy VTK polydata, with per-panel data."""
    nx, ny = nodes.shape[0] - 1, nodes.shape[1] - 1
    index = np.arange((nx + 1) * (ny + 1)).reshape(nx + 1, ny + 1)
    quads = [
        (index[i, j], index[i + 1, j], index[i + 1, j + 1], index[i, j + 1])
        for i in range(nx)
        for j in range(ny)
    ]
    lines = [
        "# vtk DataFile Version 3.0",
        "Zephyr VLM solution",
        "ASCII",
        "DATASET POLYDATA",
    ]
    lines.append(f"POINTS {len(index.flat)} double")
    lines += [f"{x:.9g} {y:.9g} {z:.9g}" for x, y, z in nodes.reshape(-1, 3)]
    lines.append(f"POLYGONS {len(quads)} {5 * len(quads)}")
    lines += ["4 " + " ".join(map(str, quad)) for quad in quads]
    lines.append(f"CELL_DATA {len(quads)}")
    for name, values in cell_data.items():
        lines += [f"SCALARS {name} double 1", "LOOKUP_TABLE default"]
        lines += [f"{value:.9g}" for value in values.ravel()]
    path.write_text("\n".join(lines) + "\n")


def scalars(**values):
    return {name: np.array([float(value)]) for name, value in values.items()}


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("output", nargs="?", type=Path, default=Path("vtk_output"))
    parser.add_argument("--server", default="localhost:50051")
    args = parser.parse_args()

    vlm = pm.ExplicitClient(channel=grpc.insecure_channel(args.server))
    vlm.send_options(
        {
            "surface_names": "Wing",
            "surface_nx": str(NX),
            "surface_ny": str(NY),
            "surface_y_duplicated": "true",
            "panel_outputs": True,
        }
    )
    vlm.run_setup()
    vlm.get_variable_definitions()

    nodes = wing_nodes()
    inputs = {
        "Wing": nodes.ravel(),
        **scalars(
            reference_area=7.5,
            reference_chord=0.75,
            reference_span=10.0,
            moment_ref_x=0.0,
            moment_ref_y=0.0,
            moment_ref_z=0.0,
            dynamic_pressure=1.0,
            mach=0.0,
            alpha=np.radians(5.0),
            beta=0.0,
            roll_rate=0.0,
            pitch_rate=0.0,
            yaw_rate=0.0,
        ),
    }
    out = vlm.run_compute(inputs)
    circulation = out["Wing_circulation"].reshape(NX, NY)
    span_loading = np.broadcast_to(out["Wing_span_loading"], (NX, NY))

    # The discipline reports the half the nodes describe. Mirror it, reversing
    # the spanwise order so the panels stay in (i, j) order from tip to tip.
    port = nodes[:, ::-1] * np.array([1.0, -1.0, 1.0])
    full = np.concatenate([port[:, :-1], nodes], axis=1)
    args.output.mkdir(parents=True, exist_ok=True)
    path = args.output / "surface_mesh.vtk"
    write_vtk(
        path,
        full,
        {
            "Circulation": np.concatenate([circulation[:, ::-1], circulation], axis=1),
            "SpanLoading": np.concatenate(
                [span_loading[:, ::-1], span_loading], axis=1
            ),
        },
    )
    print(f"CL = {out['CL'].item():.6f}")
    print(f"wrote {path}")


if __name__ == "__main__":
    main()
```

`"panel_outputs": True` is what makes this possible: it adds arrays per
surface to the discipline's outputs, among them `Wing_circulation` with one
value per panel in the node order, and `Wing_span_loading` with one value per
strip. They declare no partials; they are for plotting and post-processing. The discipline
reports the half the nodes describe, so the script mirrors the mesh and both
arrays itself.

</TabItem>
<TabItem value="rust" label="Rust">

```rust title="examples/vtk_visualization.rs"
use std::path::PathBuf;

use zephyr_vlm::aero::ForceCalculator;
use zephyr_vlm::core::{DEGREES_TO_RADIANS, SpacingType, Vec3};
use zephyr_vlm::geometry::{Aircraft, Section, Surface};
use zephyr_vlm::solver::{FlightCondition, VortexLatticeSolver};
use zephyr_vlm::visualization::{VtkExportOptions, VtkExporter, is_available};

fn main() -> zephyr_vlm::Result<()> {
    if !is_available() {
        println!("VTK support is disabled in this build");
        return Ok(());
    }
    let output = std::env::args_os()
        .nth(1)
        .map(PathBuf::from)
        .unwrap_or_else(|| PathBuf::from("vtk_output"));

    let mut wing = Surface::new("Tapered wing");
    wing.set_chordwise_panel_count(6);
    wing.set_spanwise_panel_count(16);
    wing.set_chordwise_spacing(SpacingType::Uniform);
    wing.set_spanwise_spacing(SpacingType::Uniform);
    wing.set_y_duplicate(0.0);
    wing.add_section(Section::new(Vec3::new(0.0, 0.0, 0.0), 1.0, 2.0));
    wing.add_section(Section::new(Vec3::new(0.25, 5.0, 0.0), 0.5, -1.0));
    let mut aircraft = Aircraft::new("VTK example");
    aircraft.set_reference_area(7.5);
    aircraft.set_reference_chord(0.75);
    aircraft.set_reference_span(10.0);
    aircraft.add_surface(wing);

    let condition = FlightCondition {
        alpha: 5.0 * DEGREES_TO_RADIANS,
        ..FlightCondition::default()
    };
    let mut solver = VortexLatticeSolver::new();
    solver.set_aircraft(&aircraft)?;
    let solution = solver.solve(&condition)?;
    let results = ForceCalculator::new().compute_for_aircraft(
        &aircraft,
        solver.mesh(),
        &solution,
        &condition,
    );
    VtkExporter::export_all(
        &output,
        solver.mesh(),
        &solution,
        &results,
        &condition,
        aircraft.reference_chord(),
        VtkExportOptions::default(),
    )?;
    println!("wrote VTK products to {}", output.display());
    Ok(())
}
```

The export includes the mirrored half, because the lattice does.

</TabItem>
</Tabs>

The wing is a half model mirrored about $y = 0$, root at `y = 0`, tapered and
twisted from $+2^\circ$ at the root to $-1^\circ$ at the tip. The Python script
builds that twist into the node positions; a section-based Rust wing rotates the
panel normals instead, as AVL does, and leaves the geometry flat. The two
lattices therefore differ slightly: the script prints $C_L = 0.5596$, against
0.5597 for the Rust wing.

<Figure number={1} caption={<>The surface mesh coloured by its <code>Circulation</code> array, drawn in plan view from the example's solution, with the Rust export's wake lines, one per strip, running ten reference chords downstream (drawn here for their first 2 m) and coloured by the strip's total circulation. Both halves are present because the wing is mirrored.</>}>
  <VtkProductsFigure />
</Figure>

<Figure number={2} caption={<>Left: the <code>SpanLoading</code> array for the same solution. Right: the same divided by the strip chord, the local section lift coefficient: near 0.6 inboard, falling toward the tips.</>}>
  <VtkSpanwiseFigure />
</Figure>

## The Rust exporter

### Feature gate

VTK export is behind the default `vtk` feature. In a build without it,
`is_available()` returns `false` and every export function returns
`ZephyrError::FeatureDisabled` — which is why the example checks first instead of
failing. The underlying crate is the pure-Rust `vtkio`; there is no system VTK
dependency either way.

### Options

```rust
let options = VtkExportOptions {
    export_normals: true,
    export_indices: true,
    wake_length_chords: 20.0,
    binary_format: false,
    ..VtkExportOptions::default()
};
```

| Field | Default | Effect |
| --- | --- | --- |
| `export_cp` | `true` | per-panel pressure difference (currently always zero) |
| `export_circulation` | `true` | per-panel circulation |
| `export_normals` | `false` | panel normal vectors |
| `export_indices` | `false` | the `Surface` and `Strip` index arrays — useful for debugging ordering |
| `export_wake` | `true` | include the wake product |
| `wake_length_chords` | `10.0` | wake length in reference chords |
| `export_induced_velocity` | `true` | include the velocity-field product |
| `export_spanwise_distributions` | `true` | include the spanwise-loads product |
| `binary_format` | `true` | base64 binary arrays rather than ASCII |

Binary is the default and is what you want for anything large. ASCII is
readable, diffable, and worth switching to when you are checking a field by eye.
Both parse back with `vtkio`.

The surface mesh's `Cp` array is currently always zero:
`HorseshoeVortex::delta_cp` is never filled, so colour by `Circulation`
instead, as Figure 1 does.

Two arrays in the spanwise-loads product are currently always zero —
`InducedAlpha` and its `InducedVelocity`, because `StripLoads::induced_angle`
and `StripLoads::induced_velocity` are never filled. Per-panel induced velocity
*is* real, and reaches the velocity-field product's `InducedVelocity` from
`SolutionState::induced_velocity`.

Array names, for colouring in a viewer: the surface mesh carries `Cp`,
`Circulation`, `Normal`, `Surface`, and `Strip` as cell data; the spanwise loads
carry `CL`, `CD`, `CY`, `SpanLoading`, `CM`, and `Surface` as point data; the
velocity field carries `InducedVelocity`, `TotalVelocity`, and
`VelocityMagnitude`.

## Viewing

The files open in ParaView or VisIt. The surface mesh is the one to colour by
`Circulation`; the spanwise loads are lines you plot along the span; the
wake shows the trailing geometry the Trefftz integration sees.
