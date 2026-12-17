#!/usr/bin/env python3
#
#     Project Zephyr
#
#     Copyright 2024-2026, Christopher A. Lupp
#
#     This program is free software: you can redistribute it and/or modify
#     it under the terms of the GNU General Public License as published by
#     the Free Software Foundation, either version 3 of the License, or
#     (at your option) any later version.
#
#     This work has been cleared for public release, distribution unlimited,
#     case number: AFRL-2026-2198.
#
#     The views expressed are those of the authors and do not reflect the
#     official guidance or position of the United States Government, the
#     Department of Defense or of the United States Air Force.
#
#     Statement from DoD: The Appearance of external hyperlinks does not
#     constitute endorsement by the United States Department of Defense (DoD)
#     of the linked websites, of the information, products, or services
#     contained therein. The DoD does not exercise any editorial, security, or
#     other control over the information you may find at these locations.
"""Write a solved wing to a VTK file for ParaView, through Philote.

The VLM discipline's panel_outputs option adds the panel circulation and the
spanwise loading to its outputs. This script writes them, on the mesh it sent,
as a legacy-format VTK file any VTK reader opens. Start a fresh VLM discipline
server, then run this script:

    cargo run --release --features philote --example philote_vlm_server
    python examples/vtk_visualization.py [output_directory]

It solves the case `cargo run --example vtk_visualization` solves, with the
twist applied to the geometry rather than to the panel normals.
"""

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
