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
"""Trim a wing-tail configuration to a lift coefficient, through Philote.

The VLM discipline solves the trim itself: angle of attack becomes an output,
and the target lift coefficient an input. Start a fresh VLM discipline server,
then run this script:

    cargo run --release --features philote --example philote_vlm_server
    python examples/trim_flight.py

It solves the case `cargo run --example trim_flight` solves.
"""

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
