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
"""Angle-of-attack sweep on a rectangular wing, through Philote.

Start the VLM discipline server, then run this script:

    cargo run --release --features philote --example philote_vlm_server
    python examples/basic_analysis.py

It prints the same table as `cargo run --example basic_analysis`.
"""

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
