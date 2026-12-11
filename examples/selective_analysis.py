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
"""Ask the VLM discipline for only the outputs and partials you need, through Philote.

The analysis_* options replace the six default coefficients with a selected
set, and declare only the partials named in analysis_gradients. Whatever the
request does not need is never computed: here, a half-wing solve, two outputs
and one derivative. Start a fresh VLM discipline server, then run this script:

    cargo run --release --features philote --example philote_vlm_server
    python examples/selective_analysis.py

It solves the case `cargo run --example selective_analysis` solves.
"""

import argparse

import grpc
import numpy as np
import philote_mdo.general as pm

NX, NY = 4, 16


def wing_nodes():
    """A flat, unit-chord half wing of halfspan 5."""
    x = np.linspace(0.0, 1.0, NX + 1)
    y = np.linspace(0.0, 5.0, NY + 1)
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
            "surface_names": "wing",
            "surface_nx": str(NX),
            "surface_ny": str(NY),
            "surface_y_duplicated": "true",
            # Solve the symmetric half of the mirrored system only.
            "analysis_mode": "half_wing",
            "analysis_outputs": "CL,CDi",
            "analysis_gradients": {"CL": ["alpha"]},
        }
    )
    vlm.run_setup()
    vlm.get_variable_definitions()
    vlm.get_partials_definitions()

    inputs = {
        "wing": wing_nodes(),
        **scalars(
            reference_area=10.0,
            reference_chord=1.0,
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
    print(f"CL = {out['CL'].item():.10f}, CDi = {out['CDi'].item():.10f}")

    # The partials request reuses the factorization the values request built.
    d = vlm.run_compute_partials(inputs)
    print(f"dCL/dalpha = {d['CL', 'alpha'].item():.10f} per radian")


if __name__ == "__main__":
    main()
