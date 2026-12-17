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
"""Trim a deformed wing-tail mesh against an external load, through Philote.

The VLM discipline solves angle of attack and elevator so that the
aerodynamic Fz balances a prescribed external load and My vanishes, then
reports derivatives through the converged trim. Start a fresh VLM discipline
server, then run this script:

    cargo run --release --features philote --example philote_vlm_server
    python examples/mesh_trim.py

It solves the case `cargo run --example mesh_trim` solves.
"""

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
