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
"""A flap on an externally deformed mesh, with exact derivatives, through Philote.

Controls are declared as a discipline option and deflected through a
`control_<name>` input in radians. The discipline's partials then include the
control derivative and the derivative of every output with respect to every
mesh-node coordinate, the dimensional vertical force Fz among them. The flap's
hinge moment is one more output, `Ch_flap`, with the same partials. Start a
fresh VLM discipline server, then run this script:

    cargo run --release --features philote --example philote_vlm_server
    python examples/control_surfaces.py

It solves the case `cargo run --example control_surfaces` solves.
"""

import argparse

import grpc
import numpy as np
import philote_mdo.general as pm

NX, NY = 4, 6


def wing_nodes():
    """A half wing carrying a representative bending and twist deformation."""
    x = np.linspace(0.0, 1.0, NX + 1)[:, None]
    eta = np.linspace(0.0, 1.0, NY + 1)[None, :]
    z = 0.1 * eta**2 + 0.03 * eta * x
    return np.stack([x + 0 * eta, 3.0 * eta + 0 * x, z], axis=-1).ravel()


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
            "surface_y_duplicated": "true",
            # Two coefficients, the dimensional vertical force and the flap's
            # hinge-moment coefficient.
            "outputs": "CL,CD,Fz,Ch_flap",
            # Strips 1 to 5, hinged three chordwise panels back: the aft quarter.
            "controls": [
                {
                    "surface": "Wing",
                    "name": "flap",
                    "span_start": 1,
                    "span_end": 6,
                    "hinge": 3.0,
                }
            ],
        }
    )
    vlm.run_setup()
    vlm.get_variable_definitions()
    vlm.get_partials_definitions()

    inputs = {
        "Wing": wing_nodes(),
        **scalars(
            reference_area=6.0,
            reference_chord=1.0,
            reference_span=6.0,
            moment_ref_x=0.0,
            moment_ref_y=0.0,
            moment_ref_z=0.0,
            dynamic_pressure=1.0,
            mach=0.0,
            alpha=np.radians(4.0),
            beta=0.0,
            roll_rate=0.0,
            pitch_rate=0.0,
            yaw_rate=0.0,
            control_flap=np.radians(5.0),
        ),
    }
    out = vlm.run_compute(inputs)
    d = vlm.run_compute_partials(inputs)
    print(f"CL = {out['CL'].item():.6f}, CD = {out['CD'].item():.6f}")
    print(f"dCL/dflap = {d['CL', 'control_flap'].item():.6f} per radian")

    # The hinge moment is the load on the flap about its hinge line, as a
    # coefficient of q S c. It is negative: the air resists the deflection.
    print(f"Ch = {out['Ch_flap'].item():.6f}")
    print(f"dCh/dflap = {d['Ch_flap', 'control_flap'].item():.6f} per radian")
    print(f"dCh/dalpha = {d['Ch_flap', 'alpha'].item():.6f} per radian")

    # Fz is the summed body-z force on the panels, at unit dynamic pressure
    # here. Its node partials come from one adjoint solve for all 35 nodes.
    print(f"dFz/dflap = {d['Fz', 'control_flap'].item():.6f} N per radian")
    nodes = d["Fz", "Wing"].reshape(NX + 1, NY + 1, 3)
    print(f"Mesh gradient has {nodes.shape[0] * nodes.shape[1]} input nodes")
    print(f"dFz/dz at the trailing-edge tip = {nodes[NX, NY, 2]:.6f} N per metre")


if __name__ == "__main__":
    main()
