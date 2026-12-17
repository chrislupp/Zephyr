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
"""Stability derivatives, neutral point and modes of a rectangular wing, through Philote.

The VLM discipline's partials are exact derivatives of the six coefficients
with respect to every input, so the stability derivatives are partials with
respect to the flight-condition inputs. Its `stability_outputs` option adds the
conventional linearized report, and `dynamic_modes` the eigenvalues of the
rigid-body modes built from that report. Start a fresh VLM discipline server,
then run this script:

    cargo run --release --features philote --example philote_vlm_server
    python examples/stability_analysis.py

It solves the case `cargo run --example stability_analysis` solves.
"""

import argparse

import grpc
import numpy as np
import philote_mdo.general as pm

NX, NY = 4, 12
CHORD, SPAN = 1.2, 8.0
MOMENT_REF_X = 0.3
AIRSPEED, DENSITY = 50.0, 1.225


def wing_nodes():
    x = np.linspace(0.0, CHORD, NX + 1)
    y = np.linspace(-SPAN / 2, SPAN / 2, NY + 1)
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
            "surface_names": "Wing",
            "surface_nx": str(NX),
            "surface_ny": str(NY),
            # The conventional derivative report, and the mode eigenvalues.
            "stability_outputs": True,
            "dynamic_modes": True,
        }
    )
    vlm.run_setup()
    vlm.get_variable_definitions()
    vlm.get_partials_definitions()

    inputs = {
        "Wing": wing_nodes(),
        **scalars(
            reference_area=CHORD * SPAN,
            reference_chord=CHORD,
            reference_span=SPAN,
            moment_ref_x=MOMENT_REF_X,
            moment_ref_y=0.0,
            moment_ref_z=0.0,
            dynamic_pressure=0.5 * DENSITY * AIRSPEED**2,
            mach=0.0,
            alpha=np.radians(4.0),
            beta=0.0,
            roll_rate=0.0,
            pitch_rate=0.0,
            yaw_rate=0.0,
            # What the modes need beyond the aerodynamics. The centre of
            # gravity is the moment reference point.
            mass=900.0,
            inertia_xx=800.0,
            inertia_yy=1400.0,
            inertia_zz=1900.0,
            air_density=DENSITY,
            gravity=9.81,
            pitch_attitude=0.0,
        ),
    }
    out = vlm.run_compute(inputs)
    d = vlm.run_compute_partials(inputs)

    def derivative(output, wrt):
        return d[output, wrt].item()

    cl_alpha = derivative("CL", "alpha")
    cm_alpha = derivative("Cm", "alpha")
    print(f"CL       = {out['CL'][0]:.5f}")
    print(f"CL_alpha = {cl_alpha:.5f} /rad")
    print(f"Cm_alpha = {cm_alpha:.5f} /rad")
    print(f"Cl_p     = {derivative('Cl', 'roll_rate'):.5f}")

    # Moving the moment reference to the neutral point zeroes Cm_alpha.
    neutral_point = MOMENT_REF_X - cm_alpha / cl_alpha * CHORD
    print(f"neutral point x = {neutral_point:.4f} m")
    print(f"static margin   = {100 * (neutral_point - MOMENT_REF_X) / CHORD:.2f} % MAC")

    # The conventional report linearizes about the solved state, as AVL does.
    # Each array holds the derivatives of CL, CD, CY, Cl, Cm, Cn.
    by_alpha = out["stability_alpha"]
    print(f"linearized CL_alpha = {by_alpha[0]:.5f} /rad")
    print(f"linearized Cm_alpha = {by_alpha[4]:.5f} /rad")

    # The longitudinal eigenvalues, in 1/s. Both members of a conjugate pair
    # are returned; print the one with the positive imaginary part.
    real = out["longitudinal_eigenvalues_real"]
    imag = out["longitudinal_eigenvalues_imag"]
    for re, im in zip(real, imag):
        if im >= 0.0:
            zeta = -re / np.hypot(re, im)
            print(f"lambda={re:.5f}{im:+.5f}i, zeta={zeta:.3f}")


if __name__ == "__main__":
    main()
