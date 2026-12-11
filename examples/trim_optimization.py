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
"""Gradient-based sizing with internal trim, through Philote.

SciPy's SLSQP sizes a wing's halfspan and a tail's chord. Every evaluation is a
trimmed one: the VLM discipline solves Fz + external_Fz = 0 and My = 0 for
angle of attack and elevator before it returns anything, so the optimizer sees
a trimmed explicit function of the design. The objective gradient comes from
the discipline's analytical partials, which include the converged trim
response; finite differences appear only in the gradient check.

    minimize    650 * S * CD + 650 * (0.003 * wing_area + 0.006 * tail_area)
    with
    respect to  wing halfspan   2.2 .. 5.0 m
                tail chord      0.3 .. 1.2 m

Start a fresh VLM discipline server, then run this script:

    cargo run --release --features philote --example philote_vlm_server
    python examples/trim_optimization.py
"""

import argparse
import functools
import json
from pathlib import Path

import grpc
import numpy as np
import philote_mdo.general as pm
import scipy
from scipy.optimize import minimize

Q = 650.0  # dynamic pressure, Pa
NX = 3
WING_NY, TAIL_NY = 6, 4
TAIL_HALFSPAN = 1.3
TAIL_X, TAIL_Z = 3.0, 0.3

# Inputs the optimizer never moves. Naming them as fixed means the discipline
# neither declares nor computes their partials.
FIXED = [
    "reference_chord",
    "moment_ref_x",
    "moment_ref_y",
    "moment_ref_z",
    "beta",
    "mach",
    "dynamic_pressure",
    "roll_rate",
    "pitch_rate",
    "yaw_rate",
    "external_Fx",
    "external_Fy",
    "external_Mx",
    "external_My",
    "external_Mz",
    "trim_target_Fz",
    "trim_target_My",
]

OPTIONS = {
    "num_surfaces": 2,
    "surface_names": "Wing,Tail",
    "surface_nx": f"{NX},{NX}",
    "surface_ny": f"{WING_NY},{TAIL_NY}",
    "surface_y_duplicated": "true,true",
    "controls": [
        {
            "surface": "Tail",
            "name": "elevator",
            "span_start": 0,
            "span_end": TAIL_NY,
            "hinge": 2.0,
        }
    ],
    "outputs": "CD,Fz,My",
    "fixed_inputs": ",".join(FIXED),
    "trim": {
        "variables": ["alpha", "control_elevator"],
        "balances": [
            {"quantity": "Fz", "scale": 1000.0},
            {"quantity": "My", "scale": 1000.0},
        ],
        "initial_guess": {"alpha": 0.04, "control_elevator": -0.06},
        "bounds": {"alpha": [-0.3, 0.3], "control_elevator": [-0.5, 0.5]},
        "absolute_tolerance": 1e-12,
        "relative_tolerance": 0.0,
    },
}


def surface_nodes(ny, x_le, halfspan, chord, z_offset):
    """A deformed half surface: bending z = 0.08 eta^2 plus a small twist."""
    xi = np.linspace(0.0, 1.0, NX + 1)[:, None]
    eta = np.linspace(0.0, 1.0, ny + 1)[None, :]
    x = x_le + chord * xi + 0 * eta
    y = halfspan * eta + 0 * xi
    z = 0.08 * eta**2 + 0.015 * xi * eta + z_offset
    return np.stack([x, y, z], axis=-1).ravel()


def weight(halfspan, tail_chord):
    """Design-dependent weight, N, and its gradient."""
    value = 9.81 * (90.0 + 12.0 * (halfspan / 3.0) ** 3 + 3.0 * tail_chord / 0.65)
    gradient = np.array([9.81 * 12.0 * halfspan**2 / 9.0, 9.81 * 3.0 / 0.65])
    return value, gradient


def scalars(**values):
    return {name: np.array([float(value)]) for name, value in values.items()}


class TrimmedModel:
    """The trimmed objective and its gradient, one Philote round trip per design."""

    def __init__(self, server):
        self.vlm = pm.ExplicitClient(channel=grpc.insecure_channel(server))
        self.vlm.send_options(OPTIONS)
        self.vlm.run_setup()
        self.vlm.get_variable_definitions()
        self.vlm.get_partials_definitions()
        self.evaluations = 0
        self.max_force_residual = 0.0
        self.max_moment_residual = 0.0

    def evaluate(self, design):
        return self._evaluate(tuple(float(value) for value in design))

    @functools.lru_cache(maxsize=256)
    def _evaluate(self, design):
        halfspan, tail_chord = design
        if not all(np.isfinite(design)) or min(design) <= 0.0:
            raise ValueError("positive finite design variables required")
        w, w_gradient = weight(halfspan, tail_chord)
        inputs = {
            "Wing": surface_nodes(WING_NY, 0.0, halfspan, 1.0, 0.0),
            "Tail": surface_nodes(TAIL_NY, TAIL_X, TAIL_HALFSPAN, tail_chord, TAIL_Z),
            **scalars(
                reference_area=2.0 * halfspan,
                reference_chord=1.0,
                reference_span=2.0 * halfspan,
                moment_ref_x=0.15,
                moment_ref_y=0.0,
                moment_ref_z=0.0,
                beta=0.0,
                mach=0.25,
                dynamic_pressure=Q,
                roll_rate=0.0,
                pitch_rate=0.0,
                yaw_rate=0.0,
                external_Fx=0.0,
                external_Fy=0.0,
                external_Fz=-w,
                external_Mx=0.0,
                external_My=0.0,
                external_Mz=0.0,
                trim_target_Fz=0.0,
                trim_target_My=0.0,
            ),
        }
        values = self.vlm.run_compute(inputs)
        partials = self.vlm.run_compute_partials(inputs)
        self.evaluations += 1

        def design_gradient(output):
            """Chain the discipline's partials through the geometry and weight."""
            wing = partials[output, "Wing"].reshape(NX + 1, WING_NY + 1, 3)
            tail = partials[output, "Tail"].reshape(NX + 1, TAIL_NY + 1, 3)
            eta = np.linspace(0.0, 1.0, WING_NY + 1)
            xi = np.linspace(0.0, 1.0, NX + 1)
            gradient = np.array(
                [
                    # The wing's y = halfspan * eta; its area and span are 2 * halfspan.
                    (wing[:, :, 1] * eta).sum()
                    + 2.0 * partials[output, "reference_area"].item()
                    + 2.0 * partials[output, "reference_span"].item(),
                    # The tail's x = x_le + chord * xi.
                    (tail[:, :, 0] * xi[:, None]).sum(),
                ]
            )
            return gradient - partials[output, "external_Fz"].item() * w_gradient

        area = 2.0 * halfspan
        tail_area = 2.0 * TAIL_HALFSPAN * tail_chord
        cd = values["CD"].item()
        cd_gradient = design_gradient("CD")
        area_drag = Q * (0.003 * area + 0.006 * tail_area)
        result = {
            "design": list(design),
            "objective": Q * area * cd + area_drag,
            "objective_gradient": [
                Q * (area * cd_gradient[0] + 2.0 * cd) + Q * 0.006,
                Q * area * cd_gradient[1] + Q * 0.006 * 2.0 * TAIL_HALFSPAN,
            ],
            "alpha": values["alpha"].item(),
            "alpha_gradient": design_gradient("alpha").tolist(),
            "elevator": values["control_elevator"].item(),
            "elevator_gradient": design_gradient("control_elevator").tolist(),
            "CD": cd,
            "area_drag": area_drag,
            "weight": w,
            "force_residual": values["Fz"].item() - w,
            "moment_residual": values["My"].item(),
        }
        self.max_force_residual = max(
            self.max_force_residual, abs(result["force_residual"])
        )
        self.max_moment_residual = max(
            self.max_moment_residual, abs(result["moment_residual"])
        )
        return result


def check_gradients(model, design):
    """Compare the analytical gradients with central differences of re-solves."""
    value = model.evaluate(design)
    names = ["objective", "alpha", "elevator"]
    analytical = np.array([value[f"{name}_gradient"] for name in names])
    numerical = np.empty_like(analytical)
    for column in range(2):
        h = 1e-5 * max(1.0, abs(design[column]))
        plus = np.array(design, dtype=float)
        minus = plus.copy()
        plus[column] += h
        minus[column] -= h
        p, m = model.evaluate(plus), model.evaluate(minus)
        numerical[:, column] = [(p[name] - m[name]) / (2 * h) for name in names]
    error = float(np.max(np.abs(analytical - numerical) / (1 + np.abs(numerical))))
    if error > 1e-5:
        raise RuntimeError(f"analytical gradient check failed: {error:.3e}")
    return {
        "normalized_max_error": error,
        "analytical": analytical.tolist(),
        "finite_difference": numerical.tolist(),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--server", default="localhost:50051")
    parser.add_argument(
        "--output", type=Path, default=Path("trim_optimization_results.json")
    )
    parser.add_argument(
        "--initial",
        type=float,
        nargs=2,
        default=[4.0, 0.65],
        metavar=("HALFSPAN", "TAIL_CHORD"),
    )
    args = parser.parse_args()

    model = TrimmedModel(args.server)
    bounds = [(2.2, 5.0), (0.3, 1.2)]
    initial = np.array(args.initial)
    objective_scale = 30.0
    history = []

    before = model.evaluate(initial)
    initial_check = check_gradients(model, initial)
    result = minimize(
        lambda x: model.evaluate(x)["objective"] / objective_scale,
        initial,
        jac=lambda x: np.array(model.evaluate(x)["objective_gradient"])
        / objective_scale,
        method="SLSQP",
        bounds=bounds,
        callback=lambda x: history.append(model.evaluate(x)),
        options={"ftol": 1e-8, "maxiter": 100, "disp": True},
    )
    after = model.evaluate(result.x)
    final_check = check_gradients(model, result.x)
    if not result.success:
        raise RuntimeError(f"optimization did not converge: {result.message}")
    if after["objective"] >= before["objective"]:
        raise RuntimeError("optimization did not improve the objective")
    if model.max_force_residual > 1e-6 or model.max_moment_residual > 1e-6:
        raise RuntimeError("trim was not maintained across evaluations")

    report = {
        "scipy_version": scipy.__version__,
        "optimizer": "SLSQP",
        "success": bool(result.success),
        "message": str(result.message),
        "iterations": int(result.nit),
        "evaluations": model.evaluations,
        "initial": before,
        "final": after,
        "bounds": bounds,
        "objective_improvement_percent": 100
        * (before["objective"] - after["objective"])
        / before["objective"],
        "initial_gradient_check": initial_check,
        "final_gradient_check": final_check,
        "maximum_force_residual": model.max_force_residual,
        "maximum_moment_residual": model.max_moment_residual,
        "history": history,
        "model": {
            "design_variables": ["wing_halfspan_m", "tail_chord_m"],
            "trim_variables": ["alpha_rad", "elevator_rad"],
            "balance_equations": ["Fz + external_Fz = 0", "My = 0"],
            "objective": "650 * reference_area * CD"
            " + 650 * (0.003 * wing_area + 0.006 * tail_area)",
            "weight_N": "9.81 * (90 + 12 * (halfspan / 3)^3 + 3 * tail_chord / 0.65)",
            "tail_vertical_offset_m": TAIL_Z,
            "CG_m": [0.15, 0, 0],
            "mesh_panels": {"Wing": [NX, WING_NY], "Tail": [NX, TAIL_NY]},
            "y_duplicated": True,
            "gradient_check_outputs": ["objective", "alpha", "elevator"],
        },
    }
    args.output.write_text(json.dumps(report, indent=2) + "\n")
    print(f"Objective: {before['objective']:.6f} -> {after['objective']:.6f} N")
    print(f"Design [halfspan, tail chord]: {initial} -> {result.x} m")
    print(
        f"Trim [alpha, elevator]: [{after['alpha']:.6f}, {after['elevator']:.6f}] rad"
    )
    print(
        f"Maximum balance residuals: {model.max_force_residual:.3e} N, "
        f"{model.max_moment_residual:.3e} N m"
    )
    print(
        f"Gradient errors: {initial_check['normalized_max_error']:.3e}, "
        f"{final_check['normalized_max_error']:.3e}"
    )
    print(f"Report: {args.output}")


if __name__ == "__main__":
    main()
