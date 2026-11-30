#!/usr/bin/env python3
# Project Zephyr
#
# Copyright 2024-2026, Christopher A. Lupp
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This work has been cleared for public release, distribution unlimited, case
# number: AFRL-2026-2198.
#
# The views expressed are those of the authors and do not reflect the
# official guidance or position of the United States Government, the
# Department of Defense or of the United States Air Force.
#
# Statement from DoD: The Appearance of external hyperlinks does not
# constitute endorsement by the United States Department of Defense (DoD) of
# the linked websites, of the information, products, or services contained
# therein. The DoD does not exercise any editorial, security, or other
# control over the information you may find at these locations.

"""OpenAeroStruct, VLM components only (VLMGeometry, VLMStates, LiftDrag, Coeffs).

Function sample: run_model() on the full-span mesh. Gradient sample:
run_model() followed by compute_totals() in reverse mode for CL and CDi with
respect to alpha and every mesh node coordinate. The problem is set up once
per lattice (untimed), as an optimizer would.
"""

import importlib.metadata

import numpy as np
import openmdao.api as om
from openaerostruct.aerodynamics.coeffs import Coeffs
from openaerostruct.aerodynamics.geometry import VLMGeometry
from openaerostruct.aerodynamics.lift_drag import LiftDrag
from openaerostruct.aerodynamics.states import VLMStates

# Memory, measured on the 16 GB benchmark machine (peak resident set): the
# 2048-panel gradient needs 6.7 GB and the 4096-panel function evaluation alone
# 9.0 GB. Larger cases are not attempted.
MAX_PANELS = {"function": 4096, "gradient": 2048}
LIMIT_NOTE = {"function": "not attempted: the 4096-panel evaluation peaked at 9.0 GB resident",
              "gradient": "not attempted: the 2048-panel gradient peaked at 6.7 GB and the "
                          "4096-panel function evaluation at 9.0 GB resident"}

from common import CONFIG, FLIGHT, REF, full_span_mesh, record, stop_ladder, timed, write_results


def problem(nc, ns):
    mesh = full_span_mesh(nc, ns)
    surface = {"name": "wing", "mesh": mesh, "symmetry": False, "S_ref_type": "projected"}
    prob = om.Problem(reports=False)
    ivc = om.IndepVarComp()
    ivc.add_output("mesh", mesh, units="m")
    ivc.add_output("alpha", FLIGHT["alpha_deg"], units="deg")
    m = prob.model
    m.add_subsystem("inputs", ivc, promotes=["*"])
    m.add_subsystem("geometry", VLMGeometry(surface=surface))
    m.add_subsystem("states", VLMStates(surfaces=[surface]), promotes_inputs=["alpha"])
    m.add_subsystem("forces", LiftDrag(surface=surface), promotes_inputs=["alpha"])
    m.add_subsystem("coefficients", Coeffs(), promotes_outputs=[("CL1", "CL"), ("CDi", "CDi")])
    m.connect("mesh", ["geometry.def_mesh", "states.wing_def_mesh"])
    m.connect("geometry.normals", "states.wing_normals")
    m.connect("states.wing_sec_forces", "forces.sec_forces")
    m.connect("forces.L", "coefficients.L")
    m.connect("forces.D", "coefficients.D")
    for group in ("states", "coefficients"):
        m.set_input_defaults(f"{group}.v", FLIGHT["velocity"], units="m/s")
        m.set_input_defaults(f"{group}.rho", FLIGHT["density"], units="kg/m**3")
    for group in ("states", "forces"):
        m.set_input_defaults(f"{group}.beta", 0.0, units="deg")
    m.set_input_defaults("coefficients.S_ref", REF["area"], units="m**2")
    prob.setup(mode="rev")
    return prob


def run_case(nc, ns, gradient):
    prob = problem(nc, ns)

    def once():
        prob.run_model()
        if gradient:
            return prob.compute_totals(of=["CL", "CDi"], wrt=["alpha", "mesh"])
        return None

    totals, times = timed(once)
    values = {"CL": float(prob.get_val("CL")[0]), "CDi": float(prob.get_val("CDi")[0])}
    if totals is not None:
        values["gradients"] = {
            f"d{f}/d{w}": {"n": int(np.size(totals[f, w])),
                            "norm": float(np.linalg.norm(totals[f, w])),
                            "first": float(np.ravel(totals[f, w])[0])}
            for f in ("CL", "CDi") for w in ("alpha", "mesh")}
    prob.cleanup()
    return times, values


if __name__ == "__main__":
    records = []
    for kind in ("function", "gradient"):
        for nc, ns in CONFIG["lattices"]:
            if 2 * nc * ns > MAX_PANELS[kind]:
                records.append(record(nc, ns, kind, error=LIMIT_NOTE[kind]))
                break
            try:
                times, values = run_case(nc, ns, kind == "gradient")
            except Exception as exc:  # noqa: BLE001
                records.append(record(nc, ns, kind, error=repr(exc)[-300:]))
                break
            records.append(record(nc, ns, kind, times=times, **values))
            if stop_ladder(times):
                break
    write_results("oas", f"OpenAeroStruct {importlib.metadata.version('openaerostruct')}, "
                  f"OpenMDAO {importlib.metadata.version('openmdao')}", records,
                  "VLM components only; problem set up once per lattice (untimed); "
                  "alpha in degrees internally, converted to radians in the results.")
