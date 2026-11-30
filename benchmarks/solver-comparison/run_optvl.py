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

"""OptVL: in-process AVL with Tapenade-derived adjoints.

The solver is constructed once per lattice (untimed). Function sample:
re-set the section chords through set_surface_params, which regenerates the
lattice and invalidates the influence matrices, then execute_run() and read
the total forces -- one design-loop evaluation with changed geometry.

Gradient sample: the function sample followed by execute_run_sensitivities
for CL and CDi, which returns derivatives with respect to alpha and every
section geometry parameter (Xle, Yle, Zle, chord, incidence, ...).
"""

import contextlib
import importlib.metadata
import io
import tempfile
from pathlib import Path

from avl_input import avl_text
from common import CONFIG, FLIGHT, record, stop_ladder, timed, write_results

from optvl import OVLSolver

FUNCS = ["CL", "CDi"]
NVMAX = 5000  # compiled vortex limit; exceeding it STOPs the process


def run_case(path: Path, nc: int, ns: int, gradient: bool):
    path.write_text(avl_text(nc, ns))

    with contextlib.redirect_stdout(io.StringIO()):
        solver = OVLSolver(geo_file=str(path), debug=False)
        solver.set_variable("alpha", FLIGHT["alpha_deg"])
        chords = solver.get_surface_param("Wing", "chords").copy()

    def once():
        with contextlib.redirect_stdout(io.StringIO()):
            solver.set_surface_params({"Wing": {"chords": chords}})
            solver.execute_run()
            forces = solver.get_total_forces()
            sens = solver.execute_run_sensitivities(FUNCS) if gradient else None
        return forces, sens

    (forces, sens), times = timed(once)
    values = {"CL": forces["CL"], "CDi": forces["CDi"], "CDi_ff": forces["CDff"]}
    if sens:
        grads = {}
        for func in FUNCS:
            grads[f"d{func}/dalpha"] = {"n": 1, "first": sens[func]["alpha"]}
            geom = [v for key, val in sens[func].items() if isinstance(val, dict)
                    for arr in val.values() for v in __import__("numpy").ravel(arr)]
            grads[f"d{func}/dgeom"] = {"n": len(geom)}
        values["gradients"] = grads
    return times, values


records = []
with tempfile.TemporaryDirectory() as tmp:
    for kind in ("function", "gradient"):
        for nc, ns in CONFIG["lattices"]:
            if 2 * nc * ns > NVMAX:
                records.append(record(nc, ns, kind, error=f"exceeds compiled NVMAX={NVMAX}"))
                break
            try:
                times, values = run_case(Path(tmp) / "wing.avl", nc, ns, kind == "gradient")
            except Exception as exc:  # noqa: BLE001
                records.append(record(nc, ns, kind, error=repr(exc)[-300:]))
                break
            records.append(record(nc, ns, kind, times=times, **values))
            if stop_ladder(times):
                break
write_results("optvl", f"OptVL {importlib.metadata.version('optvl')}", records,
              "In-process; solver built once per lattice, geometry re-set each sample. Gradients by adjoint w.r.t. alpha "
              "and the AVL section parameters (not individual lattice nodes).")
