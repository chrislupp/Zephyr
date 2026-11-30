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

"""AVL 3.40b executable (MIT's prebuilt build, avl3.40_execs/DARWINM1/avl).

One process per sample: reading the geometry file, running one OPER case and
writing the total forces (FT).
"""

import hashlib
import os
import re
import subprocess
import tempfile
from pathlib import Path

from avl_input import avl_text
from common import CONFIG, FLIGHT, record, single_thread_env, stop_ladder, timed, write_results

AVL = os.environ.get("AVL_EXECUTABLE", "avl")
NVMAX = 5800  # vortex limit of the AVL 3.40 build used here


def run_case(workdir: Path, nc: int, ns: int):
    (workdir / "wing.avl").write_text(avl_text(nc, ns))
    forces = workdir / "forces.txt"

    def once():
        forces.unlink(missing_ok=True)
        commands = f"OPER\nA A {FLIGHT['alpha_deg']}\nX\nFT\n{forces.name}\n\nQUIT\n"
        proc = subprocess.run([AVL, "wing.avl"], input=commands, cwd=workdir,
                              capture_output=True, text=True, timeout=600,
                              env=single_thread_env())
        if not forces.exists():
            raise RuntimeError(proc.stdout[-600:])
        return forces.read_text()

    text, times = timed(once)
    grab = lambda key: float(re.search(rf"{key}\s*=\s*(-?[\d.E+-]+)", text).group(1))
    return times, {"CL": grab("CLtot"), "CDi": grab("CDind"), "CDi_ff": grab("CDff")}


records = []
with tempfile.TemporaryDirectory() as tmp:
    for nc, ns in CONFIG["lattices"]:
        if 2 * nc * ns > NVMAX:
            records.append(record(nc, ns, "function", error=f"exceeds compiled NVMAX={NVMAX}"))
            break
        try:
            times, values = run_case(Path(tmp), nc, ns)
        except Exception as exc:  # noqa: BLE001 - recorded as the reason the ladder stops
            records.append(record(nc, ns, "function", error=str(exc)[-300:]))
            break
        records.append(record(nc, ns, "function", times=times, **values))
        if stop_ladder(times):
            break
sha = hashlib.sha256(open(AVL, "rb").read()).hexdigest() if os.path.isfile(AVL) else "?"
write_results("avl", f"AVL 3.40b (MIT prebuilt executable, sha256 {sha[:12]})", records,
              "Wall clock of one avl process per sample: input parsing, setup, solve, "
              "FT output. AVL provides stability derivatives, not design gradients.")
