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

"""DUST 0.8 (time-marching): one `dust` process per sample.

DUST has no steady solver; a steady result is reached by marching the
vortex-lattice ('v' element) wing in a uniform stream with a rigid,
freestream-aligned wake until the starting vortex is far downstream.
The wake is kept as panels (no particle conversion, fmm off), each step
covering 2 spans, for STEPS steps (a 2*STEPS-span wake). The geometry is
preprocessed by dust_pre and the loads are extracted by dust_post (both
untimed); each sample times the `dust` solver process only.
"""

import os
import subprocess
import tempfile
from pathlib import Path

import numpy as np

from common import CONFIG, FLIGHT, REF, WING, record, single_thread_env, stop_ladder, timed, write_results

DUST_BIN = Path(os.environ.get("DUST_BIN", Path.home() / "tools/analysis/dust/build/bin"))
STEPS = int(os.environ.get("DUST_STEPS", "15"))


def write_inputs(work: Path, nc: int, ns: int, steps: int):
    a = np.deg2rad(FLIGHT["alpha_deg"])
    v = FLIGHT["velocity"]
    u = (float(v * np.cos(a)), 0.0, float(v * np.sin(a)))
    dt = 2.0 * REF["span"] / v
    (work / "wing.in").write_text(f"""mesh_file_type = parametric
el_type = v
nelem_chord = {nc}
type_chord = uniform
starting_point = (/0.0, 0.0, 0.0/)
reference_chord_fraction = 0.0
mesh_symmetry = T
symmetry_point = (/0.0, 0.0, 0.0/)
symmetry_normal = (/0.0, 1.0, 0.0/)

chord = {WING['root_chord']}
twist = 0.0
airfoil = NACA0012

span = {WING['semispan']}
sweep = {WING['le_sweep_deg']}
dihed = 0.0
nelem_span = {ns}
type_span = uniform

chord = {WING['tip_chord']}
twist = 0.0
airfoil = NACA0012
""")
    (work / "dust_pre.in").write_text("comp_name = wing\ngeo_file = wing.in\nref_tag = 0\n"
                                      "file_name = geo_input.h5\n")
    (work / "dust.in").write_text(f"""basename = ./Output/wing
tstart = 0.0
tend = {steps * dt}
dt = {dt}
dt_out = {steps * dt}
output_start = F
u_inf = (/{u[0]!r}, {u[1]!r}, {u[2]!r}/)
rho_inf = {FLIGHT['density']}
geometry_file = geo_input.h5
fmm = F
vortstretch = F
diffusion = F
rigid_wake = T
rigid_wake_vel = (/{u[0]!r}, {u[1]!r}, {u[2]!r}/)
n_wake_panels = {steps + 2}
n_wake_particles = 10
""")
    (work / "Output").mkdir(exist_ok=True)
    (work / "Post").mkdir(exist_ok=True)
    subprocess.run([str(DUST_BIN / "dust_pre")], cwd=work, check=True, capture_output=True)


POST = """basename = Post/post
data_basename = Output/wing
analysis = {{
  type = integral_loads
  name = loads
  start_res = {last}
  end_res = {last}
  step_res = 1
  format = dat
  component = all
  reference_tag = 0
}}
"""


def coefficients(work: Path):
    last = max(int(f.stem.rsplit("_", 1)[1]) for f in (work / "Output").glob("wing_res_*.h5"))
    (work / "dust_post.in").write_text(POST.format(last=last))
    subprocess.run([str(DUST_BIN / "dust_post")], cwd=work, check=True, capture_output=True)
    data = next((work / "Post").glob("post_loads*.dat")).read_text().splitlines()
    row = [float(x) for x in [ln for ln in data if ln.strip() and not ln.lstrip().startswith("#")][-1].split()]
    fx, fz = row[1], row[3]
    a = np.deg2rad(FLIGHT["alpha_deg"])
    q = 0.5 * FLIGHT["density"] * FLIGHT["velocity"] ** 2
    return {"CL": (fz * np.cos(a) - fx * np.sin(a)) / (q * REF["area"]),
            "CDi": (fx * np.cos(a) + fz * np.sin(a)) / (q * REF["area"])}


def run_case(work: Path, nc: int, ns: int, steps: int = STEPS):
    write_inputs(work, nc, ns, steps)

    def once():
        proc = subprocess.run([str(DUST_BIN / "dust")], cwd=work, capture_output=True,
                              text=True, timeout=7200, env=single_thread_env())
        if proc.returncode != 0:
            raise RuntimeError(proc.stdout[-400:] + proc.stderr[-400:])
        return proc.stdout

    _, times = timed(once, max_repeats=5)
    return times, {**coefficients(work), "time_steps": steps}


if __name__ == "__main__":
    records = []
    with tempfile.TemporaryDirectory() as tmp:
        for nc, ns in CONFIG["lattices"]:
            work = Path(tmp) / f"{nc}x{ns}"
            work.mkdir()
            try:
                times, values = run_case(work, nc, ns)
            except Exception as exc:  # noqa: BLE001
                records.append(record(nc, ns, "function", error=repr(exc)[-300:]))
                break
            records.append(record(nc, ns, "function", times=times, **values))
            if stop_ladder(times):
                break
    commit = subprocess.run(["git", "-C", str(DUST_BIN.parents[1]), "rev-parse", "--short",
                             "HEAD"], capture_output=True, text=True).stdout.strip()
    write_results("dust", f"DUST master {commit}", records,
                  f"Wall clock of one dust process ({STEPS} time steps, rigid wake, OpenMP "
                  "limited to one thread). No gradients.")
