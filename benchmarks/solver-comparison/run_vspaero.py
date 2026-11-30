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

"""VSPAERO 7 (OpenVSP 3.54): one process per sample.

The wing is built with the OpenVSP script API and written as a thin (camber
surface) .vspgeom with uniform chordwise and spanwise tessellation (untimed).
Each sample times one `vspaero -omp 1` process: reading the geometry, setting
up the lattice and solving one fixed-wake case (WakeIters = 1). Two solver
tolerances are run: the default ForwardGMRESConvergenceFactor = 1 and 1e-6,
which drives the GMRES residual down by about seven orders of magnitude.

Gradient sample: the same process with -adjoint, which writes the gradients
of the six body-axis force and moment components with respect to every
geometry node (.adjoint.gradient) along with adjoint stability derivatives.
"""

import os
import re
import subprocess
import tempfile
from pathlib import Path

from common import CONFIG, FLIGHT, REF, WING, record, single_thread_env, stop_ladder, timed, write_results

RES = Path(os.environ.get("OPENVSP_RESOURCES", "/Applications/OpenVSP.app/Contents/Resources"))
VSP, VSPAERO = RES / "vsp", RES / "vspaero"

SCRIPT = """void main()
{{
    string wid = AddGeom( "WING", "" );
    SetParmVal( wid, "Span", "XSec_1", {semispan} );
    SetParmVal( wid, "Root_Chord", "XSec_1", {root} );
    SetParmVal( wid, "Tip_Chord", "XSec_1", {tip} );
    SetParmVal( wid, "Sweep", "XSec_1", {sweep} );
    SetParmVal( wid, "Sweep_Location", "XSec_1", 0.0 );
    SetParmVal( wid, "SectTess_U", "XSec_1", {tess_u} );
    SetParmVal( wid, "Tess_W", "Shape", {tess_w} );
    SetParmVal( wid, "LECluster", "WingGeom", 1.0 );
    SetParmVal( wid, "TECluster", "WingGeom", 1.0 );
    Update();
    SetVSP3FileName( "wing.vsp3" );
    string a = "VSPAEROComputeGeometry";
    SetAnalysisInputDefaults( a );
    array< int > thick = GetIntAnalysisInput( a, "GeomSet" );
    array< int > thin = GetIntAnalysisInput( a, "ThinGeomSet" );
    thick[0] = SET_NONE;
    thin[0] = SET_ALL;
    SetIntAnalysisInput( a, "GeomSet", thick );
    SetIntAnalysisInput( a, "ThinGeomSet", thin );
    ExecAnalysis( a );
}}
"""

SETTINGS = """Sref = {area}
Cref = {chord}
Bref = {span}
X_cg = 0
Y_cg = 0
Z_cg = 0
Mach = {mach}
AoA = {alpha}
Beta = 0
ReCref = 10000000
Vinf = {velocity}
Rho = {density}
StallModel = 0
Clo2D = 0
CLMax2D = 1
Symmetry = 0
FreezeMultiPoleAtIteration = 10000
FreezeWakeAtIteration = 10000
FreezeWakeRootVortices = 0
ImplicitWake = 0
ImplicitWakeStartIteration = 0
FarDist = -1
NumWakeNodes = 8
WakeIters = 1
WakeRelax = 1
ForwardGMRESConvergenceFactor = {tol}
AdjointGMRESConvergenceFactor = {tol}
NonLinearConvergenceFactor = 1
CoreSizeFactor = 1
FarAway = 5
UpdateMatrixPreconditioner = 0
UseWakeNodeMatrixPreconditioner = 0
Write2DFEMFile = 0
WriteTecplotFile = 0
NumberOfControlGroups = 0
NumberofSurveyPoints = 0
NumberOfQuadTrees = 0
NumberOfInlets = 0
NumberOfNozzles = 0
VSP_StabilityType = 0
"""


def build_geometry(workdir: Path, nc: int, ns: int):
    (workdir / "make.vspscript").write_text(SCRIPT.format(
        semispan=WING["semispan"], root=WING["root_chord"], tip=WING["tip_chord"],
        sweep=WING["le_sweep_deg"], tess_u=ns + 1, tess_w=2 * nc + 1))
    subprocess.run([str(VSP), "-script", "make.vspscript"], cwd=workdir,
                   capture_output=True, timeout=600)
    header = (workdir / "wing.vspgeom").read_text().splitlines()[2].split()
    return int(header[0]), int(header[1])  # nodes, faces


def run(workdir: Path, tol: float, adjoint: bool):
    (workdir / "wing.vspaero").write_text(SETTINGS.format(
        area=REF["area"], chord=REF["chord"], span=REF["span"], mach=FLIGHT["mach"],
        alpha=FLIGHT["alpha_deg"], velocity=FLIGHT["velocity"], density=FLIGHT["density"],
        tol=tol))
    args = [str(VSPAERO), "-omp", "1"] + (["-adjoint"] if adjoint else []) + ["wing"]

    def once():
        proc = subprocess.run(args, cwd=workdir, capture_output=True, text=True,
                              timeout=7200, env=single_thread_env())
        if proc.returncode != 0:
            raise RuntimeError(proc.stdout[-400:] + proc.stderr[-400:])
        return proc.stdout

    log, times = timed(once, max_repeats=5)
    lines = (workdir / "wing.polar").read_text().splitlines()
    polar = dict(zip(lines[2].split(), map(float, lines[3].split())))
    internal = float(re.findall(r"Total setup and solve time:\s*([\d.]+)", log)[-1])
    values = {"CL": polar["CLi"], "CDi": polar["CDi"], "CDi_ff": polar["CDiw"],
              "internal_seconds": internal}
    if adjoint:
        rows = (workdir / "wing.adjoint.gradient").read_text().splitlines()
        values["gradients"] = {"dF/dnodes": {"n": 18 * sum(1 for r in rows[2:] if r.strip())}}
    return times, values


variants = [("function", 1.0, False), ("function_converged", 1e-6, False),
            ("gradient", 1e-6, True)]
records = []
with tempfile.TemporaryDirectory() as tmp:
    for kind, tol, adjoint in variants:
        for nc, ns in CONFIG["lattices"]:
            work = Path(tmp) / f"{nc}x{ns}"
            work.mkdir(exist_ok=True)
            try:
                if not (work / "wing.vspgeom").exists():
                    build_geometry(work, nc, ns)
                times, values = run(work, tol, adjoint)
            except Exception as exc:  # noqa: BLE001
                records.append(record(nc, ns, kind, error=repr(exc)[-300:]))
                break
            records.append(record(nc, ns, kind, times=times, tolerance_factor=tol, **values))
            if stop_ladder(times):
                break
version = subprocess.run([str(VSPAERO)], capture_output=True, text=True).stdout.split("---")[0]
write_results("vspaero", version.strip() + " (OpenVSP 3.54.0)", records,
              "Wall clock of one vspaero -omp 1 process per sample (geometry read, setup, "
              "solve, output files). Fixed wake. Adjoint gives node gradients of the six "
              "force and moment components.")
