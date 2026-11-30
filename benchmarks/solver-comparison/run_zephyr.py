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

"""Zephyr: native release build of zephyr/, serial (no `parallel` feature)."""

import json
import subprocess

from common import CONFIG, HERE, record, single_thread_env, stop_ladder, write_results

ROOT = HERE / "zephyr"
subprocess.run(["cargo", "build", "--release", "--quiet"], cwd=ROOT, check=True)
BIN = ROOT / "target" / "release" / "zephyr-solver-comparison"
version = subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=HERE,
                         capture_output=True, text=True).stdout.strip()

records = []
for kind in ("function", "gradient"):
    for nc, ns in CONFIG["lattices"]:
        try:
            out = subprocess.run([str(BIN), str(nc), str(ns), kind], env=single_thread_env(),
                                 capture_output=True, text=True, check=True, timeout=1800)
        except subprocess.SubprocessError as exc:
            records.append(record(nc, ns, kind, error=str(exc)[:300]))
            break
        data = json.loads(out.stdout)
        records.append(record(nc, ns, kind, times=data.pop("times"), **data))
        if stop_ladder(records[-1]["times"]):
            break
write_results("zephyr", f"zephyr-vlm, commit {version}", records,
              "Analysis::from_mesh + evaluate per sample; SolverMode::Full, no symmetry "
              "accelerations; gradients by adjoint w.r.t. alpha and all half-mesh nodes.")
