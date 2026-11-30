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

"""Shared geometry, timing protocol and result I/O for the solver comparison.

Every adapter builds the same wing from ``config.json``: a straight-tapered,
leading-edge-swept, untwisted flat wing discretized with uniform chordwise and
uniform spanwise spacing. A lattice is ``(nc, ns)``: ``nc`` chordwise panels and
``ns`` spanwise panels on each semispan, so a full-span lattice has
``2 * nc * ns`` panels.
"""

from __future__ import annotations

import json
import os
import platform
import subprocess
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
CONFIG = json.loads((HERE / "config.json").read_text())
WING = CONFIG["wing"]
REF = CONFIG["reference"]
FLIGHT = CONFIG["flight"]
TIMING = CONFIG["timing"]


def panels(nc: int, ns: int) -> int:
    return 2 * nc * ns


def le_x(y):
    return np.abs(y) * np.tan(np.deg2rad(WING["le_sweep_deg"]))


def chord(y):
    eta = np.abs(y) / WING["semispan"]
    return WING["root_chord"] + (WING["tip_chord"] - WING["root_chord"]) * eta


def full_span_mesh(nc: int, ns: int) -> np.ndarray:
    """Nodes of the full-span lattice, shape (nc+1, 2ns+1, 3), y ascending."""
    y = np.linspace(-WING["semispan"], WING["semispan"], 2 * ns + 1)
    xi = np.linspace(0.0, 1.0, nc + 1)
    mesh = np.zeros((nc + 1, 2 * ns + 1, 3))
    mesh[:, :, 0] = le_x(y)[None, :] + xi[:, None] * chord(y)[None, :]
    mesh[:, :, 1] = y[None, :]
    return mesh


def timed(fn, *, max_repeats=None):
    """Run ``fn`` with the common protocol; return (last result, sample times).

    One untimed warm-up, then repeats until at least ``min_repeats`` samples
    and ``target_seconds`` of sampling have accumulated, capped at
    ``max_repeats``. When the warm-up alone takes longer than
    ``single_sample_seconds``, one timed sample follows it and is the only one
    reported.
    """
    max_repeats = max_repeats or TIMING["max_repeats"]
    for _ in range(TIMING["warmups"]):
        t0 = time.perf_counter()
        result = fn()
        warm = time.perf_counter() - t0
    times = []
    start = time.perf_counter()
    single = warm > TIMING["single_sample_seconds"]
    while not times or (not single and (len(times) < TIMING["min_repeats"] or (
        len(times) < max_repeats and time.perf_counter() - start < TIMING["target_seconds"]
    ))):
        t0 = time.perf_counter()
        result = fn()
        times.append(time.perf_counter() - t0)
    return result, times


def stop_ladder(times) -> bool:
    """A lattice this slow ends the code's ladder: the next is 4-8x costlier."""
    return times[0] > TIMING["stop_ladder_seconds"]


def single_thread_env() -> dict:
    env = dict(os.environ)
    for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                "VECLIB_MAXIMUM_THREADS", "RAYON_NUM_THREADS", "JULIA_NUM_THREADS"):
        env[key] = "1"
    return env


def machine() -> dict:
    def sysctl(key):
        try:
            return subprocess.run(["sysctl", "-n", key], capture_output=True,
                                  text=True, check=True).stdout.strip()
        except (OSError, subprocess.CalledProcessError):
            return ""

    return {"cpu": sysctl("machdep.cpu.brand_string") or platform.processor(),
            "cores": sysctl("hw.ncpu"), "memory_bytes": sysctl("hw.memsize"),
            "os": platform.platform()}


def write_results(code: str, version: str, records: list, notes: str = "") -> Path:
    out = HERE / "results" / f"{code}.json"
    out.write_text(json.dumps({"code": code, "version": version, "notes": notes,
                               "machine": machine(), "config": CONFIG,
                               "records": records}, indent=1))
    return out


def record(nc, ns, kind, times=None, error=None, **values) -> dict:
    rec = {"nc": nc, "ns": ns, "panels": panels(nc, ns), "kind": kind}
    if times:
        rec["times"] = times
        rec["median"] = float(np.median(times))
    if error:
        rec["error"] = error
    rec.update(values)
    print(json.dumps({k: v for k, v in rec.items() if k != "times"}), flush=True)
    return rec
