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

"""AVL geometry file for the benchmark wing (shared by AVL and OptVL)."""


from common import FLIGHT, REF, WING, le_x


def avl_text(nc: int, ns: int) -> str:
    s = WING["semispan"]
    return f"""Benchmark wing
#Mach
{FLIGHT['mach']}
#IYsym IZsym Zsym
0 0 0.0
#Sref Cref Bref
{REF['area']} {REF['chord']} {REF['span']}
#Xref Yref Zref
0.0 0.0 0.0
#CDp
0.0
SURFACE
Wing
#Nchord Cspace Nspan Sspace
{nc} 0.0 {ns} 0.0
YDUPLICATE
0.0
SECTION
#Xle Yle Zle Chord Ainc
0.0 0.0 0.0 {WING['root_chord']} 0.0
SECTION
{float(le_x(s))!r} {s} 0.0 {WING['tip_chord']} 0.0
"""
