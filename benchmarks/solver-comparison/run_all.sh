#!/usr/bin/env bash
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

# Runs every adapter in sequence on an otherwise idle machine. Each writes
# results/<code>.json. Paths to the external codes are taken from the
# environment; see README.md.
set -euo pipefail
cd "$(dirname "$0")"
JULIA=${JULIA:-julia}
python3 run_zephyr.py
python3 run_avl.py
OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 run_optvl.py
(cd julia && JULIA_NUM_THREADS=1 "$JULIA" --project=. -e 'using Pkg; Pkg.instantiate()' \
    && JULIA_NUM_THREADS=1 "$JULIA" --project=. run_vortexlattice.jl)
OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 run_oas.py
python3 run_vspaero.py
python3 run_dust.py
