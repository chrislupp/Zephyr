/*
    Project Zephyr

    Copyright 2024-2026, Christopher A. Lupp

    This program is free software: you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    This work has been cleared for public release, distribution unlimited, case
    number: AFRL-2026-2198.

    The views expressed are those of the authors and do not reflect the
    official guidance or position of the United States Government, the
    Department of Defense or of the United States Air Force.

    Statement from DoD: The Appearance of external hyperlinks does not
    constitute endorsement by the United States Department of Defense (DoD) of
    the linked websites, of the information, products, or services contained
    therein. The DoD does not exercise any editorial, security, or other
    control over the information you may find at these locations.
*/

//! Vortex-lattice generation, influence matrices, and primal solver.

pub(crate) mod control;
mod influence;
pub(crate) mod kernel;
pub(crate) mod lanes;
mod lattice;
mod types;
mod vlm;

pub use influence::{InfluenceMatrixBuilder, SymmetryConfig, horseshoe_vortex_velocity};
pub use lattice::VortexLattice;
pub(crate) use lattice::chordwise_spacing;
pub use types::{
    ControlSurfaceInfluence, FlightCondition, HorseshoeVortex, SolutionState, Strip,
    SurfaceMeshInfo,
};
pub use vlm::VortexLatticeSolver;
