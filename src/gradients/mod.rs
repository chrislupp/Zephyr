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

//! Analytical kernels, adjoints, and geometry sensitivities.

mod adjoint;
mod aic;
mod biot_savart;
mod calculator;
pub(crate) mod core_radius;
mod coupled;
mod forces;
pub(crate) mod geometry_adjoint;
#[cfg(feature = "geometry-products")]
mod geometry_products;
mod mach;
pub(crate) mod section_geometry;
mod selection;
mod trefftz;

pub use adjoint::{AdjointSolver, TotalDerivative};
pub use aic::{
    AicElementGradient, aic_column_gradient, aic_element_gradient, aic_row_gradient,
    velocity_column_gradient, velocity_row_gradient,
};
pub use biot_savart::{
    HorseshoeVelocityJacobians, horseshoe_velocity_core_derivative, horseshoe_velocity_jacobians,
    horseshoe_velocity_pg_derivative, horseshoe_velocity_vjp_bound_left,
    horseshoe_velocity_vjp_bound_right, horseshoe_velocity_vjp_field_point,
};
pub use calculator::{
    AeroGradients, ControlGradient, FullGradients, GeometryGradients, GeometryVariable,
    GradientCalculator, MeshNodeGradients, SectionGeometryGradients, SurfaceMeshNodeGradients,
};
#[cfg(feature = "bora")]
pub use coupled::ProfileCotangents;
pub use coupled::{
    MeshControlCotangent, MeshNodeCotangent, StripLoadAdjoint, StripLoadCotangent,
    StripLoadOperatingDerivatives,
};
pub use forces::{
    ForceCoefficientGradients, force_alpha_gradient, force_beta_gradient,
    force_circulation_gradient, force_geometry_jvp, force_induced_velocity_gradient,
    selected_force_circulation_gradients,
};
#[cfg(feature = "geometry-products")]
pub use geometry_products::{MeshLinearization, MeshNodeDirection, StripLoadTangent};
pub use section_geometry::{interpolated_twist_jvp, panel_normal_jvp};
pub use selection::{AeroOutput, OutputSelection};
pub use trefftz::{
    TrefftzCirculationGradients, TrefftzGeometryCotangent, trefftz_circulation_gradients,
    trefftz_geometry_jvp, trefftz_geometry_vjp,
};
