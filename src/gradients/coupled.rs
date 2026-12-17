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

//! Reverse-mode sensitivities of per-strip loads to the lattice geometry.
//!
//! The aerodynamic coefficient adjoints behind [`GradientCalculator`] answer
//! "how does one scalar coefficient move when the mesh moves". An aeroelastic
//! coupling
//! asks something else: it needs the derivative of every *strip's* resultant
//! force and moment with respect to every mesh node, because those resultants
//! are what the structure feels.
//!
//! Rather than hand out that full tensor, this module takes the contraction the
//! caller wants. A [`StripLoadCotangent`] is one linear functional of the strip
//! loads; the adjoint returns the matching cotangent on the surface mesh nodes.
//! A coupled Jacobian is `ndof` such functionals, one per structural residual
//! row, and they are all carried through the same batched adjoint solve and the
//! same single sweep over vortex pairs.
//!
//! Everything here is reverse mode. There is no tangent solve and no forward
//! geometry JVP on this path — the batched transpose solve costs the same as a
//! forward one would, since the seed is `nvortex x ndof` either way.
//!
//! [`GradientCalculator`]: super::GradientCalculator

use crate::core::{Mat3, MatX, Scalar, SymmetryType, Vec3, VecX};
use crate::error::{Result, ZephyrError};
use crate::geometry::MeshInput;
use crate::solver::{FlightCondition, VortexLattice, VortexLatticeSolver};

use super::biot_savart::HorseshoeDerivatives;
use super::core_radius::SourceCore;
use super::geometry_adjoint::{normalized_direction, reflected_direction};
use super::{AdjointSolver, TotalDerivative};

#[cfg(feature = "bora")]
use crate::viscous::{ProfileDrag, ProfilePullback};

/// Per functional, per strip, the profile-drag pullback of a strip that has one.
#[cfg(feature = "bora")]
pub type ProfileCotangents = Vec<Vec<Option<ProfilePullback>>>;

/// One linear functional of a lattice's strip loads.
///
/// The two vectors are the cotangents of each strip's resultant force and of
/// its resultant moment, so the functional is
///
/// ```text
/// phi = sum_s ( force[s] . F_s + moment[s] . M_s )
/// ```
///
/// with `F_s` the sum of the strip's panel forces and `M_s` their moment about
/// that strip's moment point. Both are the raw Kutta–Joukowski sums, not the
/// area- and chord-normalized coefficients [`StripLoads`] reports, so a caller
/// working in physical units folds its dynamic pressure into the cotangents.
///
/// [`StripLoads`]: crate::aero::StripLoads
#[derive(Clone, Debug, Default)]
pub struct StripLoadCotangent {
    /// Cotangent of each strip's resultant force.
    pub force: Vec<Vec3>,
    /// Cotangent of each strip's resultant moment.
    pub moment: Vec<Vec3>,
}

impl StripLoadCotangent {
    /// A zeroed cotangent for a lattice with `strip_count` strips.
    #[must_use]
    pub fn zeros(strip_count: usize) -> Self {
        Self {
            force: vec![Vec3::zeros(); strip_count],
            moment: vec![Vec3::zeros(); strip_count],
        }
    }
}

/// Cotangents of a mesh's node coordinates.
#[derive(Clone, Debug, Default)]
pub struct MeshNodeCotangent {
    /// One entry per input surface, laid out like [`SurfaceMesh::nodes`] —
    /// row major, `i * (ny + 1) + j`.
    ///
    /// [`SurfaceMesh::nodes`]: crate::geometry::SurfaceMesh::nodes
    pub surfaces: Vec<Vec<Vec3>>,
}

/// Derivatives of one strip-load functional with respect to every scalar
/// operating variable, from [`StripLoadAdjoint::operating_cotangents`].
///
/// Angles and control commands are radians; rates are the solver's normalized
/// body rates.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct StripLoadOperatingDerivatives {
    /// Per radian of angle of attack.
    pub by_alpha: Scalar,
    /// Per radian of sideslip.
    pub by_beta: Scalar,
    /// Per unit Mach number, through the Prandtl–Glauert factor.
    pub by_mach: Scalar,
    /// Per unit normalized roll rate.
    pub by_roll_rate: Scalar,
    /// Per unit normalized pitch rate.
    pub by_pitch_rate: Scalar,
    /// Per unit normalized yaw rate.
    pub by_yaw_rate: Scalar,
    /// Per unit motion of the solver's reference point, about which the body
    /// rates turn. Zero at zero rates. The strip moment points are separate
    /// and are held fixed.
    pub by_reference_point: Vec3,
    /// Per radian of every named command, sorted like the lattice's control
    /// list.
    pub by_controls: Vec<(String, Scalar)>,
}

/// Derivatives of one strip-load functional with respect to one mesh
/// control's own definition, from
/// [`StripLoadAdjoint::mesh_control_cotangents`].
#[derive(Clone, Debug, PartialEq)]
pub struct MeshControlCotangent {
    /// Index of the surface in [`MeshInput::surfaces`].
    pub surface: usize,
    /// Index of the control in that surface's
    /// [`controls`](crate::geometry::SurfaceMesh::controls).
    pub control: usize,
    /// With respect to the control's gain.
    pub by_gain: Scalar,
    /// With respect to its hinge coordinate at every spanwise node station.
    pub by_hinge: Vec<Scalar>,
}

/// Cotangents of the lattice's own geometry, three components per vortex.
///
/// Columns are the caller's functionals; rows are laid out `3 * vortex + d`,
/// matching the velocity-influence matrix. `local_chord` has one row per
/// vortex: the strip chord each panel's other-component core radius reads.
struct LatticeCotangents {
    bound_left: MatX,
    bound_right: MatX,
    control_point: MatX,
    normal: MatX,
    local_chord: MatX,
}

impl LatticeCotangents {
    fn zeros(vortex_count: usize, columns: usize) -> Self {
        Self {
            bound_left: MatX::zeros(3 * vortex_count, columns),
            bound_right: MatX::zeros(3 * vortex_count, columns),
            control_point: MatX::zeros(3 * vortex_count, columns),
            normal: MatX::zeros(3 * vortex_count, columns),
            local_chord: MatX::zeros(vortex_count, columns),
        }
    }
}

/// Reverse-mode adjoint of a solved lattice's per-strip loads.
///
/// Built against a converged solution, it turns cotangents of the strip
/// resultants into cotangents of the surface mesh nodes, carrying both the
/// explicit Kutta–Joukowski geometry dependence and the implicit one through the
/// circulation.
///
/// # Restrictions
///
/// The same ones the mesh-node coefficient gradients carry, for the same
/// reasons: symmetry planes and section drag polars each add a geometry path
/// this module does not represent, and returning a
/// derivative that silently omits one is worse than refusing. Mirror a wing
/// explicitly rather than through a symmetry plane.
///
/// With the `bora` feature, [`with_profiles`](Self::with_profiles) attaches
/// lift-matched profile drag to the strips instead, whose paths it does carry.
pub struct StripLoadAdjoint<'a> {
    solver: &'a VortexLatticeSolver,
    condition: &'a FlightCondition,
    /// The point each strip's moment cotangent is taken about.
    moment_points: Vec<Vec3>,
    /// Total velocity at each bound-force point, freestream plus induced.
    velocity: Vec<Vec3>,
    /// Kutta–Joukowski force on each panel.
    panel_force: Vec<Vec3>,
    prandtl_glauert: Scalar,
    /// Profile drag on each strip, empty when none is attached.
    #[cfg(feature = "bora")]
    profiles: Vec<Option<ProfileDrag>>,
}

impl<'a> StripLoadAdjoint<'a> {
    /// Builds the adjoint against a solved lattice.
    ///
    /// # Arguments
    ///
    /// * `solver` — Solver holding a valid solution and its AIC factorization.
    /// * `condition` — The flight condition the solution was produced at.
    /// * `moment_points` — One point per strip, the moment cotangents are taken
    ///   about these.
    ///
    /// # Errors
    ///
    /// Returns [`ZephyrError::InvalidSolution`] when the solution is stale, and
    /// [`ZephyrError::InvalidGeometry`] or
    /// [`ZephyrError::InvalidFlightCondition`] for the unsupported cases listed
    /// above or a moment-point count that does not match the lattice.
    pub fn new(
        solver: &'a VortexLatticeSolver,
        condition: &'a FlightCondition,
        moment_points: &[Vec3],
    ) -> Result<Self> {
        if !solver.solution().is_valid {
            return Err(ZephyrError::InvalidSolution);
        }
        solver.check_solved_condition(condition)?;
        if solver.symmetry().y_symmetry != SymmetryType::None
            || solver.symmetry().z_symmetry != SymmetryType::None
        {
            return Err(ZephyrError::InvalidGeometry(
                "strip load adjoints require explicit mirrored lattice geometry".into(),
            ));
        }
        if solver
            .mesh()
            .strips()
            .iter()
            .any(|strip| strip.has_viscous_data)
        {
            return Err(ZephyrError::InvalidGeometry(
                "strip load adjoints do not yet support section drag polars; the strip \
                 area and lift-coefficient sensitivities they need are not represented"
                    .into(),
            ));
        }
        let mesh = solver.mesh();
        if moment_points.len() != mesh.strip_count() {
            return Err(ZephyrError::InvalidGeometry(format!(
                "{} moment points for {} strips",
                moment_points.len(),
                mesh.strip_count()
            )));
        }

        let solution = solver.solution();
        let freestream = VortexLatticeSolver::freestream_direction(condition);
        let count = mesh.vortex_count();
        let mut velocity = Vec::with_capacity(count);
        let mut panel_force = Vec::with_capacity(count);
        for (index, vortex) in mesh.vortices().iter().enumerate() {
            let induced = if solution.induced_velocity.nrows() > index {
                Vec3::new(
                    solution.induced_velocity[(index, 0)],
                    solution.induced_velocity[(index, 1)],
                    solution.induced_velocity[(index, 2)],
                )
            } else {
                Vec3::zeros()
            };
            let total = freestream + induced;
            let line = vortex.bound_vortex_right - vortex.bound_vortex_left;
            velocity.push(total);
            panel_force.push(2.0 * solution.circulation[index] * total.cross(&line));
        }

        Ok(Self {
            solver,
            condition,
            moment_points: moment_points.to_vec(),
            velocity,
            panel_force,
            prandtl_glauert: prandtl_glauert_factor(solver.current_mach()),
            #[cfg(feature = "bora")]
            profiles: Vec::new(),
        })
    }

    /// Each strip's inviscid resultant force, the raw Kutta–Joukowski sum of
    /// its panel forces divided by dynamic pressure.
    ///
    /// Available with the `bora` feature. This is the
    /// [`ProfileInput::inviscid_force`](crate::viscous::ProfileInput::inviscid_force)
    /// each strip's profile drag is matched to.
    #[cfg(feature = "bora")]
    #[must_use]
    pub fn strip_forces(&self) -> Vec<Vec3> {
        self.resultant_forces()
    }

    /// Attaches lift-matched profile drag, one entry per strip, evaluated at
    /// this adjoint's solution and flight condition.
    ///
    /// Available with the `bora` feature. Every pullback then differentiates
    /// the strip loads *plus* the profile drag, acting at each strip's quarter
    /// chord: through the strip geometry, the inviscid lift the drag is matched
    /// to (and so the circulation), the flight angles and the controls. A
    /// `None` strip carries no profile drag.
    ///
    /// # Errors
    ///
    /// Returns [`ZephyrError::InvalidGeometry`] when the count does not match
    /// the strips, the lattice was not built from a [`MeshInput`], or a
    /// profile's corners are not that strip's mesh nodes as
    /// [`strip_corners`](crate::viscous::strip_corners) gives them; and
    /// [`ZephyrError::InvalidFlightCondition`] when the flight condition has
    /// nonzero angular rates, which the profile drag does not model.
    #[cfg(feature = "bora")]
    pub fn with_profiles(mut self, profiles: Vec<Option<ProfileDrag>>) -> Result<Self> {
        if profiles.len() != self.mesh().strip_count() {
            return Err(ZephyrError::InvalidGeometry(format!(
                "{} profile-drag entries for {} strips",
                profiles.len(),
                self.mesh().strip_count()
            )));
        }
        if self.condition.roll_rate != 0.0
            || self.condition.pitch_rate != 0.0
            || self.condition.yaw_rate != 0.0
        {
            return Err(ZephyrError::InvalidFlightCondition(
                "profile-drag adjoints require zero angular rates".into(),
            ));
        }
        let input = self.mesh().mesh_input().ok_or_else(|| {
            ZephyrError::InvalidGeometry(
                "profile-drag adjoints require a lattice built from a mesh input".into(),
            )
        })?;
        let corners = crate::viscous::strip_corners(input);
        let matches = corners.len() == profiles.len()
            && profiles.iter().zip(&corners).all(|(profile, corners)| {
                profile.as_ref().is_none_or(|profile| {
                    profile
                        .corners()
                        .iter()
                        .zip(corners)
                        .all(|(a, b)| (a - b).norm() <= 1e-12 * (1.0 + b.norm()))
                })
            });
        if !matches {
            return Err(ZephyrError::InvalidGeometry(
                "profile-drag corners do not match the solved lattice's strips".into(),
            ));
        }
        self.profiles = profiles;
        Ok(self)
    }

    /// The profile-drag pullback of every strip, one row per functional.
    ///
    /// Available with the `bora` feature. Every other pullback already folds
    /// these in; this exposes the parameters the lattice has no notion of —
    /// airspeed, viscosity and Bora's airfoil inputs, such as the Kulfan (CST)
    /// weights — for a caller to chain itself. Needs no solve. Empty rows when
    /// no profiles are attached.
    ///
    /// # Errors
    ///
    /// Returns [`ZephyrError::InvalidGeometry`] if a cotangent's length does
    /// not match the strip count.
    #[cfg(feature = "bora")]
    pub fn profile_cotangents(&self, columns: &[StripLoadCotangent]) -> Result<ProfileCotangents> {
        self.check_columns(columns)?;
        Ok(self.profile_pullbacks(columns).map_or_else(
            || vec![Vec::new(); columns.len()],
            |(_, pullbacks)| pullbacks,
        ))
    }

    /// The raw seeds the inviscid adjoint must carry, and each strip's
    /// pullback, or `None` when no profiles are attached.
    ///
    /// A profile's drag reads the strip's inviscid force through its lift
    /// coefficient, so its pullback adds a seed on that force; everything
    /// downstream of the inviscid loads then carries it unchanged.
    #[cfg(feature = "bora")]
    fn profile_pullbacks(
        &self,
        columns: &[StripLoadCotangent],
    ) -> Option<(Vec<StripLoadCotangent>, ProfileCotangents)> {
        if self.profiles.is_empty() {
            return None;
        }
        let mut raw = columns.to_vec();
        let pullbacks = raw
            .iter_mut()
            .map(|column| {
                self.profiles
                    .iter()
                    .enumerate()
                    .map(|(strip, profile)| {
                        let pullback = profile.as_ref()?.pullback(
                            column.force[strip],
                            column.moment[strip],
                            self.moment_points[strip],
                        );
                        column.force[strip] += pullback.inviscid_force;
                        Some(pullback)
                    })
                    .collect()
            })
            .collect();
        Some((raw, pullbacks))
    }

    /// Scatters the profiles' corner cotangents onto the mesh nodes.
    #[cfg(feature = "bora")]
    fn add_profile_nodes(
        input: &MeshInput,
        pullbacks: Option<ProfileCotangents>,
        mut result: Vec<MeshNodeCotangent>,
    ) -> Vec<MeshNodeCotangent> {
        let Some(pullbacks) = pullbacks else {
            return result;
        };
        let strips = crate::viscous::strip_nodes(input);
        for (out, row) in result.iter_mut().zip(pullbacks) {
            for (strip, pullback) in strips.iter().zip(row) {
                let Some(pullback) = pullback else { continue };
                for (&node, corner) in strip.nodes.iter().zip(pullback.corners) {
                    out.surfaces[strip.surface][node] += if strip.mirrored {
                        reflected_direction(corner)
                    } else {
                        corner
                    };
                }
            }
        }
        result
    }

    /// Rejects cotangents whose length does not match the strip count.
    fn check_columns(&self, columns: &[StripLoadCotangent]) -> Result<()> {
        let count = self.mesh().strip_count();
        if columns
            .iter()
            .any(|column| column.force.len() != count || column.moment.len() != count)
        {
            return Err(ZephyrError::InvalidGeometry(
                "strip load cotangent length does not match the solved lattice".into(),
            ));
        }
        Ok(())
    }

    /// Each strip's resultant force and its moment about that strip's moment
    /// point, both divided by dynamic pressure: the quantities a
    /// [`StripLoadCotangent`] contracts, in strip order.
    ///
    /// With profile drag attached (the `bora` feature) each strip's drag is
    /// included, acting at its quarter chord, as it is in every pullback.
    #[must_use]
    pub fn strip_loads(&self) -> (Vec<Vec3>, Vec<Vec3>) {
        let mesh = self.mesh();
        let mut forces = Vec::with_capacity(mesh.strip_count());
        let mut moments = Vec::with_capacity(mesh.strip_count());
        for (strip_index, strip) in mesh.strips().iter().enumerate() {
            let point = self.moment_points[strip_index];
            let mut force = Vec3::zeros();
            let mut moment = Vec3::zeros();
            for index in strip.first_vortex_index..strip.first_vortex_index + strip.num_vortices {
                let panel = self.panel_force[index];
                force += panel;
                moment += (mesh.vortices()[index].bound_vortex_center - point).cross(&panel);
            }
            #[cfg(feature = "bora")]
            if let Some(profile) = self.profiles.get(strip_index).and_then(Option::as_ref) {
                force += profile.force;
                moment += (profile.point - point).cross(&profile.force);
            }
            forces.push(force);
            moments.push(moment);
        }
        (forces, moments)
    }

    /// Derivatives of each strip-load functional with respect to every scalar
    /// operating variable, from one batched transpose solve.
    ///
    /// The angles and commands are those of
    /// [`flight_condition_cotangents`](Self::flight_condition_cotangents) and
    /// [`control_cotangents`](Self::control_cotangents). Mach reaches the
    /// loads through the induced velocity at the bound vortices and through
    /// the influence matrix; the body rates and the reference point they turn
    /// about reach them through the flow-tangency right-hand side alone, since
    /// the Kutta–Joukowski force is built on the freestream and induced
    /// velocity.
    ///
    /// # Errors
    ///
    /// Returns [`ZephyrError::InvalidGeometry`] if a cotangent's length does
    /// not match the strip count, and propagates adjoint solve failures.
    pub fn operating_cotangents(
        &self,
        columns: &[StripLoadCotangent],
    ) -> Result<Vec<StripLoadOperatingDerivatives>> {
        let mesh = self.mesh();
        self.check_columns(columns)?;
        if columns.is_empty() {
            return Ok(Vec::new());
        }
        #[cfg(feature = "bora")]
        let (raw, pullbacks) = self.profile_pullbacks(columns).unzip();
        #[cfg(feature = "bora")]
        let columns = raw.as_deref().unwrap_or(columns);

        let (panel_seed, velocity_seed) = self.panel_cotangents(columns);
        let circulation_gradients = self.circulation_gradients(&panel_seed, &velocity_seed);
        let adjoints = AdjointSolver::new(self.solver)?.solve_batched(&circulation_gradients)?;

        let (sin_alpha, cos_alpha) = self.condition.alpha.sin_cos();
        let (sin_beta, cos_beta) = self.condition.beta.sin_cos();
        let by_alpha = Vec3::new(-sin_alpha * cos_beta, 0.0, cos_alpha * cos_beta);
        let by_beta = Vec3::new(-cos_alpha * sin_beta, cos_beta, -sin_alpha * sin_beta);
        let omega = Vec3::new(
            self.condition.roll_rate,
            self.condition.pitch_rate,
            self.condition.yaw_rate,
        );
        let circulation = &self.solver.solution().circulation;
        let mach_control =
            super::mach::velocity_influence_mach_derivative_times(self.solver, false, circulation);
        let mach_bound =
            super::mach::velocity_influence_mach_derivative_times(self.solver, true, circulation);
        let reference = *self.solver.reference_point();

        let mut out = vec![StripLoadOperatingDerivatives::default(); columns.len()];
        for (index, (vortex, normal)) in mesh
            .vortices()
            .iter()
            .zip(self.solver.linearized_normals())
            .enumerate()
        {
            let at = |vector: &VecX| {
                Vec3::new(
                    vector[3 * index],
                    vector[3 * index + 1],
                    vector[3 * index + 2],
                )
            };
            let arm = vortex.control_point - reference;
            for (column, total) in out.iter_mut().enumerate() {
                let seed = read(&velocity_seed, index, column);
                let lambda = adjoints[(index, column)];
                total.by_alpha += seed.dot(&by_alpha);
                total.by_beta += seed.dot(&by_beta);
                total.by_mach +=
                    seed.dot(&at(&mach_bound)) - lambda * normal.dot(&at(&mach_control));
                if vortex.affected_by_freestream {
                    total.by_alpha -= lambda * normal.dot(&by_alpha);
                    total.by_beta -= lambda * normal.dot(&by_beta);
                    total.by_roll_rate -= lambda * normal.dot(&Vec3::x().cross(&arm));
                    total.by_pitch_rate -= lambda * normal.dot(&Vec3::y().cross(&arm));
                    total.by_yaw_rate -= lambda * normal.dot(&Vec3::z().cross(&arm));
                    for axis in 0..3 {
                        let mut unit = Vec3::zeros();
                        unit[axis] = 1.0;
                        total.by_reference_point[axis] += lambda * normal.dot(&omega.cross(&unit));
                    }
                }
            }
        }
        #[cfg(feature = "bora")]
        for (total, row) in out.iter_mut().zip(pullbacks.into_iter().flatten()) {
            for pullback in row.into_iter().flatten() {
                total.by_alpha += pullback.alpha;
                total.by_beta += pullback.beta;
            }
        }
        for name in mesh.control_surface_names() {
            let rhs = self
                .solver
                .control_residual_derivative(self.condition, name)?;
            for (column, total) in out.iter_mut().enumerate() {
                total
                    .by_controls
                    .push((name.clone(), adjoints.column(column).dot(&rhs)));
            }
        }
        Ok(out)
    }

    /// Derivatives of each strip-load functional with respect to every mesh
    /// control's gain and hinge line, one list per functional in surface then
    /// control order.
    ///
    /// A control moves no node and no vortex; it turns the boundary-condition
    /// normals, so these derivatives reach the loads through the circulation
    /// alone and need no sweep over vortex pairs. A control whose gain is zero
    /// rotates nothing and reports zeros.
    ///
    /// # Errors
    ///
    /// Returns [`ZephyrError::InvalidMesh`] if `input` does not describe the
    /// solved lattice, [`ZephyrError::InvalidGeometry`] if a cotangent's
    /// length does not match the strip count, and propagates adjoint solve
    /// failures.
    pub fn mesh_control_cotangents(
        &self,
        input: &MeshInput,
        columns: &[StripLoadCotangent],
    ) -> Result<Vec<Vec<MeshControlCotangent>>> {
        if self.mesh().mesh_input() != Some(input) {
            return Err(ZephyrError::InvalidMesh(
                "mesh input does not describe the solved lattice".into(),
            ));
        }
        let mesh = self.mesh();
        self.check_columns(columns)?;
        if columns.is_empty() {
            return Ok(Vec::new());
        }
        #[cfg(feature = "bora")]
        let raw = self.profile_pullbacks(columns).map(|(raw, _)| raw);
        #[cfg(feature = "bora")]
        let columns = raw.as_deref().unwrap_or(columns);

        let (panel_seed, velocity_seed) = self.panel_cotangents(columns);
        let circulation_gradients = self.circulation_gradients(&panel_seed, &velocity_seed);
        let adjoints = AdjointSolver::new(self.solver)?.solve_batched(&circulation_gradients)?;

        // The rotated normal's cotangent is minus the adjoint times the total
        // velocity at the control point, as in the pairwise sweep.
        let induced = self.solver.control_velocity_matrix() * &self.solver.solution().circulation;
        let freestream = VortexLatticeSolver::freestream_direction(self.condition);
        let omega = Vec3::new(
            self.condition.roll_rate,
            self.condition.pitch_rate,
            self.condition.yaw_rate,
        );
        let velocities: Vec<Vec3> = mesh
            .vortices()
            .iter()
            .enumerate()
            .map(|(row, target)| {
                let mut velocity =
                    Vec3::new(induced[3 * row], induced[3 * row + 1], induced[3 * row + 2]);
                if target.affected_by_freestream {
                    velocity += freestream
                        + omega.cross(&(target.control_point - self.solver.reference_point()));
                }
                velocity
            })
            .collect();
        let mut result = Vec::with_capacity(columns.len());
        for column in 0..columns.len() {
            let mut cotangents = super::geometry_adjoint::LatticeCotangents::zeros(mesh);
            for (row, vortex) in mesh.vortices().iter().enumerate() {
                let (_, axes, gains) = crate::solver::control::normal_vjp_with_gains(
                    vortex.normal_at_control_point,
                    -adjoints[(row, column)] * velocities[row],
                    &mesh.control_influences()[row],
                    self.condition,
                );
                cotangents.control_axes[row] = axes;
                cotangents.control_gains[row] = gains;
            }
            let mut per_control = Vec::new();
            for (surface_index, surface) in input.surfaces.iter().enumerate() {
                for (control_index, control) in surface.controls.iter().enumerate() {
                    let (by_gain, by_hinge) = if control.gain.abs() <= crate::core::EPSILON {
                        (0.0, vec![0.0; surface.ny + 1])
                    } else {
                        super::geometry_adjoint::scatter_mesh_control_cotangents(
                            input,
                            mesh,
                            surface_index,
                            control_index,
                            &cotangents,
                        )?
                    };
                    per_control.push(MeshControlCotangent {
                        surface: surface_index,
                        control: control_index,
                        by_gain,
                        by_hinge,
                    });
                }
            }
            result.push(per_control);
        }
        Ok(result)
    }

    /// Each strip's resultant Kutta–Joukowski force.
    #[cfg(any(feature = "bora", feature = "geometry-products"))]
    fn resultant_forces(&self) -> Vec<Vec3> {
        self.mesh()
            .strips()
            .iter()
            .map(|strip| {
                self.panel_force
                    [strip.first_vortex_index..strip.first_vortex_index + strip.num_vortices]
                    .iter()
                    .sum()
            })
            .collect()
    }

    /// The lattice the adjoint was built against.
    #[must_use]
    pub fn mesh(&self) -> &VortexLattice {
        self.solver.mesh()
    }

    /// Cotangents of the surface mesh nodes, one per input functional.
    ///
    /// The result mirrors `input.surfaces`: entry `column` holds, for each
    /// surface, one [`Vec3`] per mesh node. A duplicated surface contributes to
    /// its original's nodes, since that is where its lattice came from.
    ///
    /// # Arguments
    ///
    /// * `input` — The mesh the lattice was built from.
    /// * `columns` — One strip-load cotangent per functional.
    ///
    /// # Errors
    ///
    /// Returns [`ZephyrError::InvalidGeometry`] if a cotangent's length does not
    /// match the strip count or if the mesh does not describe this lattice, and
    /// propagates adjoint solve failures.
    pub fn mesh_node_cotangents(
        &self,
        input: &MeshInput,
        columns: &[StripLoadCotangent],
    ) -> Result<Vec<MeshNodeCotangent>> {
        if self.mesh().mesh_input() != Some(input) {
            return Err(ZephyrError::InvalidMesh(
                "mesh input does not describe the solved lattice".into(),
            ));
        }
        let mesh = self.mesh();
        self.check_columns(columns)?;
        if columns.is_empty() {
            return Ok(Vec::new());
        }
        #[cfg(feature = "bora")]
        let (raw, pullbacks) = self.profile_pullbacks(columns).unzip();
        #[cfg(feature = "bora")]
        let columns = raw.as_deref().unwrap_or(columns);

        let (panel_seed, velocity_seed) = self.panel_cotangents(columns);
        let circulation_gradients = self.circulation_gradients(&panel_seed, &velocity_seed);
        let adjoints = AdjointSolver::new(self.solver)?.solve_batched(&circulation_gradients)?;

        let mut cotangents = LatticeCotangents::zeros(mesh.vortex_count(), columns.len());
        self.accumulate_explicit(columns, &panel_seed, &mut cotangents);
        self.accumulate_pairwise(&velocity_seed, &adjoints, &mut cotangents);
        let result = self.to_mesh_nodes(input, &cotangents)?;
        #[cfg(feature = "bora")]
        let result = Self::add_profile_nodes(input, pullbacks, result);
        Ok(result)
    }

    /// Cotangents of the strip moment points, one per functional and strip.
    ///
    /// Available with the `geometry-products` feature.
    ///
    /// [`mesh_node_cotangents`](Self::mesh_node_cotangents) holds the moment
    /// points fixed. When they move with the structure — beam control points
    /// on a deforming member — the functional also sees them directly: with
    /// `M_s = sum_i (c_i - p_s) x F_i`, the moment-point cotangent is
    /// `bar(p_s) = bar(M_s) x F_s`, `F_s` the strip's resultant force. The
    /// flow does not depend on where moments are taken, so no solve is needed.
    ///
    /// # Errors
    ///
    /// Returns [`ZephyrError::InvalidGeometry`] if a cotangent's length does
    /// not match the strip count or it holds a non-finite value.
    #[cfg(feature = "geometry-products")]
    pub fn moment_point_cotangents(
        &self,
        columns: &[StripLoadCotangent],
    ) -> Result<Vec<Vec<Vec3>>> {
        let mesh = self.mesh();
        let strip_count = mesh.strip_count();
        if columns.iter().any(|column| {
            column.force.len() != strip_count
                || column.moment.len() != strip_count
                || !column
                    .force
                    .iter()
                    .chain(&column.moment)
                    .all(|v| v.iter().all(|x| x.is_finite()))
        }) {
            return Err(ZephyrError::InvalidGeometry(
                "strip load cotangent does not match the solved lattice or is not finite".into(),
            ));
        }
        #[cfg(not(feature = "bora"))]
        let strip_forces = self.resultant_forces();
        // A profile's drag is moved to the same moment point, so it adds its
        // own force to the strip's.
        #[cfg(feature = "bora")]
        let strip_forces: Vec<Vec3> = self
            .resultant_forces()
            .into_iter()
            .enumerate()
            .map(|(strip, force)| {
                self.profiles
                    .get(strip)
                    .and_then(Option::as_ref)
                    .map_or(force, |profile| force + profile.force)
            })
            .collect();
        Ok(columns
            .iter()
            .map(|column| {
                column
                    .moment
                    .iter()
                    .zip(&strip_forces)
                    .map(|(moment, force)| moment.cross(force))
                    .collect()
            })
            .collect())
    }

    /// Derivatives of the same functionals with respect to the flight
    /// condition, one [`TotalDerivative`] per input functional.
    ///
    /// [`mesh_node_cotangents`](Self::mesh_node_cotangents) answers for the
    /// geometry; this answers for the angles. An aeroelastic coupling needs
    /// both, because the trim state is a design variable alongside the shape,
    /// and it needs them per *strip* rather than per coefficient — which is
    /// what [`GradientCalculator::compute_alpha_gradients`] gives and what a
    /// structure cannot use.
    ///
    /// The angles reach a strip's load twice, and both are here. The freestream
    /// is part of the total velocity the Kutta–Joukowski force is built from,
    /// which is explicit at frozen circulation. And it is the flow-tangency
    /// right-hand side, which moves the circulation itself; that term is the
    /// adjoint's, and it costs the same batched transpose solve
    /// `mesh_node_cotangents` already pays, with no sweep over vortex pairs
    /// after it.
    ///
    /// # Arguments
    ///
    /// * `columns` — One strip-load cotangent per functional.
    ///
    /// # Errors
    ///
    /// Returns [`ZephyrError::InvalidGeometry`] if a cotangent's length does
    /// not match the strip count, and propagates adjoint solve failures.
    ///
    /// [`GradientCalculator::compute_alpha_gradients`]:
    ///     super::GradientCalculator::compute_alpha_gradients
    pub fn flight_condition_cotangents(
        &self,
        columns: &[StripLoadCotangent],
    ) -> Result<Vec<TotalDerivative>> {
        let mesh = self.mesh();
        self.check_columns(columns)?;
        if columns.is_empty() {
            return Ok(Vec::new());
        }
        #[cfg(feature = "bora")]
        let (raw, pullbacks) = self.profile_pullbacks(columns).unzip();
        #[cfg(feature = "bora")]
        let columns = raw.as_deref().unwrap_or(columns);

        let (panel_seed, velocity_seed) = self.panel_cotangents(columns);
        let circulation_gradients = self.circulation_gradients(&panel_seed, &velocity_seed);
        let adjoints = AdjointSolver::new(self.solver)?.solve_batched(&circulation_gradients)?;

        // The freestream is a unit direction; the dynamic pressure that
        // redimensionalizes it is the caller's, exactly as it is for the loads.
        let (sin_alpha, cos_alpha) = self.condition.alpha.sin_cos();
        let (sin_beta, cos_beta) = self.condition.beta.sin_cos();
        let by_alpha = Vec3::new(-sin_alpha * cos_beta, 0.0, cos_alpha * cos_beta);
        let by_beta = Vec3::new(-cos_alpha * sin_beta, cos_beta, -sin_alpha * sin_beta);

        let mut out = vec![TotalDerivative::default(); columns.len()];
        for (index, (vortex, normal)) in mesh
            .vortices()
            .iter()
            .zip(self.solver.linearized_normals())
            .enumerate()
        {
            for (column, total) in out.iter_mut().enumerate() {
                let seed = Vec3::new(
                    velocity_seed[(3 * index, column)],
                    velocity_seed[(3 * index + 1, column)],
                    velocity_seed[(3 * index + 2, column)],
                );
                // Explicit: the force reads the total velocity directly.
                total.by_alpha += seed.dot(&by_alpha);
                total.by_beta += seed.dot(&by_beta);

                // Implicit: `rhs = -n . V`, so the residual's own freestream
                // derivative carries the circulation's change with it. A panel
                // the freestream does not reach contributes nothing.
                if vortex.affected_by_freestream {
                    let lambda = adjoints[(index, column)];
                    total.by_alpha -= lambda * normal.dot(&by_alpha);
                    total.by_beta -= lambda * normal.dot(&by_beta);
                }
            }
        }
        // A profile's drag direction and lift axis follow the freestream.
        #[cfg(feature = "bora")]
        for (total, row) in out.iter_mut().zip(pullbacks.into_iter().flatten()) {
            for pullback in row.into_iter().flatten() {
                total.by_alpha += pullback.alpha;
                total.by_beta += pullback.beta;
            }
        }
        Ok(out)
    }

    /// Derivatives of each strip-load functional with respect to every named
    /// command, in radians. Names are sorted like the lattice's control list.
    /// Includes induced velocity and uses the solved, deflected AIC.
    pub fn control_cotangents(
        &self,
        columns: &[StripLoadCotangent],
    ) -> Result<Vec<Vec<(String, Scalar)>>> {
        self.check_columns(columns)?;
        if columns.is_empty() {
            return Ok(Vec::new());
        }
        // A deflection moves no mesh node, so a profile reaches the controls
        // only through the inviscid lift it is matched to.
        #[cfg(feature = "bora")]
        let raw = self.profile_pullbacks(columns).map(|(raw, _)| raw);
        #[cfg(feature = "bora")]
        let columns = raw.as_deref().unwrap_or(columns);
        let (panel_seed, velocity_seed) = self.panel_cotangents(columns);
        let gradients = self.circulation_gradients(&panel_seed, &velocity_seed);
        let adjoints = AdjointSolver::new(self.solver)?.solve_batched(&gradients)?;
        let mut result = vec![Vec::new(); columns.len()];
        for name in self.mesh().control_surface_names() {
            let rhs = self
                .solver
                .control_residual_derivative(self.condition, name)?;
            for (column, values) in result.iter_mut().enumerate() {
                values.push((name.clone(), adjoints.column(column).dot(&rhs)));
            }
        }
        Ok(result)
    }

    // ========================================================================
    // Load model
    // ========================================================================

    /// Per-panel cotangents of the force and of the total velocity.
    ///
    /// A strip's resultant moment about `p_s` is `sum_i (cp_i - p_s) x F_i`, so
    /// contracting the functional strip by strip leaves one force cotangent per
    /// *panel*,
    ///
    /// ```text
    /// c_i = force[s] + moment[s] x (cp_i - p_s)
    /// ```
    ///
    /// and `phi = sum_i c_i . F_i`. The velocity cotangent follows from
    /// `F_i = 2 gamma_i V_i x l_i`, which is what carries the induced-velocity
    /// dependence into both the circulation gradient and the geometry sweep.
    ///
    /// Both are returned laid out `3 * vortex + d` by column.
    fn panel_cotangents(&self, columns: &[StripLoadCotangent]) -> (MatX, MatX) {
        let mesh = self.mesh();
        let solution = self.solver.solution();
        let count = mesh.vortex_count();
        let mut panel_seed = MatX::zeros(3 * count, columns.len());
        let mut velocity_seed = MatX::zeros(3 * count, columns.len());

        for (strip_index, strip) in mesh.strips().iter().enumerate() {
            let point = self.moment_points[strip_index];
            for offset in 0..strip.num_vortices {
                let index = strip.first_vortex_index + offset;
                let vortex = &mesh.vortices()[index];
                let arm = vortex.bound_vortex_center - point;
                let line = vortex.bound_vortex_right - vortex.bound_vortex_left;
                for (column, cotangent) in columns.iter().enumerate() {
                    let seed =
                        cotangent.force[strip_index] + cotangent.moment[strip_index].cross(&arm);
                    let velocity = 2.0 * solution.circulation[index] * line.cross(&seed);
                    for d in 0..3 {
                        panel_seed[(3 * index + d, column)] = seed[d];
                        velocity_seed[(3 * index + d, column)] = velocity[d];
                    }
                }
            }
        }
        (panel_seed, velocity_seed)
    }

    /// Total `d(phi)/d(circulation)`, including the induced-velocity path.
    ///
    /// The direct term is the panel force's own linearity in its circulation;
    /// the second is every *other* panel's circulation reaching this one through
    /// the velocity influence matrix. Mirrors
    /// [`force_circulation_gradient`](super::force_circulation_gradient), which
    /// does the same thing for a single aircraft-level coefficient.
    fn circulation_gradients(&self, panel_seed: &MatX, velocity_seed: &MatX) -> MatX {
        let mesh = self.mesh();
        let mut direct = MatX::zeros(mesh.vortex_count(), panel_seed.ncols());
        for (index, vortex) in mesh.vortices().iter().enumerate() {
            let line = vortex.bound_vortex_right - vortex.bound_vortex_left;
            let rate = 2.0 * self.velocity[index].cross(&line);
            for column in 0..panel_seed.ncols() {
                let seed = Vec3::new(
                    panel_seed[(3 * index, column)],
                    panel_seed[(3 * index + 1, column)],
                    panel_seed[(3 * index + 2, column)],
                );
                direct[(index, column)] = rate.dot(&seed);
            }
        }
        direct + transposed_product(self.solver.velocity_matrix(), velocity_seed)
    }

    /// The geometry terms that need no sweep over vortex pairs.
    ///
    /// Two of them: the bound-vortex line the panel force is proportional to,
    /// and the moment arm from the strip's moment point to the panel's control
    /// point.
    fn accumulate_explicit(
        &self,
        columns: &[StripLoadCotangent],
        panel_seed: &MatX,
        out: &mut LatticeCotangents,
    ) {
        let mesh = self.mesh();
        let solution = self.solver.solution();
        for (strip_index, strip) in mesh.strips().iter().enumerate() {
            for offset in 0..strip.num_vortices {
                let index = strip.first_vortex_index + offset;
                for (column, cotangent) in columns.iter().enumerate() {
                    let seed = Vec3::new(
                        panel_seed[(3 * index, column)],
                        panel_seed[(3 * index + 1, column)],
                        panel_seed[(3 * index + 2, column)],
                    );
                    // `phi` picks up `c_i . 2 gamma_i (V_i x l_i)`, and
                    // `c . (V x l) = l . (c x V)`.
                    let line =
                        2.0 * solution.circulation[index] * seed.cross(&self.velocity[index]);
                    let arm = self.panel_force[index].cross(&cotangent.moment[strip_index]);
                    for d in 0..3 {
                        out.bound_right[(3 * index + d, column)] += line[d];
                        out.bound_left[(3 * index + d, column)] -= line[d];
                        out.bound_left[(3 * index + d, column)] += 0.5 * arm[d];
                        out.bound_right[(3 * index + d, column)] += 0.5 * arm[d];
                    }
                }
            }
        }
    }

    /// The geometry terms that couple every vortex to every other.
    ///
    /// One sweep serves both: the residual's dependence on geometry, contracted
    /// with the adjoints, and the induced velocity's, contracted with the
    /// velocity seeds. They share the horseshoe kernel — an AIC entry is just
    /// the induced velocity projected onto the target normal.
    ///
    /// Each pair `(target i, source j)` contributes to the target's control
    /// point, normal and bound-force point, and to the source's two bound
    /// endpoints. The target-side terms factor: every functional sees the same
    /// sum over sources, weighted by the target's own adjoint or velocity seed,
    /// so the sweep accumulates one vector or 3x3 block per target and applies
    /// the functionals once per target afterwards. The source-side terms do not
    /// factor, but for a fixed source they are a sum over targets of 3-vectors
    /// against each target's adjoint and seed: gathered for a few sources at a
    /// time, they become one dense matrix product against the stacked
    /// `[psi; seed]` weights instead of eight strided rank updates per pair.
    ///
    /// The core radius is a function of the source's geometry, so each pair
    /// also contributes the kernel's radius derivative, chained onto the
    /// source's bound endpoints (through its width) or its strip chord.
    fn accumulate_pairwise(
        &self,
        velocity_seed: &MatX,
        adjoints: &MatX,
        out: &mut LatticeCotangents,
    ) {
        let mesh = self.mesh();
        let n = mesh.vortex_count();
        let columns = adjoints.ncols();
        let solution = self.solver.solution();

        // Row `4 i` carries target i's adjoint, rows `4 i + 1 ..= 4 i + 3` its
        // velocity seed: the order the gathered source rows are laid out in.
        let mut weights = MatX::zeros(4 * n, columns);
        for column in 0..columns {
            for row in 0..n {
                weights[(4 * row, column)] = adjoints[(row, column)];
                for d in 0..3 {
                    weights[(4 * row + 1 + d, column)] = velocity_seed[(3 * row + d, column)];
                }
            }
        }
        // The core radius depends only on the source and on whether the target
        // shares its component, so it is evaluated once per source.
        let cores: Vec<_> = mesh.vortices().iter().map(SourceCore::new).collect();
        // A radius that follows the strip chord needs a gathered row of its
        // own; the width branches fold into the endpoint rows. Only a pair
        // across components can select the chord, so a single-component
        // lattice keeps the six-row layout.
        let crosses_components = mesh
            .vortices()
            .windows(2)
            .any(|pair| pair[0].component_index != pair[1].component_index);
        let chord_row = crosses_components && cores.iter().any(SourceCore::other_from_chord);
        let inputs = PairwiseInputs {
            mesh,
            normals: self.solver.linearized_normals(),
            circulation: &solution.circulation,
            weights,
            cores,
            rows_per_source: ENDPOINT_ROWS + usize::from(chord_row),
            prandtl_glauert: self.prandtl_glauert,
        };

        // Fixed source blocks, each a whole number of gathered products, and an
        // ordered reduction make the arithmetic independent of the pool size
        // and of whether the parallel feature is enabled.
        let block_size = n
            .div_ceil(PAIRWISE_BLOCKS)
            .next_multiple_of(SOURCES_PER_PRODUCT)
            .max(SOURCES_PER_PRODUCT);
        let blocks: Vec<_> = (0..n)
            .step_by(block_size)
            .map(|start| start..(start + block_size).min(n))
            .collect();
        let evaluate = |sources: &std::ops::Range<usize>| sweep_sources(&inputs, sources.clone());
        #[cfg(feature = "parallel")]
        let partials: Vec<_> = if n < PARALLEL_MIN_PANELS {
            blocks.iter().map(evaluate).collect()
        } else {
            use rayon::prelude::*;
            blocks.par_iter().map(evaluate).collect()
        };
        #[cfg(not(feature = "parallel"))]
        let partials: Vec<_> = blocks.iter().map(evaluate).collect();

        let mut control_point = vec![Vec3::zeros(); n];
        let mut field_point = vec![Mat3::zeros(); n];
        let rows_per_source = inputs.rows_per_source;
        for block in &partials {
            for (offset, source) in block.sources.clone().enumerate() {
                let at = rows_per_source * offset;
                for column in 0..columns {
                    for d in 0..3 {
                        out.bound_left[(3 * source + d, column)] +=
                            block.endpoints[(at + d, column)];
                        out.bound_right[(3 * source + d, column)] +=
                            block.endpoints[(at + 3 + d, column)];
                    }
                    if rows_per_source > ENDPOINT_ROWS {
                        out.local_chord[(source, column)] +=
                            block.endpoints[(at + ENDPOINT_ROWS, column)];
                    }
                }
            }
            for (total, partial) in control_point.iter_mut().zip(&block.control_point) {
                *total += partial;
            }
            for (total, partial) in field_point.iter_mut().zip(&block.field_point) {
                *total += partial;
            }
        }

        // The normal's own derivative is the control-point velocity, summed
        // over sources: the solver's stored control-point influence matrix
        // times the circulation. That matrix is the same kernel at the same
        // core radii and Prandtl-Glauert factor, every bound leg included.
        let induced = self.solver.control_velocity_matrix() * &solution.circulation;
        let freestream = VortexLatticeSolver::freestream_direction(self.condition);
        let omega = Vec3::new(
            self.condition.roll_rate,
            self.condition.pitch_rate,
            self.condition.yaw_rate,
        );
        for (row, target) in mesh.vortices().iter().enumerate() {
            let normal = inputs.normals[row];
            let mut control_seed = control_point[row];
            let mut normal_seed =
                Vec3::new(induced[3 * row], induced[3 * row + 1], induced[3 * row + 2]);
            // The right-hand side is the freestream and rotation normalwash,
            // which depends on the target's control point and normal alone.
            if target.affected_by_freestream {
                control_seed += normal.cross(&omega);
                normal_seed += freestream
                    + omega.cross(&(target.control_point - self.solver.reference_point()));
            }
            for column in 0..columns {
                // Residual path. `R = A gamma - rhs`, and the coupled Jacobian
                // consumes `-psi^T dR/dg`, hence the negative weight.
                let psi = adjoints[(row, column)];
                // Load path: half of the bound-force point's motion goes to
                // each bound endpoint.
                let load = 0.5 * field_point[row].tr_mul(&read(velocity_seed, row, column));
                for d in 0..3 {
                    out.control_point[(3 * row + d, column)] -= psi * control_seed[d];
                    out.normal[(3 * row + d, column)] -= psi * normal_seed[d];
                    out.bound_left[(3 * row + d, column)] += load[d];
                    out.bound_right[(3 * row + d, column)] += load[d];
                }
            }
        }
    }

    // ========================================================================
    // Lattice to mesh
    // ========================================================================

    /// Pulls lattice cotangents back onto the mesh nodes they were built from.
    ///
    /// The transpose of the lattice construction: the bound vortex sits at the
    /// quarter chord of its panel's two chordwise edges, the control point at
    /// three quarters, and the normal comes from the panel's diagonals.
    fn to_mesh_nodes(
        &self,
        input: &MeshInput,
        cotangents: &LatticeCotangents,
    ) -> Result<Vec<MeshNodeCotangent>> {
        let lattice = self.mesh();
        let columns = cotangents.bound_left.ncols();
        let mut result = vec![
            MeshNodeCotangent {
                surfaces: input
                    .surfaces
                    .iter()
                    .map(|surface| vec![Vec3::zeros(); surface.node_count()])
                    .collect(),
            };
            columns
        ];

        let mut slot = 0usize;
        for (surface_index, surface) in input.surfaces.iter().enumerate() {
            let info = lattice
                .surface_info()
                .get(slot)
                .ok_or_else(|| ZephyrError::InvalidMesh("surface lattice is missing".into()))?;
            if info.num_strips != surface.ny || info.num_chordwise != surface.nx {
                return Err(ZephyrError::InvalidMesh(
                    "mesh input does not describe the solved lattice".into(),
                ));
            }

            for (column, per_column) in result.iter_mut().enumerate() {
                let nodes = &mut per_column.surfaces[surface_index];
                for strip_offset in 0..surface.ny {
                    for chord_offset in 0..surface.nx {
                        let index =
                            info.first_vortex_index + strip_offset * surface.nx + chord_offset;
                        let mut bound_left = read(&cotangents.bound_left, index, column);
                        let mut bound_right = read(&cotangents.bound_right, index, column);
                        let mut control_point = read(&cotangents.control_point, index, column);
                        let mut chord = cotangents.local_chord[(index, column)];
                        let (mut normal, mut axes) = crate::solver::control::normal_vjp(
                            lattice.vortices()[index].normal_at_control_point,
                            read(&cotangents.normal, index, column),
                            &lattice.control_influences()[index],
                            self.condition,
                        );

                        // A duplicated surface has no nodes of its own; its
                        // lattice is a reflection of this one's, so its
                        // cotangents come back here with the reflection undone
                        // and the two bound endpoints swapped.
                        if surface.y_duplicated {
                            let duplicate =
                                lattice.surface_info().get(slot + 1).ok_or_else(|| {
                                    ZephyrError::InvalidMesh("duplicate lattice is missing".into())
                                })?;
                            let mirrored = duplicate.first_vortex_index
                                + strip_offset * surface.nx
                                + chord_offset;
                            bound_left += reflected_direction(read(
                                &cotangents.bound_right,
                                mirrored,
                                column,
                            ));
                            bound_right +=
                                reflected_direction(read(&cotangents.bound_left, mirrored, column));
                            control_point += reflected_direction(read(
                                &cotangents.control_point,
                                mirrored,
                                column,
                            ));
                            chord += cotangents.local_chord[(mirrored, column)];
                            let (mirror_normal, mirror_axes) = crate::solver::control::normal_vjp(
                                lattice.vortices()[mirrored].normal_at_control_point,
                                read(&cotangents.normal, mirrored, column),
                                &lattice.control_influences()[mirrored],
                                self.condition,
                            );
                            normal += reflected_direction(mirror_normal);
                            for (axis, mirrored_axis) in axes.iter_mut().zip(mirror_axes) {
                                *axis += reflected_direction(mirrored_axis);
                            }
                        }

                        // Hinges follow the incoming deformed mesh. Pull the
                        // normalized axis seed back onto its material nodes.
                        let mut influence = 0;
                        for control in &surface.controls {
                            if control.panel_gain(chord_offset, strip_offset).abs()
                                <= crate::core::EPSILON
                            {
                                continue;
                            }
                            let seed = normalized_direction(
                                &control.hinge_vector(surface, strip_offset),
                                &axes[influence],
                            );
                            for (j, sign) in [(strip_offset, -1.0), (strip_offset + 1, 1.0)] {
                                for (k, weight) in control.weights(surface, j) {
                                    nodes[k] += sign * weight * seed;
                                }
                            }
                            influence += 1;
                        }

                        let node = |i: usize, j: usize| -> usize { i * (surface.ny + 1) + j };
                        let n00 = node(chord_offset, strip_offset);
                        let n10 = node(chord_offset + 1, strip_offset);
                        let n01 = node(chord_offset, strip_offset + 1);
                        let n11 = node(chord_offset + 1, strip_offset + 1);

                        nodes[n00] += 0.75 * bound_left;
                        nodes[n10] += 0.25 * bound_left;
                        nodes[n01] += 0.75 * bound_right;
                        nodes[n11] += 0.25 * bound_right;

                        nodes[n00] += 0.125 * control_point;
                        nodes[n10] += 0.375 * control_point;
                        nodes[n01] += 0.125 * control_point;
                        nodes[n11] += 0.375 * control_point;

                        // Every panel in the strip carries the strip's mean
                        // chord, half of each edge's leading-to-trailing length.
                        if chord != 0.0 {
                            for station in [strip_offset, strip_offset + 1] {
                                let (leading, trailing) =
                                    (node(0, station), node(surface.nx, station));
                                let edge = surface.nodes[trailing] - surface.nodes[leading];
                                let length = edge.norm();
                                if length > crate::core::EPSILON {
                                    let by_edge = (0.5 * chord / length) * edge;
                                    nodes[trailing] += by_edge;
                                    nodes[leading] -= by_edge;
                                }
                            }
                        }

                        let position = |index: usize| surface.nodes[index];
                        let diagonal_a = position(n11) - position(n00);
                        let diagonal_b = position(n10) - position(n01);
                        let cross = diagonal_a.cross(&diagonal_b);
                        // Normalization is self-adjoint — it projects out the
                        // component along the unit vector and scales — so the
                        // forward helper is its own transpose here.
                        let bar_cross = normalized_direction(&cross, &normal);
                        let bar_a = diagonal_b.cross(&bar_cross);
                        let bar_b = bar_cross.cross(&diagonal_a);
                        nodes[n11] += bar_a;
                        nodes[n00] -= bar_a;
                        nodes[n10] += bar_b;
                        nodes[n01] -= bar_b;
                    }
                }
            }
            slot += 1 + usize::from(surface.y_duplicated);
        }
        Ok(result)
    }
}

/// Reads one vortex's three cotangent components out of a stacked matrix.
fn read(matrix: &MatX, vortex: usize, column: usize) -> Vec3 {
    Vec3::new(
        matrix[(3 * vortex, column)],
        matrix[(3 * vortex + 1, column)],
        matrix[(3 * vortex + 2, column)],
    )
}

fn prandtl_glauert_factor(mach: Scalar) -> Scalar {
    if mach < 1.0 {
        (1.0 - mach * mach).sqrt()
    } else {
        1.0
    }
}

/// `matrix^T * rhs` without materializing the transpose of `matrix`.
///
/// A single functional is a matrix-vector product, which the contiguous
/// column dot products of `tr_mul` do best. Several are a matrix product,
/// computed as `(rhs^T matrix)^T` so the blocked kernel sees two contiguous
/// operands: only the `3N x k` seed and the `k x N` result are transposed,
/// never the `3N x N` influence matrix. (A transposed, strided view of the
/// matrix would avoid even those copies, but nalgebra 0.35's matrix-vector
/// fallback indexes past the end of any vector whose row stride is not one.)
fn transposed_product(matrix: &MatX, rhs: &MatX) -> MatX {
    if rhs.ncols() <= SMALL_PRODUCT_COLUMNS {
        matrix.tr_mul(rhs)
    } else {
        (rhs.transpose() * matrix).transpose()
    }
}

/// Source panels whose endpoint cotangents share one dense product.
const SOURCES_PER_PRODUCT: usize = 8;

/// Gathered rows per source for its two bound endpoints. A strip-chord core
/// radius adds one more.
const ENDPOINT_ROWS: usize = 6;

/// Target panels per slice of that product, which keeps the gathered block in
/// cache while it is written and read back.
const TARGETS_PER_PRODUCT: usize = 128;

/// Fixed number of source blocks in the pairwise sweep, independent of the
/// thread count.
const PAIRWISE_BLOCKS: usize = 16;

/// Below this many panels the pairwise sweep is not worth scheduling.
#[cfg(feature = "parallel")]
const PARALLEL_MIN_PANELS: usize = 128;

/// Functional counts up to which `transposed_product` uses dot products.
const SMALL_PRODUCT_COLUMNS: usize = 5;

/// Everything the pairwise sweep reads, shared by every source block.
struct PairwiseInputs<'a> {
    mesh: &'a VortexLattice,
    normals: &'a [Vec3],
    circulation: &'a VecX,
    /// `4N x k`: target i's adjoint in row `4 i`, its velocity seed below it.
    weights: MatX,
    cores: Vec<SourceCore>,
    /// [`ENDPOINT_ROWS`], plus one when some pair's radius follows the chord.
    rows_per_source: usize,
    prandtl_glauert: Scalar,
}

/// One source block's share of the pairwise sweep.
struct SourceBlock {
    sources: std::ops::Range<usize>,
    /// Cotangents of the block's own bound endpoints, complete: row
    /// `r (j - start) + d` is the left endpoint's component `d`, the row three
    /// below it the right endpoint's, with `r` the rows per source. A seventh
    /// row, when present, is the source's strip-chord cotangent.
    endpoints: MatX,
    /// Per target, `sum_j gamma_j d(n . v_j)/d(control point)` over the block.
    control_point: Vec<Vec3>,
    /// Per target, `sum_j gamma_j d(v_j)/d(bound-force point)` over the block.
    field_point: Vec<Mat3>,
}

/// The pairwise sweep over one fixed block of source panels and every target.
///
/// For a few sources at a time, the per-pair 3-vectors that multiply each
/// target's adjoint and velocity seed are gathered column by column into a
/// `6 s x 4N` block and contracted with the `4N x k` weights in one product.
/// Targets are sliced so the gathered block stays in cache; the product
/// accumulates across slices. All shapes depend only on the panel count.
fn sweep_sources(inputs: &PairwiseInputs<'_>, sources: std::ops::Range<usize>) -> SourceBlock {
    let mesh = inputs.mesh;
    let vortices = mesh.vortices();
    let n = mesh.vortex_count();
    let columns = inputs.weights.ncols();
    let per_source = inputs.rows_per_source;
    let chord_row = per_source > ENDPOINT_ROWS;
    let mut block = SourceBlock {
        sources: sources.clone(),
        endpoints: MatX::zeros(per_source * sources.len(), columns),
        control_point: vec![Vec3::zeros(); n],
        field_point: vec![Mat3::zeros(); n],
    };
    let stride = per_source * SOURCES_PER_PRODUCT;
    let mut gathered = MatX::zeros(stride, 4 * TARGETS_PER_PRODUCT);
    let mut product = MatX::zeros(stride, columns);

    for first in sources.clone().step_by(SOURCES_PER_PRODUCT) {
        let last = (first + SOURCES_PER_PRODUCT).min(sources.end);
        let rows = per_source * (last - first);
        product.fill(0.0);
        for tile in (0..n).step_by(TARGETS_PER_PRODUCT) {
            let tile_end = (tile + TARGETS_PER_PRODUCT).min(n);
            let data = gathered.as_mut_slice();
            for row in tile..tile_end {
                let target = &vortices[row];
                let normal = inputs.normals[row];
                let base = 4 * (row - tile) * stride;
                let mut control_point = Vec3::zeros();
                let mut field_point = Mat3::zeros();
                for (offset, source) in vortices[first..last].iter().enumerate() {
                    let source_index = first + offset;
                    let local = base + per_source * offset;
                    let gamma = inputs.circulation[source_index];
                    if gamma == 0.0 {
                        for q in 0..4 {
                            data[local + q * stride..local + q * stride + per_source].fill(0.0);
                        }
                        continue;
                    }
                    let same_component = source.component_index == target.component_index;
                    let source_core = &inputs.cores[source_index];
                    let core = source_core.radius(same_component);

                    // The AIC entry is `normal . velocity`, so its geometry
                    // gradient is the control-point kernel contracted with the
                    // one seed `normal`, the same for every functional: a
                    // single-seed VJP, not three Jacobians. This is exactly
                    // `aic_element_gradient`.
                    let kernel = HorseshoeDerivatives::new(
                        &target.control_point,
                        &source.bound_vortex_left,
                        &source.bound_vortex_right,
                        inputs.prandtl_glauert,
                        core,
                        true,
                    );
                    let (by_left, by_right) = kernel.endpoint_vjp(&normal);
                    control_point -= gamma * (by_left + by_right);

                    // Load path: the induced velocity at this bound-force point
                    // moves when either the target or the source moves, and
                    // each functional contracts it with its own seed.
                    let load_kernel = HorseshoeDerivatives::new(
                        &target.bound_vortex_center,
                        &source.bound_vortex_left,
                        &source.bound_vortex_right,
                        inputs.prandtl_glauert,
                        core,
                        row != source_index,
                    );
                    let jacobians = load_kernel.assembled_jacobians();
                    field_point += gamma * jacobians.field_point;

                    // The radius moves with the source alone. Its derivative
                    // multiplies the adjoint as `-normal . dv/dc` and each
                    // velocity seed component as `dv/dc`; the width branch
                    // lands on the endpoints, the chord branch on its own row.
                    let load_core = load_kernel.core_derivative();
                    let by_core = [
                        -normal.dot(&kernel.core_derivative()),
                        load_core.x,
                        load_core.y,
                        load_core.z,
                    ];
                    let width = source_core.endpoint_gradient(same_component);

                    for d in 0..3 {
                        data[local + d] = -by_left[d] - by_core[0] * width[d];
                        data[local + 3 + d] = -by_right[d] + by_core[0] * width[d];
                        for m in 0..3 {
                            let at = local + (1 + m) * stride;
                            data[at + d] = jacobians.bound_left[(m, d)] - by_core[1 + m] * width[d];
                            data[at + 3 + d] =
                                jacobians.bound_right[(m, d)] + by_core[1 + m] * width[d];
                        }
                    }
                    if chord_row {
                        let chord = source_core.chord_gradient(same_component);
                        for (q, value) in by_core.iter().enumerate() {
                            data[local + q * stride + ENDPOINT_ROWS] = chord * value;
                        }
                    }
                }
                block.control_point[row] += control_point;
                block.field_point[row] += field_point;
            }
            let targets = 4 * (tile_end - tile);
            product.rows_mut(0, rows).gemm(
                1.0,
                &gathered.view((0, 0), (rows, targets)),
                &inputs.weights.rows(4 * tile, targets),
                1.0,
            );
        }
        for source_index in first..last {
            let gamma = inputs.circulation[source_index];
            let local = per_source * (source_index - first);
            let at = per_source * (source_index - sources.start);
            for column in 0..columns {
                for r in 0..per_source {
                    block.endpoints[(at + r, column)] = gamma * product[(local + r, column)];
                }
            }
        }
    }
    block
}

#[cfg(test)]
mod tests {
    use super::super::{aic_element_gradient, horseshoe_velocity_jacobians};
    use super::*;
    use crate::geometry::{MeshControlSurface, SurfaceMesh};
    use crate::solver::horseshoe_vortex_velocity;

    /// The pairwise sweep derives the AIC entry's geometry gradient from the
    /// shared kernel terms rather than calling `aic_element_gradient`. This
    /// pins the two to each other — both the dense blocks and the single-seed
    /// product the sweep contracts with the normal — so a change to either
    /// kernel cannot silently split the coupled Jacobian off from the
    /// aerodynamic adjoints.
    #[test]
    fn the_swept_blocks_reproduce_the_aic_element_gradient() {
        let bound_left = Vec3::new(0.1, -0.4, 0.05);
        let bound_right = Vec3::new(0.15, 0.6, -0.02);
        let control_point = Vec3::new(0.9, 0.2, 0.3);
        let normal = Vec3::new(0.1, -0.2, 0.97).normalize();
        let core = 1.0e-4;
        let pg = 0.9;

        let reference = aic_element_gradient(
            &bound_left,
            &bound_right,
            &control_point,
            &normal,
            core,
            pg,
            true,
        );
        let jacobians =
            horseshoe_velocity_jacobians(&control_point, &bound_left, &bound_right, pg, core, true);

        for (swept, expected) in [
            (jacobians.bound_left.tr_mul(&normal), reference.bound_left),
            (jacobians.bound_right.tr_mul(&normal), reference.bound_right),
            (
                jacobians.field_point.tr_mul(&normal),
                reference.control_point,
            ),
        ] {
            assert!(
                (swept - expected).norm() <= 1.0e-12 * (1.0 + expected.norm()),
                "swept block {swept:?} does not match {expected:?}"
            );
        }

        let (by_left, by_right) =
            HorseshoeDerivatives::new(&control_point, &bound_left, &bound_right, pg, core, true)
                .endpoint_vjp(&normal);
        for (swept, expected) in [
            (by_left, reference.bound_left),
            (by_right, reference.bound_right),
            (-(by_left + by_right), reference.control_point),
        ] {
            assert!(
                (swept - expected).norm() <= 1.0e-12 * (1.0 + expected.norm()),
                "single-seed product {swept:?} does not match {expected:?}"
            );
        }
    }

    /// The assembled blocks the load path gathers are the basis-seed blocks,
    /// on smooth geometry and on every branch boundary of the primal.
    #[test]
    fn assembled_jacobians_match_the_basis_seed_jacobians() {
        let left = Vec3::new(0.0, -0.5, 0.0);
        let right = Vec3::new(0.1, 0.6, 0.05);
        let midpoint = 0.5 * (left + right);
        let cases = [
            (Vec3::new(0.3, 0.2, 0.4), 1.0, 1.0e-3, true),
            (Vec3::new(0.3, 0.2, 0.4), 0.7, 1.0e-3, true),
            (Vec3::new(0.3, 0.2, 0.4), 0.6, 1.0e-3, false),
            (Vec3::new(5.0, 0.05, -0.1), 0.75, 1.0e-3, true),
            (midpoint + Vec3::new(0.0, 0.0, 0.015), 0.8, 0.05, true),
            // On the segment, at the bound centre, and on each endpoint.
            (midpoint, 0.8, 1.0e-3, true),
            (midpoint, 1.0, 1.0e-3, false),
            (left, 1.0, 1.0e-3, true),
            (right, 0.5, 1.0e-3, true),
        ];
        for (field, pg, core, include_bound) in cases {
            let kernel = HorseshoeDerivatives::new(&field, &left, &right, pg, core, include_bound);
            let assembled = kernel.assembled_jacobians();
            let reference = kernel.jacobians();
            for (block, expected) in [
                (assembled.bound_left, reference.bound_left),
                (assembled.bound_right, reference.bound_right),
                (assembled.field_point, reference.field_point),
            ] {
                let scale = expected.abs().max();
                assert!(
                    (block - expected).abs().max() <= 1.0e-14 * scale,
                    "assembled {block:?} vs basis-seed {expected:?}"
                );
                assert!(block.iter().all(|value| value.is_finite()));
            }
        }
    }

    /// The sweep takes the normal's own derivative from the solver's stored
    /// control-point influence matrix instead of re-evaluating the kernel.
    /// That is only sound if the matrix is the same kernel at the same core
    /// radii and Prandtl-Glauert factor; it is, bit for bit, including on a
    /// mirrored surface with deflected controls at a compressible Mach number.
    #[test]
    fn the_stored_control_point_velocities_are_the_sweep_kernel() {
        let mut surface = SurfaceMesh::new("Wing", 3, 4);
        surface.y_duplicated = true;
        for i in 0..=3 {
            for j in 0..=4 {
                let eta = j as Scalar / 4.0;
                let x = i as Scalar / 3.0;
                surface
                    .set_node(
                        i,
                        j,
                        Vec3::new(
                            0.2 * eta + (1.0 - 0.3 * eta) * x,
                            0.2 + 3.0 * eta,
                            0.15 * eta * eta + 0.12 * x * eta,
                        ),
                    )
                    .unwrap();
            }
        }
        surface.controls.push(MeshControlSurface::trailing_edge(
            "flap",
            0..4,
            vec![2.1; 5],
        ));
        let mut tail = SurfaceMesh::new("Tail", 1, 2);
        for i in 0..=1 {
            for j in 0..=2 {
                tail.set_node(
                    i,
                    j,
                    Vec3::new(3.0 + 0.4 * i as Scalar, -0.8 + 0.8 * j as Scalar, 0.3),
                )
                .unwrap();
            }
        }
        let mut input = MeshInput::default();
        input.surfaces.push(surface);
        input.surfaces.push(tail);
        input.reference.area = 5.0;
        input.reference.chord = 0.8;
        input.reference.span = 6.0;
        let condition = FlightCondition {
            alpha: 0.08,
            mach: 0.4,
            control_deflections: vec![("flap".into(), 0.12)],
            ..FlightCondition::default()
        };
        let mut solver = VortexLatticeSolver::new();
        solver.set_mesh(&input).unwrap();
        solver.solve(&condition).unwrap();

        let mesh = solver.mesh();
        let pg = prandtl_glauert_factor(solver.current_mach());
        let matrix = solver.control_velocity_matrix();
        for (row, target) in mesh.vortices().iter().enumerate() {
            for (column, source) in mesh.vortices().iter().enumerate() {
                let core = SourceCore::new(source)
                    .radius(source.component_index == target.component_index);
                let velocity = horseshoe_vortex_velocity(
                    &target.control_point,
                    &source.bound_vortex_left,
                    &source.bound_vortex_right,
                    pg,
                    core,
                    true,
                );
                for d in 0..3 {
                    assert_eq!(
                        matrix[(3 * row + d, column)].to_bits(),
                        velocity[d].to_bits(),
                        "entry ({row}, {column}, {d})"
                    );
                }
            }
        }
    }

    /// Both paths of the copy-free transposed product agree with the
    /// materialized transpose.
    #[test]
    fn the_transposed_product_matches_the_explicit_transpose() {
        let matrix = MatX::from_fn(12, 4, |r, c| ((3 * r + 7 * c) as Scalar * 0.37).sin());
        for columns in [1, SMALL_PRODUCT_COLUMNS, SMALL_PRODUCT_COLUMNS + 1, 9] {
            let rhs = MatX::from_fn(12, columns, |r, c| ((r + 5 * c) as Scalar * 0.61).cos());
            let expected = matrix.transpose() * &rhs;
            let product = transposed_product(&matrix, &rhs);
            assert_eq!(product.shape(), expected.shape());
            assert!((product - &expected).abs().max() <= 1.0e-14 * expected.abs().max());
        }
    }
}
