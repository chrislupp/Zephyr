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

//! Forward and reverse products of the aerodynamics with mesh-node directions.
//!
//! Available with the non-default `geometry-products` feature.
//!
//! [`StripLoadAdjoint`] and the mesh-node coefficient gradients are reverse
//! mode: their cost follows the number of output functionals. A coupled
//! aeroelastic Jacobian often has the opposite shape — every strip's force and
//! moment as outputs, but only a handful of structural directions the mesh
//! moves along. [`MeshLinearization::strip_load_jvp`] is the forward product
//! for that case: one batched tangent solve per set of directions, sharing the
//! primal factorization, whose cost follows the number of directions and not
//! the number of strips.
//!
//! The same type offers the coefficient products, [`MeshLinearization::jvp`]
//! and [`MeshLinearization::vjp`], for weighted combinations of the seven
//! aircraft-level outputs. With seven outputs at most, both are served by one
//! reverse sweep; a direction then costs one inner product with the node
//! gradients.
//!
//! The tangent differentiates the same discrete model the adjoints do, term
//! for term: control-point normalwash with every bound leg, Kutta–Joukowski
//! forces at the bound-force points with the self-bound leg excluded, the
//! Prandtl–Glauert stretch, the geometry-dependent core radius, deflected
//! control normals whose hinge axes move with the mesh, and surfaces mirrored
//! through `y_duplicated`. Its transpose is [`StripLoadAdjoint`], and the tests
//! pin the two to each other.

use crate::core::{EPSILON, MatX, Scalar, SymmetryType, Vec3};
use crate::error::{Result, ZephyrError};
use crate::geometry::MeshInput;
use crate::solver::control::normal_jvp;
use crate::solver::{FlightCondition, VortexLatticeSolver};

use super::biot_savart::HorseshoeDerivatives;
use super::core_radius::SourceCore;
use super::geometry_adjoint::{
    GeometryAdjointContext, normalized_direction, reflected_direction, scatter_mesh_node_cotangents,
};
use super::{AeroGradients, AeroOutput, MeshNodeCotangent, OutputSelection};

/// A direction on a mesh's node coordinates, laid out like
/// [`MeshNodeCotangent`]: one entry per input surface, each row major over
/// that surface's nodes, `i * (ny + 1) + j`.
pub type MeshNodeDirection = MeshNodeCotangent;

/// Directional derivatives of every strip's resultant force and moment.
///
/// The same quantities a [`StripLoadCotangent`](super::StripLoadCotangent)
/// weights: raw Kutta–Joukowski sums, not normalized coefficients, so a caller
/// working in physical units multiplies by its dynamic pressure. Moments are
/// about the moment points passed to [`MeshLinearization::strip_load_jvp`].
#[derive(Clone, Debug, Default)]
pub struct StripLoadTangent {
    /// Tangent of each strip's resultant force.
    pub force: Vec<Vec3>,
    /// Tangent of each strip's resultant moment.
    pub moment: Vec<Vec3>,
}

impl StripLoadTangent {
    fn zeros(strip_count: usize) -> Self {
        Self {
            force: vec![Vec3::zeros(); strip_count],
            moment: vec![Vec3::zeros(); strip_count],
        }
    }
}

/// The aerodynamics of one solved direct mesh, linearized in its node
/// coordinates.
///
/// Borrows the solver, so the solution, its factorization and the mesh it was
/// built from cannot change while products are taken.
///
/// # Restrictions
///
/// Those of [`StripLoadAdjoint`](super::StripLoadAdjoint): the lattice must
/// come from a [`MeshInput`], without symmetry planes (mirror explicitly with
/// `y_duplicated`) and without section drag polars. Flight condition and
/// reference quantities are held fixed.
pub struct MeshLinearization<'a> {
    solver: &'a VortexLatticeSolver,
    condition: &'a FlightCondition,
    input: &'a MeshInput,
}

impl<'a> MeshLinearization<'a> {
    /// Linearizes a solved lattice.
    ///
    /// # Errors
    ///
    /// Returns [`ZephyrError::InvalidSolution`] when the solution is stale or
    /// was solved at another condition, [`ZephyrError::InvalidMesh`] when the
    /// lattice was not built from a [`MeshInput`], and
    /// [`ZephyrError::InvalidGeometry`] for a symmetry plane or section polars.
    pub fn new(solver: &'a VortexLatticeSolver, condition: &'a FlightCondition) -> Result<Self> {
        if !solver.solution().is_valid {
            return Err(ZephyrError::InvalidSolution);
        }
        solver.check_solved_condition(condition)?;
        if solver.symmetry().y_symmetry != SymmetryType::None
            || solver.symmetry().z_symmetry != SymmetryType::None
        {
            return Err(ZephyrError::InvalidGeometry(
                "mesh products require explicit mirrored lattice geometry".into(),
            ));
        }
        if solver
            .mesh()
            .strips()
            .iter()
            .any(|strip| strip.has_viscous_data)
        {
            return Err(ZephyrError::InvalidGeometry(
                "mesh products do not yet support section drag polars".into(),
            ));
        }
        let input = solver.mesh().mesh_input().ok_or_else(|| {
            ZephyrError::InvalidMesh("mesh products require a direct mesh source".into())
        })?;
        Ok(Self {
            solver,
            condition,
            input,
        })
    }

    /// The mesh the lattice was built from, which directions and cotangents
    /// are laid out against.
    #[must_use]
    pub fn mesh_input(&self) -> &MeshInput {
        self.input
    }

    /// Tangents of every strip's force and moment along each direction.
    ///
    /// Solves `A dGamma = -(dR/dx) dx` for all directions at once with the
    /// primal factorization, then differentiates the Kutta–Joukowski loads
    /// through both the circulation and the geometry.
    ///
    /// # Arguments
    ///
    /// * `directions` — Node-coordinate directions, laid out like the mesh.
    /// * `moment_points` — One point per strip; moments are taken about these.
    /// * `point_directions` — Either empty, holding the moment points fixed, or
    ///   one entry per direction giving each moment point's own tangent along
    ///   it, for points that move with the structure.
    ///
    /// # Errors
    ///
    /// Returns [`ZephyrError::InvalidGeometry`] for a direction or point batch
    /// whose layout does not match the mesh or that holds a non-finite value,
    /// and propagates solve failures.
    pub fn strip_load_jvp(
        &self,
        directions: &[MeshNodeDirection],
        moment_points: &[Vec3],
        point_directions: &[Vec<Vec3>],
    ) -> Result<Vec<StripLoadTangent>> {
        let mesh = self.solver.mesh();
        let strip_count = mesh.strip_count();
        let finite = |v: &Vec3| v.iter().all(|x| x.is_finite());
        if moment_points.len() != strip_count || !moment_points.iter().all(finite) {
            return Err(ZephyrError::InvalidGeometry(format!(
                "{} moment points for {strip_count} strips",
                moment_points.len()
            )));
        }
        if !point_directions.is_empty()
            && (point_directions.len() != directions.len()
                || point_directions
                    .iter()
                    .any(|points| points.len() != strip_count || !points.iter().all(finite)))
        {
            return Err(ZephyrError::InvalidGeometry(
                "moment-point directions must be empty or one per direction and strip".into(),
            ));
        }
        let tangents = directions
            .iter()
            .map(|direction| self.lattice_tangent(direction))
            .collect::<Result<Vec<_>>>()?;
        if tangents.is_empty() {
            return Ok(Vec::new());
        }

        let (circulation, velocity) = self.tangent_state(&tangents)?;
        let induced = self.solver.velocity_matrix() * &circulation;
        let solution = self.solver.solution();
        let freestream = VortexLatticeSolver::freestream_direction(self.condition);
        let mut result = vec![StripLoadTangent::zeros(strip_count); tangents.len()];
        for (strip_index, strip) in mesh.strips().iter().enumerate() {
            let point = moment_points[strip_index];
            for index in strip.first_vortex_index..strip.first_vortex_index + strip.num_vortices {
                let vortex = &mesh.vortices()[index];
                let line = vortex.bound_vortex_right - vortex.bound_vortex_left;
                let total = freestream
                    + Vec3::new(
                        solution.induced_velocity[(index, 0)],
                        solution.induced_velocity[(index, 1)],
                        solution.induced_velocity[(index, 2)],
                    );
                let gamma = solution.circulation[index];
                let force = 2.0 * gamma * total.cross(&line);
                let arm = vortex.bound_vortex_center - point;
                for (k, tangent) in tangents.iter().enumerate() {
                    let d_line = tangent.bound_right[index] - tangent.bound_left[index];
                    let d_velocity = velocity[k][index]
                        + Vec3::new(
                            induced[(3 * index, k)],
                            induced[(3 * index + 1, k)],
                            induced[(3 * index + 2, k)],
                        );
                    let d_force = 2.0
                        * (circulation[(index, k)] * total.cross(&line)
                            + gamma * (d_velocity.cross(&line) + total.cross(&d_line)));
                    let d_center = 0.5 * (tangent.bound_left[index] + tangent.bound_right[index]);
                    let d_point = point_directions
                        .get(k)
                        .map_or_else(Vec3::zeros, |points| points[strip_index]);
                    result[k].force[strip_index] += d_force;
                    result[k].moment[strip_index] +=
                        (d_center - d_point).cross(&force) + arm.cross(&d_force);
                }
            }
        }
        Ok(result)
    }

    /// Directional derivatives of the selected coefficients along each
    /// direction. Unselected outputs are zero.
    ///
    /// # Errors
    ///
    /// Returns [`ZephyrError::InvalidGeometry`] for a direction whose layout
    /// does not match the mesh or that holds a non-finite value, and
    /// propagates adjoint failures.
    pub fn jvp(
        &self,
        directions: &[MeshNodeDirection],
        selection: OutputSelection,
    ) -> Result<Vec<AeroGradients>> {
        for direction in directions {
            self.check_layout(direction)?;
        }
        if directions.is_empty() {
            return Ok(Vec::new());
        }
        let gradients = self.node_gradients(selection)?;
        Ok(directions
            .iter()
            .map(|direction| {
                let mut value = AeroGradients::default();
                for (output, nodes) in &gradients {
                    let dot = nodes
                        .surfaces
                        .iter()
                        .flatten()
                        .zip(direction.surfaces.iter().flatten())
                        .map(|(gradient, tangent)| gradient.dot(tangent))
                        .sum();
                    value.set(*output, dot);
                }
                value
            })
            .collect())
    }

    /// Node cotangents of weighted combinations of the coefficients: entry
    /// `k` is the gradient of `sum_o seeds[k].get(o) * C_o`.
    ///
    /// # Errors
    ///
    /// Returns [`ZephyrError::InvalidGeometry`] for a non-finite seed and
    /// propagates adjoint failures.
    pub fn vjp(&self, seeds: &[AeroGradients]) -> Result<Vec<MeshNodeCotangent>> {
        if seeds
            .iter()
            .any(|seed| OUTPUTS.iter().any(|&output| !seed.get(output).is_finite()))
        {
            return Err(ZephyrError::InvalidGeometry(
                "coefficient seeds must be finite".into(),
            ));
        }
        let mut selection = OutputSelection::none();
        for output in OUTPUTS {
            if seeds.iter().any(|seed| seed.get(output) != 0.0) {
                selection = with_output(selection, output);
            }
        }
        let gradients = self.node_gradients(selection)?;
        Ok(seeds
            .iter()
            .map(|seed| {
                let mut result = self.zero_nodes();
                for (output, nodes) in &gradients {
                    let weight = seed.get(*output);
                    for (out, gradient) in result.surfaces.iter_mut().zip(&nodes.surfaces) {
                        for (value, node) in out.iter_mut().zip(gradient) {
                            *value += weight * node;
                        }
                    }
                }
                result
            })
            .collect())
    }

    // ========================================================================
    // Coefficients through the reverse sweep
    // ========================================================================

    fn node_gradients(
        &self,
        selection: OutputSelection,
    ) -> Result<Vec<(AeroOutput, MeshNodeCotangent)>> {
        if selection == OutputSelection::none() {
            return Ok(Vec::new());
        }
        let context = GeometryAdjointContext::new(self.solver, self.condition, selection)?;
        context
            .cotangents()
            .map(|(output, cotangent)| {
                let surfaces = (0..self.input.surfaces.len())
                    .map(|surface| {
                        scatter_mesh_node_cotangents(
                            self.input,
                            self.solver.mesh(),
                            surface,
                            cotangent,
                        )
                    })
                    .collect::<Result<Vec<_>>>()?;
                Ok((output, MeshNodeCotangent { surfaces }))
            })
            .collect()
    }

    fn zero_nodes(&self) -> MeshNodeCotangent {
        MeshNodeCotangent {
            surfaces: self
                .input
                .surfaces
                .iter()
                .map(|surface| vec![Vec3::zeros(); surface.node_count()])
                .collect(),
        }
    }

    // ========================================================================
    // Tangent model
    // ========================================================================

    fn check_layout(&self, direction: &MeshNodeDirection) -> Result<()> {
        let matches = direction.surfaces.len() == self.input.surfaces.len()
            && direction
                .surfaces
                .iter()
                .zip(&self.input.surfaces)
                .all(|(nodes, surface)| {
                    nodes.len() == surface.node_count()
                        && nodes.iter().all(|v| v.iter().all(|x| x.is_finite()))
                });
        if matches {
            Ok(())
        } else {
            Err(ZephyrError::InvalidGeometry(
                "mesh direction does not match the mesh layout or is not finite".into(),
            ))
        }
    }

    /// Pushes a node direction forward onto the lattice: the transpose of the
    /// adjoint's pullback onto the nodes, including mirrored surfaces and the
    /// hinge axes of deflected controls.
    fn lattice_tangent(&self, direction: &MeshNodeDirection) -> Result<LatticeTangent> {
        self.check_layout(direction)?;
        let lattice = self.solver.mesh();
        let count = lattice.vortex_count();
        let mut out = LatticeTangent {
            bound_left: vec![Vec3::zeros(); count],
            bound_right: vec![Vec3::zeros(); count],
            control_point: vec![Vec3::zeros(); count],
            normal: vec![Vec3::zeros(); count],
            local_chord: vec![0.0; count],
        };
        let mut slot = 0usize;
        for (surface, nodes) in self.input.surfaces.iter().zip(&direction.surfaces) {
            let info = lattice
                .surface_info()
                .get(slot)
                .ok_or_else(|| ZephyrError::InvalidMesh("surface lattice is missing".into()))?;
            let duplicate = if surface.y_duplicated {
                Some(lattice.surface_info().get(slot + 1).ok_or_else(|| {
                    ZephyrError::InvalidMesh("duplicate lattice is missing".into())
                })?)
            } else {
                None
            };
            let node = |i: usize, j: usize| i * (surface.ny + 1) + j;
            for strip_offset in 0..surface.ny {
                // The strip's mean chord, half of each edge's length.
                let mut chord = 0.0;
                for station in [strip_offset, strip_offset + 1] {
                    let (leading, trailing) = (node(0, station), node(surface.nx, station));
                    let edge = surface.nodes[trailing] - surface.nodes[leading];
                    let length = edge.norm();
                    if length > EPSILON {
                        chord += 0.5 * edge.dot(&(nodes[trailing] - nodes[leading])) / length;
                    }
                }
                // Each active control's normalized hinge-axis tangent.
                let axes: Vec<(usize, Vec3)> = surface
                    .controls
                    .iter()
                    .enumerate()
                    .map(|(c, control)| {
                        let mut hinge = Vec3::zeros();
                        for (j, sign) in [(strip_offset, -1.0), (strip_offset + 1, 1.0)] {
                            for (k, weight) in control.weights(surface, j) {
                                hinge += sign * weight * nodes[k];
                            }
                        }
                        (
                            c,
                            normalized_direction(
                                &control.hinge_vector(surface, strip_offset),
                                &hinge,
                            ),
                        )
                    })
                    .collect();
                for chord_offset in 0..surface.nx {
                    let index = info.first_vortex_index + strip_offset * surface.nx + chord_offset;
                    let [n00, n10, n01, n11] = [
                        node(chord_offset, strip_offset),
                        node(chord_offset + 1, strip_offset),
                        node(chord_offset, strip_offset + 1),
                        node(chord_offset + 1, strip_offset + 1),
                    ];
                    let [d00, d10, d01, d11] = [nodes[n00], nodes[n10], nodes[n01], nodes[n11]];
                    let left = 0.75 * d00 + 0.25 * d10;
                    let right = 0.75 * d01 + 0.25 * d11;
                    let control_point = 0.125 * d00 + 0.375 * d10 + 0.125 * d01 + 0.375 * d11;
                    let diagonal_a = surface.nodes[n11] - surface.nodes[n00];
                    let diagonal_b = surface.nodes[n10] - surface.nodes[n01];
                    let base_normal = normalized_direction(
                        &diagonal_a.cross(&diagonal_b),
                        &((d11 - d00).cross(&diagonal_b) + diagonal_a.cross(&(d10 - d01))),
                    );
                    let panel_axes: Vec<Vec3> = axes
                        .iter()
                        .filter(|(c, _)| {
                            surface.controls[*c]
                                .panel_gain(chord_offset, strip_offset)
                                .abs()
                                > EPSILON
                        })
                        .map(|(_, axis)| *axis)
                        .collect();
                    out.set(
                        lattice,
                        self.condition,
                        index,
                        [left, right, control_point, base_normal],
                        &panel_axes,
                        chord,
                    );
                    if let Some(duplicate) = duplicate {
                        // The duplicate is the reflection, with its bound
                        // endpoints swapped to keep the circulation sense.
                        let mirrored =
                            duplicate.first_vortex_index + strip_offset * surface.nx + chord_offset;
                        let mirrored_axes: Vec<Vec3> =
                            panel_axes.iter().map(|a| reflected_direction(*a)).collect();
                        out.set(
                            lattice,
                            self.condition,
                            mirrored,
                            [
                                reflected_direction(right),
                                reflected_direction(left),
                                reflected_direction(control_point),
                                reflected_direction(base_normal),
                            ],
                            &mirrored_axes,
                            chord,
                        );
                    }
                }
            }
            slot += 1 + usize::from(surface.y_duplicated);
        }
        Ok(out)
    }

    /// The circulation tangent `dGamma` (one column per direction) and, per
    /// direction, the explicit geometric part of the velocity tangent at every
    /// bound-force point.
    fn tangent_state(&self, tangents: &[LatticeTangent]) -> Result<(MatX, Vec<Vec<Vec3>>)> {
        let mesh = self.solver.mesh();
        let n = mesh.vortex_count();
        let solution = self.solver.solution();
        let cores: Vec<_> = mesh.vortices().iter().map(SourceCore::new).collect();
        let control_induced = self.solver.control_velocity_matrix() * &solution.circulation;
        let inputs = TangentInputs {
            solver: self.solver,
            tangents,
            cores: &cores,
            control_induced: &control_induced,
            freestream: VortexLatticeSolver::freestream_direction(self.condition),
            omega: Vec3::new(
                self.condition.roll_rate,
                self.condition.pitch_rate,
                self.condition.yaw_rate,
            ),
            prandtl_glauert: prandtl_glauert_factor(self.solver.current_mach()),
        };
        let evaluate = |row: usize| tangent_row(&inputs, row);
        #[cfg(feature = "parallel")]
        let rows: Vec<_> = if n < PARALLEL_MIN_PANELS {
            (0..n).map(evaluate).collect()
        } else {
            use rayon::prelude::*;
            (0..n).into_par_iter().map(evaluate).collect()
        };
        #[cfg(not(feature = "parallel"))]
        let rows: Vec<_> = (0..n).map(evaluate).collect();

        let mut rhs = MatX::zeros(n, tangents.len());
        let mut velocity = vec![vec![Vec3::zeros(); n]; tangents.len()];
        for (row, (residual, explicit)) in rows.into_iter().enumerate() {
            for k in 0..tangents.len() {
                rhs[(row, k)] = -residual[k];
                velocity[k][row] = explicit[k];
            }
        }
        let circulation = self.solver.solve_linearized_batched(&rhs)?;
        Ok((circulation, velocity))
    }
}

/// The seven outputs, in the order [`AeroGradients`] stores them.
const OUTPUTS: [AeroOutput; 7] = [
    AeroOutput::Lift,
    AeroOutput::Drag,
    AeroOutput::Side,
    AeroOutput::Roll,
    AeroOutput::Pitch,
    AeroOutput::Yaw,
    AeroOutput::InducedDrag,
];

/// Below this many panels the tangent rows are not worth scheduling.
#[cfg(feature = "parallel")]
const PARALLEL_MIN_PANELS: usize = 128;

/// One direction pushed onto the lattice.
struct LatticeTangent {
    bound_left: Vec<Vec3>,
    bound_right: Vec<Vec3>,
    control_point: Vec<Vec3>,
    /// The tangent of the solved, control-rotated normal.
    normal: Vec<Vec3>,
    local_chord: Vec<Scalar>,
}

impl LatticeTangent {
    /// Stores one panel's tangents, rotating the base-normal tangent through
    /// the panel's control deflections.
    fn set(
        &mut self,
        lattice: &crate::solver::VortexLattice,
        condition: &FlightCondition,
        index: usize,
        [left, right, control_point, base_normal]: [Vec3; 4],
        axes: &[Vec3],
        chord: Scalar,
    ) {
        let influences = &lattice.control_influences()[index];
        self.bound_left[index] = left;
        self.bound_right[index] = right;
        self.control_point[index] = control_point;
        self.normal[index] = normal_jvp(
            lattice.vortices()[index].normal_at_control_point,
            base_normal,
            influences,
            axes,
            &vec![0.0; influences.len()],
            condition,
        );
        self.local_chord[index] = chord;
    }
}

/// Everything a tangent row reads, shared across rows.
struct TangentInputs<'a> {
    solver: &'a VortexLatticeSolver,
    tangents: &'a [LatticeTangent],
    cores: &'a [SourceCore],
    /// `3N`: the induced velocity at each control point.
    control_induced: &'a crate::core::VecX,
    freestream: Vec3,
    omega: Vec3,
    prandtl_glauert: Scalar,
}

/// One target row: the residual tangent `(dR/dx) dx` and the explicit
/// velocity tangent at its bound-force point, one entry per direction.
///
/// `R_i = sum_j Gamma_j n_i . v_c(i, j) + n_i . (U + omega x (c_i - r))`, the
/// second term only on panels the freestream reaches.
fn tangent_row(inputs: &TangentInputs<'_>, row: usize) -> (Vec<Scalar>, Vec<Vec3>) {
    let solver = inputs.solver;
    let mesh = solver.mesh();
    let target = &mesh.vortices()[row];
    let normal = solver.linearized_normals()[row];
    let circulation = &solver.solution().circulation;
    let tangents = inputs.tangents;
    let induced = Vec3::new(
        inputs.control_induced[3 * row],
        inputs.control_induced[3 * row + 1],
        inputs.control_induced[3 * row + 2],
    );
    let mut residual: Vec<Scalar> = tangents
        .iter()
        .map(|t| t.normal[row].dot(&induced))
        .collect();
    if target.affected_by_freestream {
        let local = inputs.freestream
            + inputs
                .omega
                .cross(&(target.control_point - solver.reference_point()));
        let by_control_point = normal.cross(&inputs.omega);
        for (value, t) in residual.iter_mut().zip(tangents) {
            *value += t.normal[row].dot(&local) + by_control_point.dot(&t.control_point[row]);
        }
    }
    let mut velocity = vec![Vec3::zeros(); tangents.len()];
    let centers: Vec<Vec3> = tangents
        .iter()
        .map(|t| 0.5 * (t.bound_left[row] + t.bound_right[row]))
        .collect();

    for (column, source) in mesh.vortices().iter().enumerate() {
        let gamma = circulation[column];
        if gamma == 0.0 {
            continue;
        }
        let same_component = source.component_index == target.component_index;
        let core = &inputs.cores[column];
        let radius = core.radius(same_component);
        let core_width = core.endpoint_gradient(same_component);
        let core_chord = core.chord_gradient(same_component);

        // Normalwash at the control point: one VJP with the normal serves
        // every direction, since the field point is `-(left + right)`.
        let kernel = HorseshoeDerivatives::new(
            &target.control_point,
            &source.bound_vortex_left,
            &source.bound_vortex_right,
            inputs.prandtl_glauert,
            radius,
            true,
        );
        let (by_left, by_right) = kernel.endpoint_vjp(&normal);
        let by_core = normal.dot(&kernel.core_derivative());

        // Velocity at the bound-force point, self-bound leg excluded.
        let load = HorseshoeDerivatives::new(
            &target.bound_vortex_center,
            &source.bound_vortex_left,
            &source.bound_vortex_right,
            inputs.prandtl_glauert,
            radius,
            row != column,
        );
        let jacobians = load.assembled_jacobians();
        let load_core = load.core_derivative();

        for (k, t) in tangents.iter().enumerate() {
            let d_left = t.bound_left[column];
            let d_right = t.bound_right[column];
            let d_core = core_width.dot(&(d_right - d_left)) + core_chord * t.local_chord[column];
            let d_point = t.control_point[row];
            residual[k] += gamma
                * (by_left.dot(&(d_left - d_point))
                    + by_right.dot(&(d_right - d_point))
                    + by_core * d_core);
            velocity[k] += gamma
                * (jacobians.bound_left * (d_left - centers[k])
                    + jacobians.bound_right * (d_right - centers[k])
                    + load_core * d_core);
        }
    }
    (residual, velocity)
}

/// `selection` with `output` added.
fn with_output(selection: OutputSelection, output: AeroOutput) -> OutputSelection {
    let only = OutputSelection::only(output);
    OutputSelection {
        lift: selection.lift || only.lift,
        drag: selection.drag || only.drag,
        side: selection.side || only.side,
        roll: selection.roll || only.roll,
        pitch: selection.pitch || only.pitch,
        yaw: selection.yaw || only.yaw,
        induced_drag: selection.induced_drag || only.induced_drag,
    }
}

fn prandtl_glauert_factor(mach: Scalar) -> Scalar {
    if mach < 1.0 {
        (1.0 - mach * mach).sqrt()
    } else {
        1.0
    }
}
