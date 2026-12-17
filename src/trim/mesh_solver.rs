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

//! Damped Newton trim of a prescribed, possibly deformed, direct mesh.

use crate::analysis::{Analysis, SolverMode};
use crate::core::{MatX, VecX};
use crate::error::{Result, ZephyrError};
use crate::geometry::MeshInput;
use crate::solver::{FlightCondition, VortexLatticeSolver};

use super::evaluation::{
    linearize_selective, linearize_trim_states, selective_inputs, selective_values,
};
use super::{AeroLinearization, AeroQuantity, MeshTrimProblem, aerodynamic_values};

/// Numerical diagnostics, with residuals in their physical quantity units.
#[derive(Clone, Debug)]
pub struct TrimDiagnostics {
    /// Accepted Newton steps.
    pub iterations: usize,
    /// Final unscaled residuals, in balance-row order.
    pub residuals: Vec<f64>,
    /// Singular-value ratio of the scaled final Jacobian.
    pub singular_value_ratio: f64,
}

/// Converged mesh trim and the linearization used for exact implicit sensitivities.
#[derive(Clone, Debug)]
pub struct MeshTrimSolution {
    /// Solved operating condition, including realized surface commands.
    pub condition: FlightCondition,
    /// Matching converged aerodynamic state and cached influence factorization.
    pub solver: VortexLatticeSolver,
    /// Solved independent states.
    pub states: VecX,
    /// Coefficient then dimensional resultant values.
    pub values: [f64; 12],
    /// Configuration of the converged residual problem.
    pub problem: MeshTrimProblem,
    /// Output-state derivatives selected by the balance equations. Other rows
    /// may be zero; `compute_partials` selects the requested functions as well.
    pub state_partials: MatX,
    /// Scaled residual Jacobian with respect to physical state values.
    pub jacobian: MatX,
    /// Convergence and conditioning diagnostics.
    pub diagnostics: TrimDiagnostics,
    pub(crate) mesh: MeshInput,
    pub(crate) factorization: nalgebra::linalg::LU<f64, nalgebra::Dyn, nalgebra::Dyn>,
}

/// Converged mesh trim on the selective [`Analysis`], in one of its solver
/// modes, with the linearization its sensitivities reuse.
///
/// It is what [`MeshTrimSolver::solve_selective`] returns: the counterpart of
/// [`MeshTrimSolution`] whose every solve ran in [`Self::mode`], so a
/// half-wing trim factors one semispan throughout.
#[derive(Clone, Debug)]
pub struct SelectiveTrimSolution {
    /// Solved operating condition, including realized surface commands.
    pub condition: FlightCondition,
    /// The analysis, solved at [`Self::condition`]. A further
    /// [`Analysis::evaluate`] there, in [`Self::mode`], reuses that solve.
    pub analysis: Analysis,
    /// The solver mode every solve of the trim ran in.
    pub mode: SolverMode,
    /// Solved independent states.
    pub states: VecX,
    /// Coefficient then dimensional resultant values. In half-wing mode the
    /// lateral ones (`CY`, `Cl`, `Cn`, `Fy`, `Mx`, `Mz`) are those of the
    /// symmetric solution, zero.
    pub values: [f64; 12],
    /// Configuration of the converged residual problem.
    pub problem: MeshTrimProblem,
    /// Output-state derivatives selected by the balance equations.
    pub state_partials: MatX,
    /// Scaled residual Jacobian with respect to physical state values.
    pub jacobian: MatX,
    /// Convergence and conditioning diagnostics.
    pub diagnostics: TrimDiagnostics,
    pub(crate) mesh: MeshInput,
    pub(crate) factorization: nalgebra::linalg::LU<f64, nalgebra::Dyn, nalgebra::Dyn>,
}

/// Internal trim root finder, independent of MDO transport.
#[derive(Clone, Copy, Debug, Default)]
pub struct MeshTrimSolver;

/// What the Newton iteration asks of an aerodynamic model.
trait Backend {
    /// Solve at `condition` and return the twelve quantities.
    fn values(&mut self, condition: &FlightCondition) -> Result<[f64; 12]>;
    /// The quantities' partials with respect to the solved states at
    /// `condition`, the one last solved.
    fn linearize(
        &mut self,
        condition: &FlightCondition,
        quantities: &[AeroQuantity],
        problem: &MeshTrimProblem,
    ) -> Result<AeroLinearization>;
}

struct Lattice<'a> {
    solver: VortexLatticeSolver,
    mesh: &'a MeshInput,
}

impl Backend for Lattice<'_> {
    fn values(&mut self, condition: &FlightCondition) -> Result<[f64; 12]> {
        self.solver.solve(condition)?;
        Ok(aerodynamic_values(self.mesh, &self.solver, condition))
    }

    fn linearize(
        &mut self,
        condition: &FlightCondition,
        quantities: &[AeroQuantity],
        problem: &MeshTrimProblem,
    ) -> Result<AeroLinearization> {
        linearize_trim_states(
            self.mesh,
            &self.solver,
            condition,
            quantities,
            problem.solves_beyond_alpha(),
        )
    }
}

struct Selective<'a> {
    analysis: Analysis,
    mode: SolverMode,
    mesh: &'a MeshInput,
}

impl Backend for Selective<'_> {
    fn values(&mut self, condition: &FlightCondition) -> Result<[f64; 12]> {
        selective_values(&mut self.analysis, self.mode, self.mesh, condition)
    }

    fn linearize(
        &mut self,
        condition: &FlightCondition,
        quantities: &[AeroQuantity],
        problem: &MeshTrimProblem,
    ) -> Result<AeroLinearization> {
        // Only the inputs a solved state moves: the variables themselves and
        // the surfaces a mixer command drives.
        let inputs: Vec<_> = selective_inputs(self.mesh, false)
            .into_iter()
            .filter(|(name, _)| {
                problem.variables.iter().any(|v| &v.name == name)
                    || problem.mixer.as_ref().is_some_and(|mixer| {
                        mixer
                            .surfaces
                            .iter()
                            .any(|surface| name == &format!("control_{surface}"))
                    })
            })
            .collect();
        linearize_selective(
            &mut self.analysis,
            self.mode,
            self.mesh,
            condition,
            quantities,
            &inputs,
        )
    }
}

/// What a converged Newton iteration leaves besides its aerodynamic model.
struct Converged {
    condition: FlightCondition,
    states: VecX,
    values: [f64; 12],
    state_partials: MatX,
    jacobian: MatX,
    diagnostics: TrimDiagnostics,
}

/// The quantities a half-wing trim may balance: those of the symmetric
/// solution that are not identically zero.
const SYMMETRIC: [AeroQuantity; 6] = [
    AeroQuantity::CL,
    AeroQuantity::CD,
    AeroQuantity::Cm,
    AeroQuantity::Fx,
    AeroQuantity::Fz,
    AeroQuantity::My,
];

/// Reject a trim the half system cannot hold: a lateral state, an
/// antisymmetric control or a lateral balance.
pub(crate) fn validate_half(mesh: &MeshInput, problem: &MeshTrimProblem) -> Result<()> {
    let invalid = |message: String| Err(ZephyrError::InvalidTrim(message));
    for variable in &problem.variables {
        if ["beta", "roll_rate", "yaw_rate"].contains(&variable.name.as_str()) {
            return invalid(format!(
                "half-wing trim cannot solve for {}: the half system holds only the symmetric                  solution; use full mode",
                variable.name
            ));
        }
    }
    let commanded: Vec<&str> = match &problem.mixer {
        Some(mixer) => mixer.surfaces.iter().map(String::as_str).collect(),
        None => Vec::new(),
    };
    for surface in &mesh.surfaces {
        for control in &surface.controls {
            let solved = commanded.contains(&control.name.as_str())
                || problem
                    .variables
                    .iter()
                    .any(|v| v.name == format!("control_{}", control.name));
            if solved && control.duplicate_sign != 1.0 {
                return invalid(format!(
                    "half-wing trim cannot solve for the antisymmetric control {}; use full mode",
                    control.name
                ));
            }
        }
    }
    for balance in &problem.balances {
        if !SYMMETRIC.contains(&balance.quantity) {
            return invalid(format!(
                "half-wing trim cannot balance {}, which is zero in the symmetric solution;                  use full mode",
                balance.quantity.name()
            ));
        }
    }
    Ok(())
}

fn failure(message: &str, z: &VecX, residual: &VecX, problem: &MeshTrimProblem) -> ZephyrError {
    let rows: Vec<_> = problem
        .balances
        .iter()
        .zip(residual.iter())
        .map(|(b, r)| (b.quantity.name(), r * b.scale))
        .collect();
    ZephyrError::TrimFailed(format!(
        "{message}; states={:?}; physical residuals={rows:?}",
        z.as_slice()
    ))
}

impl MeshTrimSolver {
    /// Converge a square trim system for prescribed mesh, targets, and external loads.
    ///
    /// Initial guesses are configuration. No derivatives of solver iterations or
    /// guesses enter the converged explicit mapping.
    pub fn solve(
        &self,
        mesh: &MeshInput,
        base: &FlightCondition,
        problem: &MeshTrimProblem,
        targets: &[f64],
        external: &[f64; 6],
    ) -> Result<MeshTrimSolution> {
        self.solve_with_solver(
            VortexLatticeSolver::new(),
            mesh,
            base,
            problem,
            targets,
            external,
        )
    }

    /// [`Self::solve`] with a caller-configured solver.
    ///
    /// The solver's geometry is replaced by `mesh`; its other settings are
    /// kept, as [`VortexLatticeSolver::set_mesh`] keeps them. This is how the
    /// opt-in [`VortexLatticeSolver::set_mirror_reuse`] and
    /// [`VortexLatticeSolver::set_symmetric_factorization`] reach every solve
    /// of the Newton iteration and the returned
    /// [`MeshTrimSolution::solver`], whose factorization the trim
    /// sensitivities reuse. [`Self::solve`] passes
    /// [`VortexLatticeSolver::new`].
    pub fn solve_with_solver(
        &self,
        mut solver: VortexLatticeSolver,
        mesh: &MeshInput,
        base: &FlightCondition,
        problem: &MeshTrimProblem,
        targets: &[f64],
        external: &[f64; 6],
    ) -> Result<MeshTrimSolution> {
        problem.validate(mesh)?;
        problem.residual(&[0.0; 12], targets, external)?;
        solver.set_mesh(mesh)?;
        let mut backend = Lattice { solver, mesh };
        let converged = newton(&mut backend, base, problem, targets, external)?;
        Ok(MeshTrimSolution {
            condition: converged.condition,
            solver: backend.solver,
            states: converged.states,
            values: converged.values,
            problem: problem.clone(),
            state_partials: converged.state_partials,
            mesh: mesh.clone(),
            factorization: converged.jacobian.clone().lu(),
            jacobian: converged.jacobian,
            diagnostics: converged.diagnostics,
        })
    }

    /// [`Self::solve`] on the selective [`Analysis`], in `mode`.
    ///
    /// Every solve of the Newton iteration, and the linearization its steps
    /// and sensitivities use, runs through `analysis` in that mode, so
    /// [`SolverMode::HalfWing`] trims a symmetric aircraft on one semispan.
    /// The mesh is the one `analysis` was built from
    /// ([`Analysis::from_mesh`]); an analysis of a section-based aircraft is
    /// refused. Its mirror-reuse and symmetric-factorization settings apply.
    ///
    /// Half-wing mode holds only the symmetric solution. Besides what
    /// [`Analysis::evaluate`] requires there (every surface duplicated about
    /// `y = 0`, none in the symmetry plane, zero sideslip, roll rate and yaw
    /// rate, no deflected antisymmetric control), the problem may solve only
    /// for `alpha`, `pitch_rate` and symmetric controls, and may balance only
    /// `CL`, `CD`, `Cm`, `Fx`, `Fz` and `My`.
    pub fn solve_selective(
        &self,
        analysis: Analysis,
        mode: SolverMode,
        base: &FlightCondition,
        problem: &MeshTrimProblem,
        targets: &[f64],
        external: &[f64; 6],
    ) -> Result<SelectiveTrimSolution> {
        let Some(mesh) = analysis.mesh_input().cloned() else {
            return Err(ZephyrError::InvalidTrim(
                "selective trim requires an analysis built from a direct mesh".into(),
            ));
        };
        let mesh = &mesh;
        problem.validate(mesh)?;
        problem.residual(&[0.0; 12], targets, external)?;
        if mode == SolverMode::HalfWing {
            validate_half(mesh, problem)?;
        }
        let mut backend = Selective {
            analysis,
            mode,
            mesh,
        };
        let converged = newton(&mut backend, base, problem, targets, external)?;
        Ok(SelectiveTrimSolution {
            condition: converged.condition,
            analysis: backend.analysis,
            mode,
            states: converged.states,
            values: converged.values,
            problem: problem.clone(),
            state_partials: converged.state_partials,
            mesh: mesh.clone(),
            factorization: converged.jacobian.clone().lu(),
            jacobian: converged.jacobian,
            diagnostics: converged.diagnostics,
        })
    }
}

/// The damped Newton iteration both solvers share.
fn newton(
    backend: &mut impl Backend,
    base: &FlightCondition,
    problem: &MeshTrimProblem,
    targets: &[f64],
    external: &[f64; 6],
) -> Result<Converged> {
    let mut z = VecX::from_iterator(
        problem.variables.len(),
        problem.variables.iter().map(|v| v.initial_guess),
    );
    let mut condition = problem.condition(base, &z)?;
    let mut values = backend.values(&condition)?;
    let mut residual = problem.residual(&values, targets, external)?;
    let initial = residual.map(f64::abs);
    let quantities: Vec<_> = problem.balances.iter().map(|b| b.quantity).collect();
    for iteration in 0..=problem.options.max_iterations {
        let aero = backend.linearize(&condition, &quantities, problem)?;
        let state_partials = problem.state_partials(&aero);
        let jacobian = problem.residual_jacobian(&state_partials);
        let scaled = MatX::from_fn(jacobian.nrows(), jacobian.ncols(), |r, c| {
            jacobian[(r, c)] * problem.variables[c].scale
        });
        if scaled.iter().any(|v| !v.is_finite()) || residual.iter().any(|v| !v.is_finite()) {
            return Err(failure(
                "nonfinite trim linearization",
                &z,
                &residual,
                problem,
            ));
        }
        let sv = scaled.clone().svd(false, false).singular_values;
        let ratio = if sv.max() > 0.0 {
            sv.min() / sv.max()
        } else {
            0.0
        };
        if ratio <= problem.options.rank_tolerance {
            return Err(failure(
                "singular or ineffective trim variables",
                &z,
                &residual,
                problem,
            ));
        }
        if residual.iter().zip(initial.iter()).all(|(r, first)| {
            r.abs()
                <= problem.options.absolute_tolerance + problem.options.relative_tolerance * first
        }) {
            let diagnostics = TrimDiagnostics {
                iterations: iteration,
                residuals: residual
                    .iter()
                    .zip(&problem.balances)
                    .map(|(r, b)| r * b.scale)
                    .collect(),
                singular_value_ratio: ratio,
            };
            return Ok(Converged {
                condition,
                states: z,
                values,
                state_partials,
                jacobian,
                diagnostics,
            });
        }
        if iteration == problem.options.max_iterations {
            break;
        }
        let scaled_step = scaled
            .lu()
            .solve(&(-&residual))
            .ok_or_else(|| failure("singular Newton system", &z, &residual, problem))?;
        let step = VecX::from_fn(z.len(), |i, _| scaled_step[i] * problem.variables[i].scale);
        let norm = residual.norm();
        let mut accepted = None;
        let mut fraction = 1.0;
        for _ in 0..problem.options.max_backtracks {
            let trial_z = &z + fraction * &step;
            if let Ok(trial_condition) = problem.condition(base, &trial_z)
                && let Ok(trial_values) = backend.values(&trial_condition)
            {
                let trial_residual = problem.residual(&trial_values, targets, external)?;
                if trial_residual.iter().all(|v| v.is_finite())
                    && trial_residual.norm() < (1.0 - 1e-4 * fraction) * norm
                {
                    accepted = Some((trial_z, trial_condition, trial_values, trial_residual));
                    break;
                }
            }
            fraction *= 0.5;
        }
        let Some((next_z, next_condition, next_values, next_residual)) = accepted else {
            return Err(failure(
                "line search could not find an admissible improving step",
                &z,
                &residual,
                problem,
            ));
        };
        z = next_z;
        condition = next_condition;
        values = next_values;
        residual = next_residual;
    }
    Err(failure("iteration limit exceeded", &z, &residual, problem))
}
