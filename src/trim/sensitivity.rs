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

//! Analytical derivatives of the complete trimmed explicit mapping.

use super::evaluation::{linearize_selective, selective_inputs};
use super::{
    AeroLinearization, AeroQuantity, MeshTrimProblem, MeshTrimSolution, SelectiveTrimSolution,
    linearize_aerodynamics,
};
use crate::analysis::Input;
use crate::core::MatX;
use crate::error::{Result, ZephyrError};
use crate::geometry::MeshInput;
use std::collections::BTreeMap;

/// Output/input derivative blocks, flattened in output-major order.
pub type TrimPartials = BTreeMap<(String, String), Vec<f64>>;

impl MeshTrimSolution {
    /// Differentiate requested functions and all solved trim states.
    ///
    /// Input blocks include balance targets and `external_Fx` through
    /// `external_Mz` when a dimensional balance is present. Node blocks can be
    /// omitted when geometry is held fixed. Every block includes trim response.
    pub fn compute_partials(
        &self,
        mesh: &MeshInput,
        outputs: &[AeroQuantity],
        nodes: bool,
    ) -> Result<TrimPartials> {
        self.partials(
            mesh,
            outputs,
            nodes,
            outputs.len() <= self.problem.variables.len(),
            BTreeMap::new(),
        )
    }

    /// [`Self::compute_partials`] with further input blocks.
    ///
    /// Each block holds the twelve aerodynamic quantities' direct partials
    /// with respect to an input the standard linearization does not know (a
    /// control's gain or hinge line), at the converged operating condition.
    /// They are carried through the trim response like every other input.
    #[cfg_attr(not(feature = "philote"), allow(dead_code))]
    pub(crate) fn compute_partials_with(
        &self,
        mesh: &MeshInput,
        outputs: &[AeroQuantity],
        nodes: bool,
        blocks: BTreeMap<String, MatX>,
    ) -> Result<TrimPartials> {
        self.partials(
            mesh,
            outputs,
            nodes,
            outputs.len() <= self.problem.variables.len(),
            blocks,
        )
    }

    /// Evaluate the same trimmed derivatives using transpose solves for functions.
    pub fn compute_partials_adjoint(
        &self,
        mesh: &MeshInput,
        outputs: &[AeroQuantity],
        nodes: bool,
    ) -> Result<TrimPartials> {
        self.partials(mesh, outputs, nodes, true, BTreeMap::new())
    }

    fn partials(
        &self,
        mesh: &MeshInput,
        outputs: &[AeroQuantity],
        nodes: bool,
        adjoint: bool,
        blocks: BTreeMap<String, MatX>,
    ) -> Result<TrimPartials> {
        if mesh != &self.mesh {
            return Err(ZephyrError::InvalidTrim(
                "derivative mesh must match the converged trim mesh".into(),
            ));
        }
        let quantities: Vec<_> = outputs
            .iter()
            .copied()
            .chain(self.problem.balances.iter().map(|b| b.quantity))
            .collect();
        let aero = linearize_aerodynamics(mesh, &self.solver, &self.condition, &quantities, nodes)?;
        trimmed_partials(
            &self.problem,
            &self.jacobian,
            &self.factorization,
            aero,
            outputs,
            adjoint,
            blocks,
        )
    }
}

impl SelectiveTrimSolution {
    /// Differentiate requested functions and all solved trim states, as
    /// [`MeshTrimSolution::compute_partials`] does.
    ///
    /// The linearization comes from the selective analysis in the solution's
    /// mode. In half-wing mode the blocks of antisymmetric inputs (`beta`,
    /// `roll_rate`, `yaw_rate`, an antisymmetric control) are zero, which is
    /// exact for the symmetric functions and the solved states.
    pub fn compute_partials(
        &mut self,
        outputs: &[AeroQuantity],
        nodes: bool,
    ) -> Result<TrimPartials> {
        self.compute_partials_with(outputs, nodes, &[])
    }

    /// [`Self::compute_partials`] with further inputs of the analysis, each
    /// under the name its blocks are to carry: a control's gain or hinge line.
    pub fn compute_partials_with(
        &mut self,
        outputs: &[AeroQuantity],
        nodes: bool,
        extra: &[(String, Input)],
    ) -> Result<TrimPartials> {
        let quantities: Vec<_> = outputs
            .iter()
            .copied()
            .chain(self.problem.balances.iter().map(|b| b.quantity))
            .collect();
        let mut inputs = selective_inputs(&self.mesh, nodes);
        inputs.extend(extra.iter().cloned());
        let aero = linearize_selective(
            &mut self.analysis,
            self.mode,
            &self.mesh,
            &self.condition,
            &quantities,
            &inputs,
        )?;
        trimmed_partials(
            &self.problem,
            &self.jacobian,
            &self.factorization,
            aero,
            outputs,
            outputs.len() <= self.problem.variables.len(),
            BTreeMap::new(),
        )
    }
}

/// The trimmed totals of `outputs` and of every solved state, from a
/// linearization at the converged condition and the factorized residual
/// Jacobian.
fn trimmed_partials(
    problem: &MeshTrimProblem,
    jacobian: &MatX,
    factorization: &nalgebra::linalg::LU<f64, nalgebra::Dyn, nalgebra::Dyn>,
    mut aero: AeroLinearization,
    outputs: &[AeroQuantity],
    adjoint: bool,
    blocks: BTreeMap<String, MatX>,
) -> Result<TrimPartials> {
    let fz = problem.state_partials(&aero);
    aero.partials.retain(|name, _| !problem.owns(name));
    aero.partials.extend(blocks);
    for balance in &problem.balances {
        aero.partials
            .insert(balance.target_input.clone(), MatX::zeros(12, 1));
    }
    if problem
        .balances
        .iter()
        .any(|b| b.quantity.load_index().is_some())
    {
        for q in &AeroQuantity::ALL[6..] {
            aero.partials
                .insert(format!("external_{}", q.name()), MatX::zeros(12, 1));
        }
    }
    let mut result = BTreeMap::new();
    let lambdas = if adjoint {
        let rhs = MatX::from_fn(problem.variables.len(), outputs.len(), |r, c| {
            fz[(outputs[c] as usize, r)]
        });
        Some(
            jacobian
                .transpose()
                .lu()
                .solve(&rhs)
                .ok_or_else(|| ZephyrError::TrimFailed("singular trim adjoint".into()))?,
        )
    } else {
        None
    };
    // The small state solve is shared across every output in each input block.
    for (name, fp) in aero.partials {
        let mut rp = MatX::from_fn(problem.balances.len(), fp.ncols(), |r, c| {
            fp[(problem.balances[r].quantity as usize, c)] / problem.balances[r].scale
        });
        for (row, balance) in problem.balances.iter().enumerate() {
            if name == balance.target_input {
                rp[(row, 0)] -= 1.0 / balance.scale;
            }
            if balance.quantity.load_index().is_some()
                && name == format!("external_{}", balance.quantity.name())
            {
                rp[(row, 0)] += 1.0 / balance.scale;
            }
        }
        let zp = factorization
            .solve(&(-&rp))
            .ok_or_else(|| ZephyrError::TrimFailed("singular sensitivity system".into()))?;
        let total = &fp + &fz * &zp;
        for (out_col, output) in outputs.iter().enumerate() {
            result.insert(
                (output.name().into(), name.clone()),
                (0..total.ncols())
                    .map(|c| {
                        if let Some(lambda) = &lambdas {
                            fp[(*output as usize, c)] - lambda.column(out_col).dot(&rp.column(c))
                        } else {
                            total[(*output as usize, c)]
                        }
                    })
                    .collect(),
            );
        }
        for (row, variable) in problem.variables.iter().enumerate() {
            result.insert(
                (variable.name.clone(), name.clone()),
                (0..zp.ncols()).map(|c| zp[(row, c)]).collect(),
            );
        }
        if let Some(mixer) = &problem.mixer {
            for (row, surface) in mixer.surfaces.iter().enumerate() {
                result.insert(
                    (format!("control_{surface}"), name.clone()),
                    (0..zp.ncols())
                        .map(|c| {
                            mixer
                                .commands
                                .iter()
                                .enumerate()
                                .map(|(col, command)| {
                                    let state = problem
                                        .variables
                                        .iter()
                                        .position(|v| v.name == *command)
                                        .expect("validated command");
                                    mixer.matrix[row][col] * zp[(state, c)]
                                })
                                .sum()
                        })
                        .collect(),
                );
            }
        }
    }
    Ok(result)
}
