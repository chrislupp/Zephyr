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

//! Selected aerodynamic quantities and their fixed-operating-state partials.

use std::collections::BTreeMap;

use crate::aero::ForceCalculator;
use crate::analysis::{
    Analysis, AnalysisRequest, GradientRequest, GradientValue, Input, Output, SolverMode,
};
use crate::core::MatX;
use crate::error::{Result, ZephyrError};
use crate::geometry::MeshInput;
use crate::gradients::{GradientCalculator, OutputSelection};
use crate::solver::{FlightCondition, VortexLatticeSolver};

/// An exposed scalar function of the aerodynamic solution.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
#[repr(usize)]
pub enum AeroQuantity {
    /// Stability-axis lift coefficient.
    CL,
    /// Near-field drag coefficient.
    CD,
    /// Body side-force coefficient.
    CY,
    /// Conventional rolling-moment coefficient.
    Cl,
    /// Pitching-moment coefficient.
    Cm,
    /// Conventional yawing-moment coefficient.
    Cn,
    /// Dimensional force along the mesh x axis, positive with drag at zero alpha.
    Fx,
    /// Dimensional force along the mesh y axis.
    Fy,
    /// Dimensional force along the mesh z axis, positive with lift at zero alpha.
    Fz,
    /// Mathematical right-hand moment about the mesh x axis.
    Mx,
    /// Mathematical right-hand moment about the mesh y axis.
    My,
    /// Mathematical right-hand moment about the mesh z axis.
    Mz,
}

impl AeroQuantity {
    /// All supported quantities, in coefficient then dimensional-load order.
    pub const ALL: [Self; 12] = [
        Self::CL,
        Self::CD,
        Self::CY,
        Self::Cl,
        Self::Cm,
        Self::Cn,
        Self::Fx,
        Self::Fy,
        Self::Fz,
        Self::Mx,
        Self::My,
        Self::Mz,
    ];

    /// Parse an exact, case-sensitive public quantity name.
    #[must_use]
    pub fn from_name(name: &str) -> Option<Self> {
        Self::ALL.into_iter().find(|q| q.name() == name)
    }

    /// Public variable name.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::CL => "CL",
            Self::CD => "CD",
            Self::CY => "CY",
            Self::Cl => "Cl",
            Self::Cm => "Cm",
            Self::Cn => "Cn",
            Self::Fx => "Fx",
            Self::Fy => "Fy",
            Self::Fz => "Fz",
            Self::Mx => "Mx",
            Self::My => "My",
            Self::Mz => "Mz",
        }
    }

    /// Philote-compatible units.
    #[must_use]
    pub const fn units(self) -> &'static str {
        match self {
            Self::Fx | Self::Fy | Self::Fz => "N",
            Self::Mx | Self::My | Self::Mz => "N*m",
            _ => "",
        }
    }

    pub(crate) fn load_index(self) -> Option<usize> {
        (self as usize).checked_sub(6)
    }
}

/// Values and input Jacobian blocks, with rows indexed by [`AeroQuantity`].
///
/// Circulation has already been eliminated. Operating variables are held
/// fixed while differentiating other inputs; these are not trimmed totals.
#[derive(Clone, Debug)]
pub struct AeroLinearization {
    /// All twelve aerodynamic values.
    pub values: [f64; 12],
    /// Each block has twelve rows and one column per scalar input coordinate.
    pub partials: BTreeMap<String, MatX>,
}

/// Evaluate coefficients and dimensional, right-hand body resultants.
///
/// Moments are about `mesh.reference.moment_reference_point`. Zephyr's Cl/Cn
/// sign flips are removed for Mx/Mz; all moment coefficients use reference chord.
#[must_use]
pub fn aerodynamic_values(
    mesh: &MeshInput,
    solver: &VortexLatticeSolver,
    condition: &FlightCondition,
) -> [f64; 12] {
    let result = ForceCalculator::new().compute_with_references(
        &mesh.reference,
        solver.mesh(),
        solver.solution(),
        condition,
    );
    let c = result.coefficients;
    let qs = condition.dynamic_pressure * mesh.reference.area;
    let qsc = qs * mesh.reference.chord;
    [
        c.lift,
        c.drag,
        c.side,
        c.roll,
        c.pitch,
        c.yaw,
        qs * result.body_force.x,
        qs * result.body_force.y,
        qs * result.body_force.z,
        -qsc * c.roll,
        qsc * c.pitch,
        -qsc * c.yaw,
    ]
}

fn selection(quantities: &[AeroQuantity]) -> OutputSelection {
    let mut s = OutputSelection::none();
    for q in quantities {
        match q {
            AeroQuantity::CL => s.lift = true,
            AeroQuantity::CD => s.drag = true,
            AeroQuantity::CY | AeroQuantity::Fy => s.side = true,
            AeroQuantity::Cl | AeroQuantity::Mx => s.roll = true,
            AeroQuantity::Cm | AeroQuantity::My => s.pitch = true,
            AeroQuantity::Cn | AeroQuantity::Mz => s.yaw = true,
            AeroQuantity::Fx | AeroQuantity::Fz => {
                s.lift = true;
                s.drag = true;
            }
        }
    }
    s
}

/// Linearize selected quantities at a matching solved aerodynamic state.
///
/// Set `nodes` to false inside Newton iterations to avoid mesh adjoint work.
/// Unselected coefficient derivative rows are zero. Dimensional quantities
/// requested through `quantities` have their necessary coefficient rows selected.
pub fn linearize_aerodynamics(
    mesh: &MeshInput,
    solver: &VortexLatticeSolver,
    condition: &FlightCondition,
    quantities: &[AeroQuantity],
    nodes: bool,
) -> Result<AeroLinearization> {
    linearize(mesh, solver, condition, quantities, nodes, false)
}

// Trim varies alpha, beta, body rates, and controls. The common longitudinal
// case, alpha and controls only, bypasses the sideslip, Mach, rate and
// reference derivative assembly inside Newton.
pub(crate) fn linearize_trim_states(
    mesh: &MeshInput,
    solver: &VortexLatticeSolver,
    condition: &FlightCondition,
    quantities: &[AeroQuantity],
    beyond_alpha: bool,
) -> Result<AeroLinearization> {
    linearize(mesh, solver, condition, quantities, false, !beyond_alpha)
}

fn linearize(
    mesh: &MeshInput,
    solver: &VortexLatticeSolver,
    condition: &FlightCondition,
    quantities: &[AeroQuantity],
    nodes: bool,
    alpha_only: bool,
) -> Result<AeroLinearization> {
    solver.check_solved_condition(condition)?;
    if solver.mesh().mesh_input() != Some(mesh) {
        return Err(ZephyrError::InvalidTrim(
            "linearization mesh must match the solved aerodynamic mesh".into(),
        ));
    }
    let values = aerodynamic_values(mesh, solver, condition);
    let mut calculator = GradientCalculator::new();
    calculator.set_output_selection(selection(quantities));
    let flight = calculator.flight_gradients_at_solution(solver, condition, alpha_only)?;
    let mut partials = BTreeMap::new();
    for (name, gradient) in [
        ("alpha", flight.by_alpha),
        ("beta", flight.by_beta),
        ("mach", flight.by_mach),
        ("roll_rate", flight.by_roll_rate),
        ("pitch_rate", flight.by_pitch_rate),
        ("yaw_rate", flight.by_yaw_rate),
        ("moment_ref_x", flight.by_moment_reference[0]),
        ("moment_ref_y", flight.by_moment_reference[1]),
        ("moment_ref_z", flight.by_moment_reference[2]),
    ] {
        let c = gradient.coefficients;
        let v = [c.lift, c.drag, c.side, c.roll, c.pitch, c.yaw];
        partials.insert(
            name.into(),
            MatX::from_fn(12, 1, |r, _| v.get(r).copied().unwrap_or(0.0)),
        );
    }
    for control in calculator.control_gradients_at_solution(solver, condition)? {
        let c = control.by_deflection.coefficients;
        let v = [c.lift, c.drag, c.side, c.roll, c.pitch, c.yaw];
        partials.insert(
            format!("control_{}", control.name),
            MatX::from_fn(12, 1, |r, _| v.get(r).copied().unwrap_or(0.0)),
        );
    }
    if nodes {
        for surface in calculator.node_gradients_at_solution(mesh, solver, condition)? {
            let blocks = [
                &surface.lift,
                &surface.drag,
                &surface.side,
                &surface.roll,
                &surface.pitch,
                &surface.yaw,
            ];
            let n = surface.lift.nodes.len() * 3;
            partials.insert(
                surface.surface_name,
                MatX::from_fn(12, n, |r, c| {
                    if r < 6 {
                        blocks[r].nodes[c / 3][c % 3]
                    } else {
                        0.0
                    }
                }),
            );
        }
    }
    for name in [
        "reference_area",
        "reference_chord",
        "reference_span",
        "dynamic_pressure",
    ] {
        let mut block = MatX::zeros(12, 1);
        for r in 0..6 {
            block[(r, 0)] = match name {
                "reference_area" => -values[r] / mesh.reference.area,
                "reference_chord" if r >= 3 => -values[r] / mesh.reference.chord,
                _ => 0.0,
            };
        }
        partials.insert(name.into(), block);
    }
    for (name, block) in &mut partials {
        dimensional_rows(name, block, &values, mesh, condition);
    }
    Ok(AeroLinearization { values, partials })
}

/// The six coefficients in [`AeroQuantity`] row order, as the selective
/// analysis names them.
const COEFFICIENTS: [Output; 6] = [
    Output::Lift,
    Output::Drag,
    Output::Side,
    Output::Roll,
    Output::Pitch,
    Output::Yaw,
];

/// [`aerodynamic_values`] from a selective analysis, in `mode`.
///
/// The analysis is solved at `condition` if it is not already. The
/// resultants follow from the coefficients by the same rotation and
/// redimensionalization [`dimensional_rows`] differentiates.
pub(crate) fn selective_values(
    analysis: &mut Analysis,
    mode: SolverMode,
    mesh: &MeshInput,
    condition: &FlightCondition,
) -> Result<[f64; 12]> {
    let request = AnalysisRequest {
        mode,
        outputs: COEFFICIENTS.to_vec(),
        ..AnalysisRequest::default()
    };
    let result = analysis.evaluate(condition, &request)?;
    let c = COEFFICIENTS.map(|output| result.outputs[&output]);
    let (sin, cos) = condition.alpha.sin_cos();
    let qs = condition.dynamic_pressure * mesh.reference.area;
    let qsc = qs * mesh.reference.chord;
    Ok([
        c[0],
        c[1],
        c[2],
        c[3],
        c[4],
        c[5],
        qs * (cos * c[1] - sin * c[0]),
        qs * c[2],
        qs * (sin * c[1] + cos * c[0]),
        -qsc * c[3],
        qsc * c[4],
        -qsc * c[5],
    ])
}

/// The inputs every selective linearization differentiates against, by the
/// names [`linearize_aerodynamics`] gives its blocks: the flight condition,
/// the reference quantities, each distinct control and, with `nodes`, each
/// surface's node coordinates.
pub(crate) fn selective_inputs(mesh: &MeshInput, nodes: bool) -> Vec<(String, Input)> {
    let mut inputs: Vec<(String, Input)> = [
        ("alpha", Input::Alpha),
        ("beta", Input::Beta),
        ("mach", Input::Mach),
        ("roll_rate", Input::RollRate),
        ("pitch_rate", Input::PitchRate),
        ("yaw_rate", Input::YawRate),
        ("moment_ref_x", Input::MomentReference(0)),
        ("moment_ref_y", Input::MomentReference(1)),
        ("moment_ref_z", Input::MomentReference(2)),
        ("reference_area", Input::ReferenceArea),
        ("reference_chord", Input::ReferenceChord),
        ("reference_span", Input::ReferenceSpan),
        ("dynamic_pressure", Input::DynamicPressure),
    ]
    .into_iter()
    .map(|(name, input)| (name.to_owned(), input))
    .collect();
    let controls: std::collections::BTreeSet<&str> = mesh
        .surfaces
        .iter()
        .flat_map(|surface| surface.controls.iter().map(|control| control.name.as_str()))
        .collect();
    for control in controls {
        inputs.push((
            format!("control_{control}"),
            Input::Control(control.to_owned()),
        ));
    }
    if nodes {
        for (index, surface) in mesh.surfaces.iter().enumerate() {
            inputs.push((surface.name.clone(), Input::MeshNodes(index)));
        }
    }
    inputs
}

/// Whether half-wing mode cannot differentiate with respect to `input`: an
/// antisymmetric disturbance, whose response the half system does not hold.
/// The symmetric quantities' derivatives with respect to one are exactly
/// zero at the symmetric condition half-wing mode requires.
fn antisymmetric(input: &Input, mesh: &MeshInput) -> bool {
    match input {
        Input::Beta | Input::RollRate | Input::YawRate => true,
        Input::Control(name) => mesh.surfaces.iter().any(|surface| {
            surface
                .controls
                .iter()
                .any(|control| &control.name == name && control.duplicate_sign != 1.0)
        }),
        _ => false,
    }
}

/// [`linearize_aerodynamics`] from a selective analysis, in `mode`, with
/// respect to the given inputs: one block per name, one column per scalar the
/// input holds.
///
/// In half-wing mode the blocks of antisymmetric inputs are zero. That is
/// exact for the symmetric quantities (`CL`, `CD`, `Cm`, `Fx`, `Fz`, `My`),
/// the only ones a half-wing trim balances; the lateral rows are not
/// available there.
pub(crate) fn linearize_selective(
    analysis: &mut Analysis,
    mode: SolverMode,
    mesh: &MeshInput,
    condition: &FlightCondition,
    quantities: &[AeroQuantity],
    inputs: &[(String, Input)],
) -> Result<AeroLinearization> {
    let values = selective_values(analysis, mode, mesh, condition)?;
    let chosen = selection(quantities);
    let rows: Vec<usize> = [
        chosen.lift,
        chosen.drag,
        chosen.side,
        chosen.roll,
        chosen.pitch,
        chosen.yaw,
    ]
    .iter()
    .enumerate()
    .filter_map(|(row, selected)| selected.then_some(row))
    .collect();
    let skipped = |input: &Input| mode == SolverMode::HalfWing && antisymmetric(input, mesh);
    let mut gradients = Vec::new();
    for (_, input) in inputs {
        if !skipped(input) {
            for &row in &rows {
                gradients.push(GradientRequest {
                    output: COEFFICIENTS[row],
                    input: input.clone(),
                });
            }
        }
    }
    let request = AnalysisRequest {
        mode,
        gradients,
        ..AnalysisRequest::default()
    };
    let result = analysis.evaluate(condition, &request)?;
    let mut partials = BTreeMap::new();
    for (name, input) in inputs {
        let mut block = MatX::zeros(12, 1);
        if !skipped(input) {
            for &row in &rows {
                let gradient = result
                    .gradients
                    .iter()
                    .find(|g| g.request.output == COEFFICIENTS[row] && g.request.input == *input)
                    .expect("every requested gradient is returned");
                let entries: Vec<f64> = match &gradient.value {
                    GradientValue::Scalar(value) => vec![*value],
                    GradientValue::MeshNodes(nodes) => {
                        nodes.iter().flat_map(|node| node.iter().copied()).collect()
                    }
                    GradientValue::Values(entries) => entries.clone(),
                };
                if block.ncols() != entries.len() {
                    block = MatX::zeros(12, entries.len());
                }
                for (column, value) in entries.into_iter().enumerate() {
                    block[(row, column)] = value;
                }
            }
        }
        dimensional_rows(name, &mut block, &values, mesh, condition);
        partials.insert(name.clone(), block);
    }
    Ok(AeroLinearization { values, partials })
}

/// Fill the six dimensional-resultant rows of one input's block from its six
/// coefficient rows.
///
/// `name` is the input the block differentiates against: the resultants also
/// depend directly on `alpha` (the stability-to-mesh rotation) and on
/// `dynamic_pressure`, `reference_area` and `reference_chord` (the
/// redimensionalization). Any other input reaches them through the
/// coefficients alone.
pub(crate) fn dimensional_rows(
    name: &str,
    block: &mut MatX,
    values: &[f64; 12],
    mesh: &MeshInput,
    condition: &FlightCondition,
) {
    let (sin, cos) = condition.alpha.sin_cos();
    let s = mesh.reference.area;
    let chord = mesh.reference.chord;
    let q = condition.dynamic_pressure;
    for col in 0..block.ncols() {
        let d_alpha = f64::from(name == "alpha");
        let d_qs = match name {
            "dynamic_pressure" => s,
            "reference_area" => q,
            _ => 0.0,
        };
        let d_qsc = d_qs * chord
            + if name == "reference_chord" {
                q * s
            } else {
                0.0
            };
        block[(6, col)] = q
            * s
            * (cos * block[(1, col)]
                - sin * block[(0, col)]
                - (sin * values[1] + cos * values[0]) * d_alpha)
            + d_qs * (cos * values[1] - sin * values[0]);
        block[(7, col)] = q * s * block[(2, col)] + d_qs * values[2];
        block[(8, col)] = q
            * s
            * (sin * block[(1, col)]
                + cos * block[(0, col)]
                + (cos * values[1] - sin * values[0]) * d_alpha)
            + d_qs * (sin * values[1] + cos * values[0]);
        block[(9, col)] = -q * s * chord * block[(3, col)] - d_qsc * values[3];
        block[(10, col)] = q * s * chord * block[(4, col)] + d_qsc * values[4];
        block[(11, col)] = -q * s * chord * block[(5, col)] - d_qsc * values[5];
    }
}
