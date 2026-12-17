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

//! Stability derivatives and rigid-body modes as outputs.
//!
//! `stability_outputs` reports the library's stability derivatives at the
//! evaluated (with trim, the trimmed) condition, and `dynamic_modes` the
//! eigenvalues of the longitudinal and lateral small-disturbance systems
//! built from them. Both are post-processing of a converged solution and
//! declare no partials: a derivative of a derivative is a second-order
//! sensitivity this crate does not compute.

use philote_mdo::{ArrayMap, Result};

use super::VlmDiscipline;
use crate::aero::{Coefficients, StabilityDerivativeCalculator};
use crate::dynamics::{EigenmodeAnalysis, EigenmodeResults, FlightState, MassProperties};
use crate::geometry::Aircraft;
use crate::philote::aero_evaluation::SolvedState;
use crate::philote::{flat, rejected, sized_input};

/// The inputs `dynamic_modes` adds, with their units.
const MODE_INPUTS: [(&str, &str); 7] = [
    ("mass", "kg"),
    ("inertia_xx", "kg*m**2"),
    ("inertia_yy", "kg*m**2"),
    ("inertia_zz", "kg*m**2"),
    ("air_density", "kg/m**3"),
    ("gravity", "m/s**2"),
    ("pitch_attitude", "rad"),
];

/// The derivative groups of `stability_outputs` that every configuration
/// has, with their units: per radian for the angles, and dimensionless for
/// the rates, which are normalized like the discipline's rate inputs.
const GROUPS: [(&str, &str); 5] = [
    ("alpha", "1/rad"),
    ("beta", "1/rad"),
    ("roll_rate", ""),
    ("pitch_rate", ""),
    ("yaw_rate", ""),
];

fn row(coefficients: &Coefficients) -> Vec<f64> {
    vec![
        coefficients.lift,
        coefficients.drag,
        coefficients.side,
        coefficients.roll,
        coefficients.pitch,
        coefficients.yaw,
    ]
}

impl VlmDiscipline {
    /// The inputs `dynamic_modes` adds; empty when the option is off.
    pub(super) fn mode_inputs(&self) -> &'static [(&'static str, &'static str)] {
        if self.dynamic_modes {
            &MODE_INPUTS
        } else {
            &[]
        }
    }

    /// The `stability_outputs` and `dynamic_modes` output names with their
    /// lengths and units.
    pub(super) fn stability_fields(&self) -> Vec<(String, usize, &'static str)> {
        let mut fields = Vec::new();
        if self.stability_outputs {
            for (name, units) in GROUPS {
                fields.push((format!("stability_{name}"), 6, units));
            }
            for control in self.control_names() {
                fields.push((format!("stability_control_{control}"), 6, "1/rad"));
            }
            fields.push(("neutral_point_x".into(), 1, "m"));
            fields.push(("static_margin".into(), 1, ""));
        }
        if self.dynamic_modes {
            for family in ["longitudinal", "lateral"] {
                for part in ["real", "imag"] {
                    fields.push((format!("{family}_eigenvalues_{part}"), 4, "1/s"));
                }
            }
        }
        fields
    }

    /// Add the stability derivatives and mode eigenvalues of a solved state
    /// to `outputs`.
    pub(super) fn insert_stability(
        &self,
        state: &SolvedState,
        inputs: &ArrayMap,
        outputs: &mut ArrayMap,
    ) -> Result<()> {
        if !self.stability_outputs && !self.dynamic_modes {
            return Ok(());
        }
        // The calculator reads only the reference quantities of an aircraft,
        // and may have to solve the unit responses the solver has not needed
        // so far, hence the copy.
        let reference = &state.mesh.reference;
        let mut aircraft = Aircraft::new("mesh");
        aircraft.set_reference_area(reference.area);
        aircraft.set_reference_chord(reference.chord);
        aircraft.set_reference_span(reference.span);
        aircraft.set_moment_reference_point(reference.moment_reference_point);
        let condition = &state.condition;
        let mut solver = state.solver().clone();
        let derivatives = StabilityDerivativeCalculator
            .compute(&aircraft, &mut solver, condition)
            .map_err(|e| rejected("stability_outputs", e.to_string()))?;

        if self.stability_outputs {
            let groups = [
                &derivatives.by_alpha,
                &derivatives.by_beta,
                &derivatives.by_roll_rate,
                &derivatives.by_pitch_rate,
                &derivatives.by_yaw_rate,
            ];
            for ((name, _), group) in GROUPS.iter().zip(groups) {
                outputs.insert(format!("stability_{name}"), flat(row(group)));
            }
            for control in self.control_names() {
                let values = derivatives
                    .control_derivatives
                    .iter()
                    .find(|known| known.name == control)
                    .map_or_else(|| vec![0.0; 6], |known| row(&known.coefficients));
                outputs.insert(format!("stability_control_{control}"), flat(values));
            }
            outputs.insert(
                "neutral_point_x".into(),
                flat(vec![derivatives.neutral_point_x]),
            );
            outputs.insert(
                "static_margin".into(),
                flat(vec![derivatives.static_margin]),
            );
        }

        if self.dynamic_modes {
            let value = |name: &str| sized_input(inputs, name, 1).map(|values| values[0]);
            let mass = MassProperties {
                mass: value("mass")?,
                center_of_gravity: reference.moment_reference_point,
                i_xx: value("inertia_xx")?,
                i_yy: value("inertia_yy")?,
                i_zz: value("inertia_zz")?,
                ..MassProperties::default()
            };
            let density = value("air_density")?;
            let flight = FlightState {
                velocity: (2.0 * condition.dynamic_pressure / density).sqrt(),
                alpha: condition.alpha,
                beta: condition.beta,
                roll_rate: condition.roll_rate,
                pitch_rate: condition.pitch_rate,
                yaw_rate: condition.yaw_rate,
                theta: value("pitch_attitude")?,
                density,
                gravity: value("gravity")?,
                ..FlightState::default()
            };
            let refused = |e: crate::error::ZephyrError| rejected("dynamic_modes", e.to_string());
            let analysis = EigenmodeAnalysis::new();
            let families = [
                (
                    "longitudinal",
                    analysis.analyze_longitudinal(&aircraft, &mass, &derivatives, &flight),
                ),
                (
                    "lateral",
                    analysis.analyze_lateral(&aircraft, &mass, &derivatives, &flight),
                ),
            ];
            for (family, result) in families {
                let (real, imaginary) = eigenvalues(&result.map_err(refused)?)
                    .ok_or_else(|| rejected("dynamic_modes", "incomplete eigenvalue set"))?;
                outputs.insert(format!("{family}_eigenvalues_real"), flat(real));
                outputs.insert(format!("{family}_eigenvalues_imag"), flat(imaginary));
            }
        }
        Ok(())
    }
}

/// Every eigenvalue of a mode analysis, as real and imaginary parts.
///
/// The analysis keeps one mode of each conjugate pair; both members are
/// written here, the one with the positive imaginary part first, so the
/// arrays always have one entry per state. The order is the analysis's: most
/// damped first. `None` if the modes do not account for every state.
fn eigenvalues(result: &EigenmodeResults) -> Option<(Vec<f64>, Vec<f64>)> {
    let (mut real, mut imaginary) = (Vec::new(), Vec::new());
    for mode in &result.modes {
        let value = mode.eigenvalue;
        real.push(value.re);
        imaginary.push(value.im);
        if mode.is_oscillatory() {
            real.push(value.re);
            imaginary.push(-value.im);
        }
    }
    (real.len() == result.state_count).then_some((real, imaginary))
}
