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

//! Philote-MDO gRPC disciplines exposing the solver to an MDO framework.
//!
//! Enabled by the non-default `philote` feature. Three explicit disciplines
//! are provided. [`MeshDiscipline`] turns a section-based parameterization
//! into a node mesh plus reference quantities, and [`VlmDiscipline`] takes
//! that mesh and returns the six force and moment coefficients and, by
//! option, dimensional loads, induced and far-field quantities, hinge
//! moments, strip loads, panel arrays, stability derivatives, dynamic modes
//! and solved trim variables; the two chain. [`AircraftDiscipline`] instead
//! takes a whole section-based aircraft, as an AVL file describes one, with
//! each section's chord, twist and leading edge as inputs.
//!
//! Control surfaces are scalar `control_<name>` inputs with analytical
//! partials on every path, and a mesh control's hinge line and gain can be
//! inputs too. Internal trim keeps the service explicit, with analytical
//! derivatives through the converged operating condition.
//!
//! All three supply analytical partials. The node and section partials come
//! from the adjoint, so a gradient-based optimizer pays one transposed solve
//! per output rather than one primal solve per design variable.
//!
//! # Options
//!
//! Philote delivers options as JSON. Per-surface lists accept either a JSON
//! array — `"surface_nx": [8, 4]` — or the comma-separated string the v0.2.0
//! C++ used, `"surface_nx": "8,4"`. Both are accepted so a client written
//! against either implementation works unchanged.
//!
//! Options are incremental: one omitted from a request keeps its value. A
//! request is applied whole or not at all, and an unknown option name or a
//! value that is not clearly of its type is rejected.
//!
//! # Example
//!
//! ```no_run
//! use zephyr_vlm::philote::VlmDiscipline;
//! use philote_mdo::server::ExplicitServer;
//! # fn main() {
//! let server = ExplicitServer::new(VlmDiscipline::default());
//! # let _ = server;
//! # }
//! ```
//!
//! See `examples/philote_vlm_server.rs`, `examples/philote_mesh_server.rs` and
//! `examples/philote_aircraft_server.rs` for runnable servers.

use ndarray::{ArrayD, IxDyn};
use philote_mdo::{PhiloteError, Result};

mod aero_evaluation;
mod aircraft;
mod mesh;
mod trim;
mod vlm;

pub use aircraft::AircraftDiscipline;
pub use mesh::MeshDiscipline;
pub use vlm::{SurfaceOption, VlmDiscipline};

/// A configuration or option problem.
pub(crate) fn invalid(message: impl Into<String>) -> PhiloteError {
    PhiloteError::ConfigurationError(message.into())
}

/// A solver refusal, tagged with the discipline call that produced it so a
/// client can tell a bad mesh from a bad flight condition.
pub(crate) fn rejected(context: &str, message: impl Into<String>) -> PhiloteError {
    PhiloteError::validation(context, message)
}

/// A one-dimensional array of the given length.
pub(crate) fn flat(values: Vec<f64>) -> ArrayD<f64> {
    let length = values.len();
    ArrayD::from_shape_vec(IxDyn(&[length]), values).expect("length matches the shape")
}

/// A single-element array, Philote's spelling of a scalar.
pub(crate) fn scalar(value: f64) -> ArrayD<f64> {
    flat(vec![value])
}

/// Read a required input, reporting the name if it is absent.
pub(crate) fn input<'a>(inputs: &'a philote_mdo::ArrayMap, name: &str) -> Result<&'a ArrayD<f64>> {
    inputs
        .get(name)
        .ok_or_else(|| PhiloteError::VariableNotFound(name.to_string()))
}

/// Read a required scalar input.
pub(crate) fn scalar_input(inputs: &philote_mdo::ArrayMap, name: &str) -> Result<f64> {
    let array = input(inputs, name)?;
    array
        .iter()
        .next()
        .copied()
        .ok_or_else(|| PhiloteError::ShapeMismatch {
            expected: vec![1],
            actual: array.shape().to_vec(),
        })
}

/// Read an input expected to hold exactly `expected` values.
pub(crate) fn sized_input(
    inputs: &philote_mdo::ArrayMap,
    name: &str,
    expected: usize,
) -> Result<Vec<f64>> {
    let array = input(inputs, name)?;
    if array.len() != expected {
        return Err(PhiloteError::ShapeMismatch {
            expected: vec![expected],
            actual: array.shape().to_vec(),
        });
    }
    Ok(array.iter().copied().collect())
}

/// Split a per-surface option that may arrive as a JSON array or as the
/// comma-separated string the C++ discipline used.
///
/// Returning the raw tokens rather than parsed numbers lets one helper serve
/// the integer, float and boolean lists alike.
pub(crate) fn option_tokens(value: &serde_json::Value, name: &str) -> Result<Vec<String>> {
    match value {
        serde_json::Value::Array(items) => items
            .iter()
            .map(|item| match item {
                serde_json::Value::String(text) => Ok(text.trim().to_string()),
                other => Ok(other.to_string()),
            })
            .collect(),
        serde_json::Value::String(text) => Ok(text
            .split(',')
            .map(|token| token.trim().to_string())
            .filter(|token| !token.is_empty())
            .collect()),
        other => Err(invalid(format!(
            "option `{name}` must be an array or a comma-separated string, got {other}"
        ))),
    }
}

/// Parse one list token as a boolean, or `None` when it is not clearly one.
///
/// Accepts `true`/`false`, `1`/`0`, `yes`/`no` and `y`/`n`, ignoring case and
/// surrounding whitespace, so a misspelling is rejected rather than read as
/// `false`.
pub(crate) fn token_flag(token: &str) -> Option<bool> {
    match token.trim().to_ascii_lowercase().as_str() {
        "true" | "1" | "yes" | "y" => Some(true),
        "false" | "0" | "no" | "n" => Some(false),
        _ => None,
    }
}

/// Parse one list token as a non-negative whole number. Whole-valued floats
/// (`4.0`) are accepted, since a JSON transport may deliver integers that way.
pub(crate) fn token_usize(token: &str) -> Option<usize> {
    let parsed = token.trim().parse::<f64>().ok()?;
    (parsed.is_finite() && parsed >= 0.0 && parsed.fract() == 0.0).then_some(parsed as usize)
}

/// Read a scalar option as an integer.
pub(crate) fn option_usize(value: &serde_json::Value, name: &str) -> Result<usize> {
    let parsed = match value {
        serde_json::Value::Number(number) => number.as_f64(),
        serde_json::Value::String(text) => text.trim().parse::<f64>().ok(),
        _ => None,
    };
    let parsed = parsed.ok_or_else(|| invalid(format!("option `{name}` must be a number")))?;
    if !parsed.is_finite() || parsed < 0.0 || parsed.fract() != 0.0 {
        return Err(invalid(format!(
            "option `{name}` must be a non-negative whole number, got {parsed}"
        )));
    }
    Ok(parsed as usize)
}

/// Read a scalar option as a boolean, rejecting anything that is not clearly
/// one.
///
/// Accepts a JSON boolean, the numbers `0` and `1`, and the strings
/// [`token_flag`] reads, ignoring case and surrounding whitespace.
pub(crate) fn option_flag(value: &serde_json::Value, name: &str) -> Result<bool> {
    let parsed = match value {
        serde_json::Value::Bool(flag) => Some(*flag),
        serde_json::Value::Number(number) => match number.as_f64() {
            Some(0.0) => Some(false),
            Some(1.0) => Some(true),
            _ => None,
        },
        serde_json::Value::String(text) => token_flag(text),
        _ => None,
    };
    parsed.ok_or_else(|| {
        invalid(format!(
            "option `{name}` must be true or false, got {value}"
        ))
    })
}
