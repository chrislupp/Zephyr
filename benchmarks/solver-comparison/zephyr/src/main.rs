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

//! Zephyr adapter for the cross-code benchmark.
//!
//! Usage: `zephyr-solver-comparison <nc> <ns_half> <function|gradient>`
//!
//! Builds the benchmark wing as a mirrored direct mesh (uniform spacing in both
//! directions), then times a complete evaluation: constructing the analysis
//! context, assembling and factoring the system, and computing the requested
//! outputs. A fresh context is built for every sample so no cache survives
//! between samples. Prints one JSON object on stdout.

use std::time::Instant;

use zephyr_vlm::analysis::{
    Analysis, AnalysisRequest, GradientRequest, GradientValue, Input, Output, SolverMode,
};
use zephyr_vlm::core::Vec3;
use zephyr_vlm::geometry::{MeshInput, ReferenceQuantities, SurfaceMesh};
use zephyr_vlm::solver::FlightCondition;

const SEMISPAN: f64 = 5.0;
const ROOT_CHORD: f64 = 1.5;
const TIP_CHORD: f64 = 0.6;
const LE_SWEEP_DEG: f64 = 25.0;

fn mesh(nc: usize, ns: usize) -> MeshInput {
    let mut wing = SurfaceMesh::new("wing", nc, ns);
    wing.y_duplicated = true;
    let tan_sweep = LE_SWEEP_DEG.to_radians().tan();
    for i in 0..=nc {
        for j in 0..=ns {
            let eta = j as f64 / ns as f64;
            let y = SEMISPAN * eta;
            let chord = ROOT_CHORD + (TIP_CHORD - ROOT_CHORD) * eta;
            let x = y * tan_sweep + chord * i as f64 / nc as f64;
            wing.set_node(i, j, Vec3::new(x, y, 0.0)).expect("in range");
        }
    }
    MeshInput {
        surfaces: vec![wing],
        reference: ReferenceQuantities {
            area: 10.5,
            chord: 1.114_285_714_285_714_3,
            span: 10.0,
            moment_reference_point: Vec3::new(0.0, 0.0, 0.0),
        },
    }
}

fn request(gradient: bool) -> AnalysisRequest {
    let mut gradients = Vec::new();
    if gradient {
        for output in [Output::Lift, Output::NearFieldInducedDrag] {
            for input in [Input::Alpha, Input::MeshNodes(0)] {
                gradients.push(GradientRequest { output, input });
            }
        }
    }
    AnalysisRequest {
        mode: SolverMode::Full,
        outputs: vec![
            Output::Lift,
            Output::NearFieldInducedDrag,
            Output::FarFieldInducedDrag,
        ],
        gradients,
        ..AnalysisRequest::default()
    }
}

fn main() -> zephyr_vlm::Result<()> {
    let args: Vec<String> = std::env::args().collect();
    let nc: usize = args[1].parse().expect("nc");
    let ns: usize = args[2].parse().expect("ns_half");
    let gradient = args[3] == "gradient";
    let input = mesh(nc, ns);
    let condition = FlightCondition {
        alpha: 5.0_f64.to_radians(),
        dynamic_pressure: 0.5 * 1.225 * 50.0 * 50.0,
        ..FlightCondition::default()
    };
    let req = request(gradient);

    let run = || {
        let mut analysis = Analysis::from_mesh(&input);
        analysis.evaluate(&condition, &req)
    };
    // One untimed warm-up, then adaptive repeats (same protocol as common.py).
    let t0 = Instant::now();
    let mut result = run()?;
    let warm = t0.elapsed().as_secs_f64();
    let mut times = Vec::new();
    let start = Instant::now();
    while times.is_empty()
        || (warm <= 20.0
            && (times.len() < 3 || (times.len() < 15 && start.elapsed().as_secs_f64() < 2.0)))
    {
        let t0 = Instant::now();
        result = run()?;
        times.push(t0.elapsed().as_secs_f64());
    }

    let mut grads = String::new();
    for g in &result.gradients {
        let (name, values): (&str, Vec<f64>) = match &g.value {
            GradientValue::Scalar(v) => ("alpha", vec![*v]),
            GradientValue::MeshNodes(v) => (
                "mesh",
                v.iter().flat_map(|p| [p.x, p.y, p.z]).collect::<Vec<_>>(),
            ),
        };
        let out = match g.request.output {
            Output::Lift => "CL",
            _ => "CDi",
        };
        let norm = values.iter().map(|v| v * v).sum::<f64>().sqrt();
        let first = values.first().copied().unwrap_or(0.0);
        grads.push_str(&format!(
            "\"d{out}/d{name}\": {{\"n\": {}, \"norm\": {norm:.12e}, \"first\": {first:.12e}}},",
            values.len()
        ));
    }
    let grads = grads.trim_end_matches(',');
    let times_json: Vec<String> = times.iter().map(|t| format!("{t:.9e}")).collect();
    println!(
        "{{\"CL\": {:.12e}, \"CDi\": {:.12e}, \"CDi_ff\": {:.12e}, \"times\": [{}], \"gradients\": {{{}}}}}",
        result.outputs[&Output::Lift],
        result.outputs[&Output::NearFieldInducedDrag],
        result.outputs[&Output::FarFieldInducedDrag],
        times_json.join(", "),
        grads
    );
    Ok(())
}
