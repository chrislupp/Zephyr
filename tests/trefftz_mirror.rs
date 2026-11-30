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

//! Far-field induced drag of mirrored (`y_duplicated`) surfaces.
//!
//! The Trefftz plane regularizes the pair interaction between strips of
//! *different components* with a vortex core, as AVL's `TPFORC` does. A
//! surface and its mirror image are one component: the influence builder
//! already treats them so, and AVL's `YDUPLICATE` images inherit their parent's
//! `LNCOMP`. The Trefftz plane once keyed the core on the surface index
//! instead, so the mirrored half was regularized against its own original.
//! Near the root the core (at least 1% of the chord) then grows relative to
//! the strip width as the lattice is refined, and the far-field drag drifted
//! up with spanwise refinement: 0.00629 against AVL's 0.00572 on 16 x 128.
//!
//! The reference value is OptVL 2.1.1 (`CDff`) on the same wing, described by
//! the `.avl` file in `benchmarks/solver-comparison/avl_input.py` at 8 x 32.

use zephyr_vlm::aero::ForceCalculator;
use zephyr_vlm::analysis::{
    Analysis, AnalysisRequest, GradientRequest, GradientValue, Input, Output, SolverMode,
};
use zephyr_vlm::core::Vec3;
use zephyr_vlm::geometry::{MeshInput, ReferenceQuantities, SurfaceMesh};
use zephyr_vlm::solver::{FlightCondition, VortexLatticeSolver};

const SEMISPAN: f64 = 5.0;
const ROOT_CHORD: f64 = 1.5;
const TIP_CHORD: f64 = 0.6;

/// OptVL 2.1.1 `CDff` for the 8 x 32 benchmark wing at 5 degrees.
const OPTVL_CDFF_8X32: f64 = 0.005_701_943_383_958_359;

fn node(y: f64, fraction: f64) -> Vec3 {
    let eta = y.abs() / SEMISPAN;
    let chord = ROOT_CHORD + (TIP_CHORD - ROOT_CHORD) * eta;
    let x = y.abs() * 25.0_f64.to_radians().tan() + chord * fraction;
    Vec3::new(x, y, 0.0)
}

fn reference() -> ReferenceQuantities {
    ReferenceQuantities {
        area: 10.5,
        chord: 1.114_285_714_285_714_3,
        span: 10.0,
        moment_reference_point: Vec3::zeros(),
    }
}

/// The starboard half, mirrored by the solver.
fn mirrored(nc: usize, ns: usize) -> MeshInput {
    let mut wing = SurfaceMesh::new("wing", nc, ns);
    wing.y_duplicated = true;
    for i in 0..=nc {
        for j in 0..=ns {
            let y = SEMISPAN * j as f64 / ns as f64;
            wing.set_node(i, j, node(y, i as f64 / nc as f64)).unwrap();
        }
    }
    MeshInput {
        surfaces: vec![wing],
        reference: reference(),
    }
}

/// The same lattice as one explicit full-span surface.
fn explicit(nc: usize, ns: usize) -> MeshInput {
    let mut wing = SurfaceMesh::new("wing", nc, 2 * ns);
    for i in 0..=nc {
        for j in 0..=2 * ns {
            let y = -SEMISPAN + SEMISPAN * j as f64 / ns as f64;
            wing.set_node(i, j, node(y, i as f64 / nc as f64)).unwrap();
        }
    }
    MeshInput {
        surfaces: vec![wing],
        reference: reference(),
    }
}

fn condition() -> FlightCondition {
    FlightCondition {
        alpha: 5.0_f64.to_radians(),
        ..FlightCondition::default()
    }
}

fn analysis_drag(input: &MeshInput, mode: SolverMode) -> f64 {
    let request = AnalysisRequest {
        mode,
        outputs: vec![Output::FarFieldInducedDrag],
        ..AnalysisRequest::default()
    };
    Analysis::from_mesh(input)
        .evaluate(&condition(), &request)
        .unwrap()
        .outputs[&Output::FarFieldInducedDrag]
}

fn force_calculator_drag(input: &MeshInput) -> f64 {
    let mut solver = VortexLatticeSolver::new();
    solver.set_mesh(input).unwrap();
    solver.rebuild_aic().unwrap();
    let solution = solver.solve(&condition()).unwrap();
    ForceCalculator::new()
        .compute_with_references(&input.reference, solver.mesh(), &solution, &condition())
        .far_field_induced_drag
}

fn assert_relative(label: &str, actual: f64, expected: f64, tolerance: f64) {
    let error = (actual - expected).abs() / expected.abs();
    assert!(
        error < tolerance,
        "{label}: {actual:.12e} against {expected:.12e} (relative error {error:.2e})"
    );
}

#[test]
fn a_mirrored_wing_has_the_far_field_drag_of_the_explicit_full_span() {
    // Fine spanwise spacing is where the spurious core showed: the strips
    // either side of the root are 0.04 m wide against a 0.015 m core.
    let (nc, ns) = (4, 128);
    let expected = analysis_drag(&explicit(nc, ns), SolverMode::Full);
    let input = mirrored(nc, ns);
    assert_relative(
        "Analysis, full",
        analysis_drag(&input, SolverMode::Full),
        expected,
        1e-10,
    );
    assert_relative(
        "Analysis, half wing",
        analysis_drag(&input, SolverMode::HalfWing),
        expected,
        1e-10,
    );
    assert_relative(
        "ForceCalculator",
        force_calculator_drag(&input),
        expected,
        1e-10,
    );
}

#[test]
fn the_far_field_drag_matches_optvl() {
    let input = mirrored(8, 32);
    assert_relative(
        "Analysis",
        analysis_drag(&input, SolverMode::Full),
        OPTVL_CDFF_8X32,
        1e-7,
    );
    assert_relative(
        "ForceCalculator",
        force_calculator_drag(&input),
        OPTVL_CDFF_8X32,
        1e-7,
    );
}

#[test]
fn the_mirrored_far_field_drag_gradient_matches_central_differences() {
    let input = mirrored(4, 16);
    let count = input.surfaces[0].nodes.len();
    // A deterministic direction that moves every node, root nodes in x and z
    // only so the half stays on the symmetry plane.
    let direction: Vec<Vec3> = (0..count)
        .map(|k| {
            let s = (k as f64 * 0.731).sin();
            let c = (k as f64 * 1.137).cos();
            let on_root = k % (input.surfaces[0].ny + 1) == 0;
            Vec3::new(s, if on_root { 0.0 } else { 0.5 * c }, 0.3 * s * c)
        })
        .collect();
    for mode in [SolverMode::Full, SolverMode::HalfWing] {
        let request = AnalysisRequest {
            mode,
            outputs: vec![Output::FarFieldInducedDrag],
            gradients: vec![GradientRequest {
                output: Output::FarFieldInducedDrag,
                input: Input::MeshNodes(0),
            }],
            ..AnalysisRequest::default()
        };
        let result = Analysis::from_mesh(&input)
            .evaluate(&condition(), &request)
            .unwrap();
        let GradientValue::MeshNodes(gradient) = &result.gradients[0].value else {
            panic!("expected node cotangents");
        };
        let analytical: f64 = gradient.iter().zip(&direction).map(|(g, d)| g.dot(d)).sum();
        let step = 1e-6;
        let shifted = |sign: f64| {
            let mut moved = input.clone();
            for (node, d) in moved.surfaces[0].nodes.iter_mut().zip(&direction) {
                *node += sign * step * d;
            }
            analysis_drag(&moved, mode)
        };
        let finite = (shifted(1.0) - shifted(-1.0)) / (2.0 * step);
        assert!(
            (analytical - finite).abs() <= 1e-6 * finite.abs() + 1e-9,
            "{mode:?}: analytical {analytical:.10e}, central difference {finite:.10e}"
        );
    }
}
