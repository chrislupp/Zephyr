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

//! Gradients through the geometry-dependent vortex core radius.
//!
//! The influence builder regularizes each horseshoe with a core radius taken
//! from the source panel: `0.0001 * width` seen from its own component and
//! `max(0.0001 * chord, 0.0001 * width)` from any other. Far from a vortex line
//! the radius is invisible, so the ordinary gradient tests cannot tell whether
//! an adjoint differentiates it. Here a tail sits a core radius away from one
//! of the wing's trailing legs, where the radius sets the induced velocity at
//! leading order, and every node coordinate of both surfaces is differenced
//! against the strip-load adjoint, the coefficient adjoint (both of its paths)
//! and the selective `Analysis` gradients.

use zephyr_vlm::aero::ForceCalculator;
use zephyr_vlm::analysis::{
    Analysis, AnalysisRequest, GradientRequest, GradientValue, Input, Output, SolverMode,
};
use zephyr_vlm::core::{DEGREES_TO_RADIANS, Vec3};
use zephyr_vlm::geometry::{MeshInput, SurfaceMesh};
use zephyr_vlm::gradients::{
    GradientCalculator, OutputSelection, StripLoadAdjoint, StripLoadCotangent,
};
use zephyr_vlm::solver::{FlightCondition, VortexLatticeSolver};

/// Which core-radius branch the wing's trailing leg presents to the tail.
#[derive(Clone, Copy, Debug)]
enum Branch {
    /// Tail on the wing's component: `0.0001 * width`.
    SameComponent,
    /// Tail on another component, wing chord above its panel width:
    /// `0.0001 * chord`.
    Chord,
    /// Tail on another component, wing chord below its panel width:
    /// `0.0001 * width`.
    Width,
}

const WING_WIDTH: f64 = 0.25;

/// The wing root sits just off the symmetry plane so that differencing a root
/// node never carries it across `y = 0`, which half-wing mode rejects.
const ROOT: f64 = 0.02;

/// Spanwise station of the trailing leg the tail sits against.
const LEG: f64 = ROOT + 2.0 * WING_WIDTH;

/// A mirrored wing whose trailing leg at `y = LEG` passes a core radius from
/// the tail's middle panel, plus that tail.
///
/// The leg's radius is `0.0001 * 0.25` on the width branches and
/// `0.0001 * chord` on the chord branch; the tail's bound-force and control
/// points are offset from the leg by about that much in y and z.
fn mesh_input(branch: Branch) -> MeshInput {
    let wing_chord: f64 = match branch {
        Branch::Width => 0.2,
        Branch::SameComponent | Branch::Chord => 0.6,
    };
    let core = 1.0e-4 * wing_chord.max(WING_WIDTH);
    let mut wing = SurfaceMesh::new("Wing", 2, 4);
    for i in 0..=2 {
        for j in 0..=4 {
            let y = ROOT + WING_WIDTH * j as f64;
            // A little sweep and twist keep every derivative generic. The
            // twist vanishes at the leg's station so the leg stays at z = 0.
            let x = 0.05 * y + wing_chord * i as f64 / 2.0;
            let z = -0.02 * wing_chord * i as f64 / 2.0 * (y - LEG);
            wing.set_node(i, j, Vec3::new(x, y, z)).unwrap();
        }
    }
    wing.y_duplicated = true;
    wing.y_duplicate_plane = 0.0;

    // The middle tail panel spans the leg; its centre is offset from it by
    // 0.6 core radii in y and 0.5 in z. The leg leaves the wing's trailing edge
    // at z = 0 there and runs parallel to x.
    let mut tail = SurfaceMesh::new("Tail", 1, 3);
    let offset_y = 0.6 * core;
    let offset_z = 0.5 * core;
    for i in 0..=1 {
        for (j, y) in [LEG - 0.4, LEG - 0.15, LEG + 0.15, LEG + 0.4]
            .into_iter()
            .enumerate()
        {
            let x = 3.0 + 0.4 * i as f64;
            tail.set_node(i, j, Vec3::new(x, y + offset_y, offset_z))
                .unwrap();
        }
    }
    tail.y_duplicated = true;
    tail.y_duplicate_plane = 0.0;
    tail.component_index = match branch {
        Branch::SameComponent => 0,
        Branch::Chord | Branch::Width => 1,
    };

    let mut input = MeshInput::default();
    input.surfaces.push(wing);
    input.surfaces.push(tail);
    input.reference.area = 1.2;
    input.reference.chord = 0.5;
    input.reference.span = 2.0;
    input.reference.moment_reference_point = Vec3::new(0.2, 0.0, 0.0);
    input
}

fn condition() -> FlightCondition {
    FlightCondition {
        alpha: 4.0 * DEGREES_TO_RADIANS,
        ..FlightCondition::default()
    }
}

/// Central difference over every node coordinate of every surface.
///
/// The step is small against the tail's distance from the leg, so the
/// truncation error stays well below the core-radius terms being checked. The
/// quotient divides by the perturbation actually stored, not the nominal step,
/// which a coordinate of order one would round by parts in 1e6.
fn differences(input: &MeshInput, outputs: impl Fn(&MeshInput) -> Vec<f64>) -> Vec<Vec<Vec<Vec3>>> {
    let step = 3.0e-10;
    let count = outputs(input).len();
    let mut result = vec![Vec::new(); count];
    for (surface_index, surface) in input.surfaces.iter().enumerate() {
        for per_output in &mut result {
            per_output.push(vec![Vec3::zeros(); surface.node_count()]);
        }
        for node in 0..surface.node_count() {
            for direction in 0..3 {
                let mut plus = input.clone();
                let mut minus = input.clone();
                plus.surfaces[surface_index].nodes[node][direction] += step;
                minus.surfaces[surface_index].nodes[node][direction] -= step;
                let width = plus.surfaces[surface_index].nodes[node][direction]
                    - minus.surfaces[surface_index].nodes[node][direction];
                let high = outputs(&plus);
                let low = outputs(&minus);
                for (output, per_output) in result.iter_mut().enumerate() {
                    per_output[surface_index][node][direction] =
                        (high[output] - low[output]) / width;
                }
            }
        }
    }
    result
}

/// Every analytical entry against its difference, relative to the largest
/// entry of that output, which the leg-proximity terms dominate. Holding the
/// radius fixed misses by 1e-3 to 9e-3 of that scale on this geometry; the
/// differences themselves agree with the exact gradients to about 3e-8.
fn assert_matches(label: &str, analytical: &[Vec<Vec3>], finite: &[Vec<Vec3>]) {
    let scale = finite
        .iter()
        .flatten()
        .map(|v| v.abs().max())
        .fold(0.0f64, f64::max);
    let mut worst = (0.0f64, 0, 0, 0);
    for (surface, (exact, difference)) in analytical.iter().zip(finite).enumerate() {
        assert_eq!(exact.len(), difference.len());
        for (node, (a, f)) in exact.iter().zip(difference).enumerate() {
            for d in 0..3 {
                let error = (a[d] - f[d]).abs() / scale;
                if error > worst.0 {
                    worst = (error, surface, node, d);
                }
            }
        }
    }
    let (error, surface, node, d) = worst;
    assert!(
        error < 1.0e-6,
        "{label}: surface {surface}, node {node}, direction {d}: analytical {:e} vs \
         difference {:e} (relative to {scale:e}: {error:e})",
        analytical[surface][node][d],
        finite[surface][node][d],
    );
}

/// Strip moment points that do not move with the mesh.
fn moment_points(strip_count: usize) -> Vec<Vec3> {
    (0..strip_count)
        .map(|strip| Vec3::new(0.3, 0.1 * strip as f64 - 0.5, 0.02))
        .collect()
}

/// Two strip-load functionals with no symmetry between strips.
fn cotangents(strip_count: usize) -> Vec<StripLoadCotangent> {
    (0..2)
        .map(|column| {
            let mut cotangent = StripLoadCotangent::zeros(strip_count);
            for strip in 0..strip_count {
                let seed = (strip + 1) as f64 + 0.5 * column as f64;
                cotangent.force[strip] = Vec3::new(0.7 * seed, -0.3 * seed, 1.1 / seed);
                cotangent.moment[strip] = Vec3::new(-0.4 / seed, 0.9 * seed, 0.25 * seed);
            }
            cotangent
        })
        .collect()
}

/// The strip-load functionals at a re-solved mesh, rebuilt from `StripLoads`
/// exactly as `coupled_strip_adjoint` does.
fn strip_functionals(input: &MeshInput, columns: &[StripLoadCotangent]) -> Vec<f64> {
    let condition = condition();
    let mut solver = VortexLatticeSolver::new();
    solver.set_mesh(input).unwrap();
    let solution = solver.solve(&condition).unwrap();
    let points = moment_points(solver.mesh().strip_count());
    let results = ForceCalculator::new().compute_with_references(
        &input.reference,
        solver.mesh(),
        &solution,
        &condition,
    );
    let mut values = vec![0.0; columns.len()];
    for surface in &results.surface_loads {
        for loads in &surface.strip_loads {
            let force = loads.body_force * loads.area;
            let moment = Vec3::new(
                -loads.body_moment.x,
                loads.body_moment.y,
                -loads.body_moment.z,
            ) * loads.chord
                * loads.area
                + (loads.quarter_chord_position - points[loads.strip_index]).cross(&force);
            for (value, column) in values.iter_mut().zip(columns) {
                *value += column.force[loads.strip_index].dot(&force)
                    + column.moment[loads.strip_index].dot(&moment);
            }
        }
    }
    values
}

/// Lift and pitching moment from a re-solve: one force and one moment output,
/// both reaching the geometry through the residual and the near-field load.
fn coefficients(input: &MeshInput) -> Vec<f64> {
    let condition = condition();
    let mut solver = VortexLatticeSolver::new();
    solver.set_mesh(input).unwrap();
    let solution = solver.solve(&condition).unwrap();
    let results = ForceCalculator::new().compute_with_references(
        &input.reference,
        solver.mesh(),
        &solution,
        &condition,
    );
    vec![results.coefficients.lift, results.coefficients.pitch]
}

const BRANCHES: [Branch; 3] = [Branch::SameComponent, Branch::Chord, Branch::Width];

#[test]
fn strip_load_adjoints_differentiate_the_core_radius() {
    for branch in BRANCHES {
        let input = mesh_input(branch);
        let condition = condition();
        let mut solver = VortexLatticeSolver::new();
        solver.set_mesh(&input).unwrap();
        solver.solve(&condition).unwrap();
        let strip_count = solver.mesh().strip_count();
        let points = moment_points(strip_count);
        let columns = cotangents(strip_count);
        let adjoint = StripLoadAdjoint::new(&solver, &condition, &points).unwrap();
        let analytical = adjoint.mesh_node_cotangents(&input, &columns).unwrap();
        let finite = differences(&input, |mesh| strip_functionals(mesh, &columns));
        for (column, (exact, difference)) in analytical.iter().zip(&finite).enumerate() {
            assert_matches(
                &format!("{branch:?} strip functional {column}"),
                &exact.surfaces,
                difference,
            );
        }
    }
}

/// Both coefficient paths: with induced drag selected the calculator runs the
/// coefficient geometry adjoint, without it the strip-load adjoint.
#[test]
fn coefficient_node_gradients_differentiate_the_core_radius() {
    for branch in BRANCHES {
        let input = mesh_input(branch);
        let finite = differences(&input, coefficients);
        for induced_drag in [true, false] {
            let mut calculator = GradientCalculator::new();
            calculator.set_mesh(&input).unwrap();
            calculator.set_output_selection(OutputSelection {
                induced_drag,
                ..OutputSelection::all()
            });
            let gradients = calculator
                .compute_mesh_node_gradients(&condition())
                .unwrap();
            let lift: Vec<_> = gradients.iter().map(|s| s.lift.nodes.clone()).collect();
            let pitch: Vec<_> = gradients.iter().map(|s| s.pitch.nodes.clone()).collect();
            let label = format!("{branch:?}, induced drag {induced_drag}");
            assert_matches(&format!("{label} lift"), &lift, &finite[0]);
            assert_matches(&format!("{label} pitch"), &pitch, &finite[1]);
        }
    }
}

#[test]
fn analysis_node_gradients_differentiate_the_core_radius() {
    for branch in BRANCHES {
        let input = mesh_input(branch);
        for mode in [SolverMode::Full, SolverMode::HalfWing] {
            let value = |mesh: &MeshInput| {
                let result = Analysis::from_mesh(mesh)
                    .evaluate(
                        &condition(),
                        &AnalysisRequest {
                            mode,
                            outputs: vec![Output::Lift, Output::Pitch],
                            ..AnalysisRequest::default()
                        },
                    )
                    .unwrap();
                vec![
                    result.outputs[&Output::Lift],
                    result.outputs[&Output::Pitch],
                ]
            };
            let finite = differences(&input, value);
            for (index, output) in [Output::Lift, Output::Pitch].into_iter().enumerate() {
                let request = AnalysisRequest {
                    mode,
                    gradients: (0..input.surfaces.len())
                        .map(|surface| GradientRequest {
                            output,
                            input: Input::MeshNodes(surface),
                        })
                        .collect(),
                    ..AnalysisRequest::default()
                };
                let result = Analysis::from_mesh(&input)
                    .evaluate(&condition(), &request)
                    .unwrap();
                let analytical: Vec<_> = result
                    .gradients
                    .iter()
                    .map(|gradient| match &gradient.value {
                        GradientValue::MeshNodes(nodes) => nodes.clone(),
                        _ => panic!("expected mesh-node gradients"),
                    })
                    .collect();
                assert_matches(
                    &format!("{branch:?} {mode:?} {output:?}"),
                    &analytical,
                    &finite[index],
                );
            }
        }
    }
}
