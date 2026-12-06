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

//! Strip-load adjoints with Bora profile drag attached.
//!
//! The functional is the strip loads plus each strip's lift-matched profile
//! drag, rebuilt from scratch at every perturbed mesh or flight condition: the
//! lattice is re-solved, the inviscid strip forces re-read and every profile
//! re-matched. Central differences of that total therefore check the profile
//! pullbacks and the extra seed they put on the inviscid circulation path,
//! under both lift mappings.

#![cfg(feature = "bora")]

use zephyr_vlm::aero::ForceCalculator;
use zephyr_vlm::core::{DEGREES_TO_RADIANS, Vec3};
use zephyr_vlm::geometry::{MeshControlSurface, MeshInput, SurfaceMesh};
use zephyr_vlm::gradients::{StripLoadAdjoint, StripLoadCotangent};
use zephyr_vlm::solver::{FlightCondition, VortexLatticeSolver};
use zephyr_vlm::viscous::{
    AeroInput, LiftMapping, ModelSize, NeuralFoil, ProfileDrag, ProfileInput, strip_corners,
};

const NX: usize = 2;
const NY: usize = 3;
const SPEED: f64 = 35.0;
const VISCOSITY: f64 = 1.5e-5;

/// A swept, tapered, dihedralled wing with an outboard trailing-edge flap.
fn mesh_input(duplicated: bool) -> MeshInput {
    let mut surface = SurfaceMesh::new("Wing", NX, NY);
    for j in 0..=NY {
        let fraction = j as f64 / NY as f64;
        let y = 2.0 * fraction;
        let leading_edge = 0.35 * y;
        let chord = 1.0 - 0.4 * fraction;
        let z = 0.15 * y;
        for i in 0..=NX {
            let x = leading_edge + chord * i as f64 / NX as f64;
            surface.set_node(i, j, Vec3::new(x, y, z)).unwrap();
        }
    }
    surface.controls.push(MeshControlSurface::trailing_edge(
        "flap",
        1..NY,
        vec![0.7; NY + 1],
    ));
    surface.y_duplicated = duplicated;
    let mut input = MeshInput::default();
    input.surfaces.push(surface);
    input.reference.area = 1.6;
    input.reference.chord = 0.8;
    input.reference.span = 2.0;
    input
}

fn condition() -> FlightCondition {
    FlightCondition {
        alpha: 4.0 * DEGREES_TO_RADIANS,
        beta: 2.0 * DEGREES_TO_RADIANS,
        control_deflections: vec![("flap".into(), 0.05)],
        ..FlightCondition::default()
    }
}

fn moment_points(strip_count: usize) -> Vec<Vec3> {
    (0..strip_count)
        .map(|strip| {
            let fraction = (strip as f64 + 0.5) / strip_count as f64;
            Vec3::new(0.3 + 0.1 * fraction, 2.0 * fraction - 1.0, 0.05)
        })
        .collect()
}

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

fn profile_input(
    corners: [Vec3; 4],
    inviscid_force: Vec3,
    speed: f64,
    lift_mapping: LiftMapping,
) -> ProfileInput {
    ProfileInput {
        airfoil: AeroInput::default(),
        corners,
        inviscid_force,
        normal_sign: 1.0,
        speed,
        kinematic_viscosity: VISCOSITY,
        minimum_confidence: 0.0,
        lift_mapping,
    }
}

/// Everything one evaluation produces.
struct Evaluation {
    solver: VortexLatticeSolver,
    profiles: Vec<Option<ProfileDrag>>,
    values: Vec<f64>,
}

/// [`evaluate_with`] under the default, matched lift mapping.
fn evaluate(
    model: &NeuralFoil,
    input: &MeshInput,
    condition: &FlightCondition,
    points: &[Vec3],
    columns: &[StripLoadCotangent],
    speed: f64,
) -> Evaluation {
    evaluate_with(
        model,
        input,
        condition,
        points,
        columns,
        speed,
        LiftMapping::Matched,
    )
}

/// Solves, matches a profile on every strip, and evaluates every functional.
fn evaluate_with(
    model: &NeuralFoil,
    input: &MeshInput,
    condition: &FlightCondition,
    points: &[Vec3],
    columns: &[StripLoadCotangent],
    speed: f64,
    lift_mapping: LiftMapping,
) -> Evaluation {
    let mut solver = VortexLatticeSolver::new();
    solver.set_mesh(input).unwrap();
    let solution = solver.solve(condition).unwrap();
    let results = ForceCalculator::new().compute_with_references(
        &input.reference,
        solver.mesh(),
        &solution,
        condition,
    );
    let corners = strip_corners(input);
    let mut profiles = vec![None; corners.len()];
    let mut values = vec![0.0; columns.len()];
    for loads in results.surface_loads.iter().flat_map(|s| &s.strip_loads) {
        let strip = loads.strip_index;
        let force = loads.body_force * loads.area;
        let moment = Vec3::new(
            -loads.body_moment.x,
            loads.body_moment.y,
            -loads.body_moment.z,
        ) * loads.chord
            * loads.area
            + (loads.quarter_chord_position - points[strip]).cross(&force);
        let profile = ProfileDrag::evaluate(
            model,
            &profile_input(corners[strip], force, speed, lift_mapping),
            condition,
        )
        .unwrap();
        for (value, column) in values.iter_mut().zip(columns) {
            *value += column.force[strip].dot(&(force + profile.force))
                + column.moment[strip].dot(&moment)
                + column.moment[strip].dot(&(profile.point - points[strip]).cross(&profile.force));
        }
        profiles[strip] = Some(profile);
    }
    Evaluation {
        solver,
        profiles,
        values,
    }
}

fn close(analytical: f64, difference: f64, what: &str) {
    assert!(
        (analytical - difference).abs() < 2e-6 * (1.0 + difference.abs()),
        "{what}: adjoint {analytical:e} vs difference {difference:e}"
    );
}

fn check_mesh_nodes(duplicated: bool, lift_mapping: LiftMapping) {
    let model = NeuralFoil::new(ModelSize::Small).unwrap();
    let input = mesh_input(duplicated);
    let condition = condition();
    let strips = if duplicated { 2 * NY } else { NY };
    let points = moment_points(strips);
    let columns = cotangents(strips);
    let run = |input: &MeshInput| {
        evaluate_with(
            &model,
            input,
            &condition,
            &points,
            &columns,
            SPEED,
            lift_mapping,
        )
    };
    let base = run(&input);
    // Both halves of a duplicated wing lift upward with `normal_sign = +1`.
    assert!(base.profiles.iter().flatten().all(|p| p.cl > 0.0));
    let adjoint = StripLoadAdjoint::new(&base.solver, &condition, &points)
        .unwrap()
        .with_profiles(base.profiles.clone())
        .unwrap();
    let nodes = adjoint.mesh_node_cotangents(&input, &columns).unwrap();
    // The root nodes of a duplicated wing sit where it meets its reflection;
    // a larger step there is truncation-limited, not adjoint error.
    let step = 1e-7;
    for node in 0..input.surfaces[0].node_count() {
        for d in 0..3 {
            let mut plus = input.clone();
            let mut minus = input.clone();
            plus.surfaces[0].nodes[node][d] += step;
            minus.surfaces[0].nodes[node][d] -= step;
            let high = run(&plus).values;
            let low = run(&minus).values;
            for column in 0..columns.len() {
                close(
                    nodes[column].surfaces[0][node][d],
                    (high[column] - low[column]) / (2.0 * step),
                    &format!("column {column}, node {node}, direction {d}"),
                );
            }
        }
    }
}

#[test]
fn mesh_node_cotangents_include_profile_drag() {
    check_mesh_nodes(false, LiftMapping::Matched);
}

#[test]
fn mesh_node_cotangents_include_profile_drag_on_a_duplicated_surface() {
    check_mesh_nodes(true, LiftMapping::Matched);
}

/// The linear map reads drag at the incidence where a line through Bora's lift
/// at ±1° reaches the strip lift, so the drag's lift-coefficient partial runs
/// through that line's slope rather than the local one, and the chord's
/// Reynolds number moves the line itself. Both paths reach the mesh nodes.
#[test]
fn mesh_node_cotangents_include_linear_lift_profile_drag() {
    check_mesh_nodes(false, LiftMapping::Linear);
}

#[test]
fn mesh_node_cotangents_include_linear_lift_profile_drag_on_a_duplicated_surface() {
    check_mesh_nodes(true, LiftMapping::Linear);
}

fn check_flight_condition_and_controls(lift_mapping: LiftMapping) {
    let model = NeuralFoil::new(ModelSize::Small).unwrap();
    let input = mesh_input(true);
    let condition = condition();
    let points = moment_points(2 * NY);
    let columns = cotangents(2 * NY);
    let run = |condition: &FlightCondition| {
        evaluate_with(
            &model,
            &input,
            condition,
            &points,
            &columns,
            SPEED,
            lift_mapping,
        )
    };
    let base = run(&condition);
    let adjoint = StripLoadAdjoint::new(&base.solver, &condition, &points)
        .unwrap()
        .with_profiles(base.profiles.clone())
        .unwrap();
    let angles = adjoint.flight_condition_cotangents(&columns).unwrap();
    let controls = adjoint.control_cotangents(&columns).unwrap();
    let step = 1e-6;
    let difference = |perturb: &dyn Fn(&mut FlightCondition, f64)| {
        let mut plus = condition.clone();
        let mut minus = condition.clone();
        perturb(&mut plus, step);
        perturb(&mut minus, -step);
        let high = run(&plus).values;
        let low = run(&minus).values;
        (0..columns.len())
            .map(|c| (high[c] - low[c]) / (2.0 * step))
            .collect::<Vec<_>>()
    };
    let by_alpha = difference(&|c, h| c.alpha += h);
    let by_beta = difference(&|c, h| c.beta += h);
    let by_flap = difference(&|c, h| c.control_deflections[0].1 += h);
    for column in 0..columns.len() {
        close(angles[column].by_alpha, by_alpha[column], "alpha");
        close(angles[column].by_beta, by_beta[column], "beta");
        assert_eq!(controls[column][0].0, "flap");
        close(controls[column][0].1, by_flap[column], "flap");
    }
}

#[test]
fn flight_condition_and_control_cotangents_include_profile_drag() {
    check_flight_condition_and_controls(LiftMapping::Matched);
}

#[test]
fn flight_condition_and_control_cotangents_include_linear_lift_profile_drag() {
    check_flight_condition_and_controls(LiftMapping::Linear);
}

#[test]
fn profile_cotangents_expose_airspeed() {
    let model = NeuralFoil::new(ModelSize::Small).unwrap();
    let input = mesh_input(false);
    let condition = condition();
    let points = moment_points(NY);
    let columns = cotangents(NY);
    let base = evaluate(&model, &input, &condition, &points, &columns, SPEED);
    let plain = StripLoadAdjoint::new(&base.solver, &condition, &points).unwrap();
    assert!(
        plain
            .profile_cotangents(&columns)
            .unwrap()
            .iter()
            .all(Vec::is_empty)
    );
    let adjoint = plain.with_profiles(base.profiles.clone()).unwrap();
    let pullbacks = adjoint.profile_cotangents(&columns).unwrap();
    let step = 1e-3;
    let high = evaluate(&model, &input, &condition, &points, &columns, SPEED + step).values;
    let low = evaluate(&model, &input, &condition, &points, &columns, SPEED - step).values;
    for (column, row) in pullbacks.iter().enumerate() {
        let speed: f64 = row.iter().flatten().map(|p| p.speed).sum();
        close(speed, (high[column] - low[column]) / (2.0 * step), "speed");
    }
    assert!(
        adjoint
            .profile_cotangents(&[StripLoadCotangent::zeros(1)])
            .is_err()
    );
}

#[cfg(feature = "geometry-products")]
#[test]
fn moment_point_cotangents_include_profile_drag() {
    let model = NeuralFoil::new(ModelSize::Small).unwrap();
    let input = mesh_input(false);
    let condition = condition();
    let points = moment_points(NY);
    let columns = cotangents(NY);
    let base = evaluate(&model, &input, &condition, &points, &columns, SPEED);
    let adjoint = StripLoadAdjoint::new(&base.solver, &condition, &points)
        .unwrap()
        .with_profiles(base.profiles.clone())
        .unwrap();
    let cotangents = adjoint.moment_point_cotangents(&columns).unwrap();
    let step = 1e-6;
    for strip in 0..NY {
        for d in 0..3 {
            let mut plus = points.clone();
            let mut minus = points.clone();
            plus[strip][d] += step;
            minus[strip][d] -= step;
            let high = evaluate(&model, &input, &condition, &plus, &columns, SPEED).values;
            let low = evaluate(&model, &input, &condition, &minus, &columns, SPEED).values;
            for column in 0..columns.len() {
                close(
                    cotangents[column][strip][d],
                    (high[column] - low[column]) / (2.0 * step),
                    "moment point",
                );
            }
        }
    }
}

#[test]
fn with_profiles_rejects_what_it_cannot_differentiate() {
    let model = NeuralFoil::new(ModelSize::Small).unwrap();
    let input = mesh_input(false);
    let condition = condition();
    let points = moment_points(NY);
    let columns = cotangents(NY);
    let base = evaluate(&model, &input, &condition, &points, &columns, SPEED);
    let adjoint = || StripLoadAdjoint::new(&base.solver, &condition, &points).unwrap();

    // Wrong count.
    assert!(adjoint().with_profiles(vec![None; NY + 1]).is_err());

    // Corners that are not this lattice's strips.
    let mut moved = input.clone();
    moved.surfaces[0].nodes[0].x += 0.1;
    let elsewhere = ProfileDrag::evaluate(
        &model,
        &profile_input(
            strip_corners(&moved)[0],
            Vec3::new(0.0, 0.0, 0.3),
            SPEED,
            LiftMapping::Matched,
        ),
        &condition,
    )
    .unwrap();
    let mut profiles = base.profiles.clone();
    profiles[0] = Some(elsewhere);
    assert!(adjoint().with_profiles(profiles).is_err());

    // Angular rates.
    let rolling = FlightCondition {
        roll_rate: 0.01,
        ..condition.clone()
    };
    let mut solver = VortexLatticeSolver::new();
    solver.set_mesh(&input).unwrap();
    solver.solve(&rolling).unwrap();
    let rolling_adjoint = StripLoadAdjoint::new(&solver, &rolling, &points).unwrap();
    assert!(rolling_adjoint.with_profiles(base.profiles).is_err());

    // A `None` strip carries no profile drag and matches the plain adjoint.
    let plain = adjoint().mesh_node_cotangents(&input, &columns).unwrap();
    let none = adjoint()
        .with_profiles(vec![None; NY])
        .unwrap()
        .mesh_node_cotangents(&input, &columns)
        .unwrap();
    assert_eq!(plain[0].surfaces, none[0].surfaces);
}
