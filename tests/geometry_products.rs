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

//! Mesh-direction products behind the `geometry-products` feature.
//!
//! The forward strip-load tangent is checked against its transpose, the
//! existing `StripLoadAdjoint`, on configurations that exercise every term of
//! the model, and against re-solves. The coefficient products are checked
//! against the calculator's node gradients.

#![cfg(feature = "geometry-products")]

use zephyr_vlm::ZephyrError;
use zephyr_vlm::aero::ForceCalculator;
use zephyr_vlm::core::{DEGREES_TO_RADIANS, Vec3};
use zephyr_vlm::geometry::{MeshControlSurface, MeshInput, SurfaceMesh};
use zephyr_vlm::gradients::{
    AeroGradients, AeroOutput, GradientCalculator, MeshLinearization, MeshNodeDirection,
    OutputSelection, StripLoadAdjoint, StripLoadCotangent, StripLoadTangent,
};
use zephyr_vlm::solver::{FlightCondition, VortexLatticeSolver};

/// A configuration the products are exercised on.
#[derive(Clone, Copy, Debug)]
enum Case {
    /// Swept, tapered, dihedralled wing mirrored about `y = 0`, with rates.
    Wing,
    /// The same at a compressible Mach number.
    Compressible,
    /// The wing with a tail on another component, so pairs cross components
    /// and the core radius takes its chord branch.
    WingTail,
    /// The wing with a deflected flap, whose hinge axis moves with the mesh.
    Flap,
    /// A tail one core radius from a wing trailing leg, where the
    /// geometry-dependent core radius matters at leading order.
    NearCore,
}

const CASES: [Case; 5] = [
    Case::Wing,
    Case::Compressible,
    Case::WingTail,
    Case::Flap,
    Case::NearCore,
];

/// The `core_radius_gradients` geometry on its chord branch: a mirrored wing
/// whose trailing leg at `y = 0.52` runs `0.6` and `0.5` core radii from the
/// middle panel of a tail on another component.
fn near_core() -> MeshInput {
    let (chord, width, root) = (0.6, 0.25, 0.02);
    let leg = root + 2.0 * width;
    let core = 1.0e-4 * chord;
    let mut wing = SurfaceMesh::new("Wing", 2, 4);
    for i in 0..=2 {
        for j in 0..=4 {
            let y = root + width * j as f64;
            let x = 0.05 * y + chord * i as f64 / 2.0;
            let z = -0.02 * chord * i as f64 / 2.0 * (y - leg);
            wing.set_node(i, j, Vec3::new(x, y, z)).unwrap();
        }
    }
    wing.y_duplicated = true;
    let mut tail = SurfaceMesh::new("Tail", 1, 3);
    for i in 0..=1 {
        for (j, y) in [leg - 0.4, leg - 0.15, leg + 0.15, leg + 0.4]
            .into_iter()
            .enumerate()
        {
            tail.set_node(
                i,
                j,
                Vec3::new(3.0 + 0.4 * i as f64, y + 0.6 * core, 0.5 * core),
            )
            .unwrap();
        }
    }
    tail.y_duplicated = true;
    tail.component_index = 1;
    let mut input = MeshInput::default();
    input.surfaces.push(wing);
    input.surfaces.push(tail);
    input.reference.area = 1.2;
    input.reference.chord = 0.5;
    input.reference.span = 2.0;
    input
}

fn wing() -> SurfaceMesh {
    let (nx, ny) = (3, 4);
    let mut surface = SurfaceMesh::new("Wing", nx, ny);
    for j in 0..=ny {
        let eta = j as f64 / ny as f64;
        for i in 0..=nx {
            let xi = i as f64 / nx as f64;
            let chord = 1.0 - 0.35 * eta;
            surface
                .set_node(
                    i,
                    j,
                    Vec3::new(
                        0.4 * eta + chord * xi,
                        0.1 + 2.0 * eta,
                        0.12 * eta * eta + 0.03 * xi * eta,
                    ),
                )
                .unwrap();
        }
    }
    surface.y_duplicated = true;
    surface.y_duplicate_plane = 0.0;
    surface
}

fn mesh_input(case: Case) -> MeshInput {
    if let Case::NearCore = case {
        return near_core();
    }
    let mut wing = wing();
    if let Case::Flap = case {
        wing.controls.push(MeshControlSurface::trailing_edge(
            "flap",
            1..4,
            vec![2.2; 5],
        ));
    }
    let mut input = MeshInput::default();
    input.surfaces.push(wing);
    if let Case::WingTail = case {
        let mut tail = SurfaceMesh::new("Tail", 2, 2);
        for i in 0..=2 {
            for j in 0..=2 {
                tail.set_node(
                    i,
                    j,
                    Vec3::new(
                        3.2 + 0.25 * i as f64 + 0.1 * j as f64,
                        0.05 + 0.4 * j as f64,
                        0.35 + 0.02 * j as f64,
                    ),
                )
                .unwrap();
            }
        }
        tail.y_duplicated = true;
        tail.y_duplicate_plane = 0.0;
        tail.component_index = 1;
        input.surfaces.push(tail);
    }
    input.reference.area = 3.4;
    input.reference.chord = 0.85;
    input.reference.span = 4.2;
    input.reference.moment_reference_point = Vec3::new(0.3, 0.0, 0.05);
    input
}

fn condition(case: Case) -> FlightCondition {
    FlightCondition {
        alpha: 5.0 * DEGREES_TO_RADIANS,
        beta: 2.0 * DEGREES_TO_RADIANS,
        mach: if let Case::Compressible = case {
            0.45
        } else {
            0.0
        },
        roll_rate: 0.02,
        pitch_rate: -0.03,
        yaw_rate: 0.01,
        control_deflections: if let Case::Flap = case {
            vec![("flap".into(), 0.15)]
        } else {
            Vec::new()
        },
        ..FlightCondition::default()
    }
}

fn solved(input: &MeshInput, condition: &FlightCondition) -> VortexLatticeSolver {
    let mut solver = VortexLatticeSolver::new();
    solver.set_mesh(input).unwrap();
    solver.solve(condition).unwrap();
    solver
}

/// A deterministic, structureless value for seeding directions and weights.
fn noise(seed: usize) -> f64 {
    (seed as f64 * 12.9898 + 78.233).sin() * 0.5
}

/// Node directions with no symmetry that could mask a transposed index.
fn directions(input: &MeshInput, count: usize) -> Vec<MeshNodeDirection> {
    (0..count)
        .map(|k| MeshNodeDirection {
            surfaces: input
                .surfaces
                .iter()
                .enumerate()
                .map(|(s, surface)| {
                    (0..surface.node_count())
                        .map(|n| {
                            let base = 1000 * k + 100 * s + 3 * n;
                            Vec3::new(noise(base), noise(base + 1), noise(base + 2))
                        })
                        .collect()
                })
                .collect(),
        })
        .collect()
}

fn moment_points(strip_count: usize) -> Vec<Vec3> {
    (0..strip_count)
        .map(|s| Vec3::new(0.3 + 0.05 * noise(s), noise(s + 50), 0.1 * noise(s + 90)))
        .collect()
}

fn cotangents(strip_count: usize, count: usize) -> Vec<StripLoadCotangent> {
    (0..count)
        .map(|c| StripLoadCotangent {
            force: (0..strip_count)
                .map(|s| Vec3::new(noise(7 * s + c), noise(7 * s + c + 1), noise(7 * s + c + 2)))
                .collect(),
            moment: (0..strip_count)
                .map(|s| {
                    Vec3::new(
                        noise(7 * s + c + 3),
                        noise(7 * s + c + 4),
                        noise(7 * s + c + 5),
                    )
                })
                .collect(),
        })
        .collect()
}

fn pair(cotangent: &StripLoadCotangent, tangent: &StripLoadTangent) -> f64 {
    cotangent
        .force
        .iter()
        .zip(&tangent.force)
        .chain(cotangent.moment.iter().zip(&tangent.moment))
        .map(|(a, b)| a.dot(b))
        .sum()
}

fn nodes_dot(a: &[Vec<Vec3>], b: &[Vec<Vec3>]) -> f64 {
    a.iter()
        .flatten()
        .zip(b.iter().flatten())
        .map(|(x, y)| x.dot(y))
        .sum()
}

fn assert_close(label: &str, actual: f64, expected: f64, scale: f64, tolerance: f64) {
    let error = (actual - expected).abs() / scale.max(1.0e-300);
    assert!(
        error < tolerance,
        "{label}: {actual:.15e} vs {expected:.15e} (relative {error:e})"
    );
}

/// `c . (J d) = (J^T c) . d` for every cotangent and direction: the tangent
/// and the adjoint differentiate the same function.
#[test]
fn the_strip_load_tangent_is_the_transpose_of_the_adjoint() {
    for case in CASES {
        let input = mesh_input(case);
        let condition = condition(case);
        let solver = solved(&input, &condition);
        let strips = solver.mesh().strip_count();
        let points = moment_points(strips);
        let columns = cotangents(strips, 2);
        let directions = directions(&input, 3);

        let linearization = MeshLinearization::new(&solver, &condition).unwrap();
        assert_eq!(linearization.mesh_input(), &input);
        let tangents = linearization
            .strip_load_jvp(&directions, &points, &[])
            .unwrap();
        assert_eq!(tangents.len(), directions.len());
        let adjoint = StripLoadAdjoint::new(&solver, &condition, &points).unwrap();
        let cotangent = adjoint.mesh_node_cotangents(&input, &columns).unwrap();

        for (c, column) in columns.iter().enumerate() {
            for (k, direction) in directions.iter().enumerate() {
                let forward = pair(column, &tangents[k]);
                let reverse = nodes_dot(&cotangent[c].surfaces, &direction.surfaces);
                let scale = forward.abs().max(reverse.abs());
                assert_close(
                    &format!("{case:?}, cotangent {c}, direction {k}"),
                    forward,
                    reverse,
                    scale,
                    1.0e-11,
                );
            }
        }
    }
}

/// Moving the moment points adds `-dp x F` to each strip moment, which
/// `moment_point_cotangents` must transpose.
#[test]
fn moving_moment_points_match_their_cotangents() {
    let case = Case::WingTail;
    let input = mesh_input(case);
    let condition = condition(case);
    let solver = solved(&input, &condition);
    let strips = solver.mesh().strip_count();
    let points = moment_points(strips);
    let columns = cotangents(strips, 2);
    let directions = directions(&input, 2);
    let point_directions: Vec<Vec<Vec3>> = (0..directions.len())
        .map(|k| {
            (0..strips)
                .map(|s| {
                    Vec3::new(
                        noise(300 + 9 * s + k),
                        noise(301 + 9 * s + k),
                        noise(302 + s),
                    )
                })
                .collect()
        })
        .collect();

    let linearization = MeshLinearization::new(&solver, &condition).unwrap();
    let fixed = linearization
        .strip_load_jvp(&directions, &points, &[])
        .unwrap();
    let moving = linearization
        .strip_load_jvp(&directions, &points, &point_directions)
        .unwrap();
    let adjoint = StripLoadAdjoint::new(&solver, &condition, &points).unwrap();
    let by_point = adjoint.moment_point_cotangents(&columns).unwrap();
    assert_eq!(by_point.len(), columns.len());

    for (c, column) in columns.iter().enumerate() {
        for k in 0..directions.len() {
            assert_eq!(moving[k].force, fixed[k].force);
            let forward = pair(column, &moving[k]) - pair(column, &fixed[k]);
            let reverse: f64 = by_point[c]
                .iter()
                .zip(&point_directions[k])
                .map(|(bar, dp)| bar.dot(dp))
                .sum();
            assert_close(
                &format!("cotangent {c}, direction {k}"),
                forward,
                reverse,
                forward.abs().max(reverse.abs()),
                1.0e-12,
            );
        }
    }
}

/// Strip resultants from a re-solve, rebuilt from `StripLoads` exactly as
/// `coupled_strip_adjoint` does.
fn strip_loads(
    input: &MeshInput,
    condition: &FlightCondition,
    points: &[Vec3],
) -> StripLoadTangent {
    let solver = solved(input, condition);
    let solution = solver.solution().clone();
    let results = ForceCalculator::new().compute_with_references(
        &input.reference,
        solver.mesh(),
        &solution,
        condition,
    );
    let strips = solver.mesh().strip_count();
    let mut loads = StripLoadTangent {
        force: vec![Vec3::zeros(); strips],
        moment: vec![Vec3::zeros(); strips],
    };
    for surface in &results.surface_loads {
        for strip in &surface.strip_loads {
            let force = strip.body_force * strip.area;
            let moment = Vec3::new(
                -strip.body_moment.x,
                strip.body_moment.y,
                -strip.body_moment.z,
            ) * strip.chord
                * strip.area
                + (strip.quarter_chord_position - points[strip.strip_index]).cross(&force);
            loads.force[strip.strip_index] = force;
            loads.moment[strip.strip_index] = moment;
        }
    }
    loads
}

/// Every strip's force and moment tangent against central differences of
/// re-solved meshes, independently of the adjoint.
#[test]
fn the_strip_load_tangent_matches_finite_differences() {
    for case in [Case::WingTail, Case::Flap] {
        let input = mesh_input(case);
        let condition = condition(case);
        let solver = solved(&input, &condition);
        let points = moment_points(solver.mesh().strip_count());
        let direction = directions(&input, 1).remove(0);
        let tangent = MeshLinearization::new(&solver, &condition)
            .unwrap()
            .strip_load_jvp(std::slice::from_ref(&direction), &points, &[])
            .unwrap()
            .remove(0);

        let step = 1.0e-6;
        let shifted = |sign: f64| {
            let mut mesh = input.clone();
            for (surface, nodes) in mesh.surfaces.iter_mut().zip(&direction.surfaces) {
                for (node, d) in surface.nodes.iter_mut().zip(nodes) {
                    *node += sign * step * d;
                }
            }
            strip_loads(&mesh, &condition, &points)
        };
        let (high, low) = (shifted(1.0), shifted(-1.0));
        let scale = tangent
            .force
            .iter()
            .chain(&tangent.moment)
            .map(|v| v.abs().max())
            .fold(0.0, f64::max);
        for s in 0..points.len() {
            for (label, exact, plus, minus) in [
                ("force", tangent.force[s], high.force[s], low.force[s]),
                ("moment", tangent.moment[s], high.moment[s], low.moment[s]),
            ] {
                let difference = (plus - minus) / (2.0 * step);
                for d in 0..3 {
                    assert_close(
                        &format!("{case:?} strip {s} {label}[{d}]"),
                        exact[d],
                        difference[d],
                        scale,
                        1.0e-6,
                    );
                }
            }
        }
    }
}

/// `vjp` of unit seeds reproduces the calculator's node gradients, a weighted
/// seed is their combination, and `jvp` is their inner product with a
/// direction.
#[test]
fn coefficient_products_are_the_node_gradients() {
    for case in [Case::WingTail, Case::Flap] {
        let input = mesh_input(case);
        let condition = condition(case);
        let solver = solved(&input, &condition);
        let mut calculator = GradientCalculator::new();
        calculator.set_mesh(&input).unwrap();
        let reference = calculator.compute_mesh_node_gradients(&condition).unwrap();
        let outputs = [
            AeroOutput::Lift,
            AeroOutput::Drag,
            AeroOutput::Side,
            AeroOutput::Roll,
            AeroOutput::Pitch,
            AeroOutput::Yaw,
            AeroOutput::InducedDrag,
        ];
        let gradient = |output: AeroOutput| -> Vec<Vec<Vec3>> {
            reference
                .iter()
                .map(|surface| match output {
                    AeroOutput::Lift => surface.lift.nodes.clone(),
                    AeroOutput::Drag => surface.drag.nodes.clone(),
                    AeroOutput::Side => surface.side.nodes.clone(),
                    AeroOutput::Roll => surface.roll.nodes.clone(),
                    AeroOutput::Pitch => surface.pitch.nodes.clone(),
                    AeroOutput::Yaw => surface.yaw.nodes.clone(),
                    AeroOutput::InducedDrag => surface.induced_drag.nodes.clone(),
                })
                .collect()
        };

        let linearization = MeshLinearization::new(&solver, &condition).unwrap();
        let mut weighted = AeroGradients::default();
        weighted.coefficients.lift = 0.7;
        weighted.coefficients.pitch = -1.3;
        weighted.induced_drag = 2.1;
        let mut seeds: Vec<_> = outputs
            .iter()
            .map(|&output| {
                let mut seed = AeroGradients::default();
                match output {
                    AeroOutput::Lift => seed.coefficients.lift = 1.0,
                    AeroOutput::Drag => seed.coefficients.drag = 1.0,
                    AeroOutput::Side => seed.coefficients.side = 1.0,
                    AeroOutput::Roll => seed.coefficients.roll = 1.0,
                    AeroOutput::Pitch => seed.coefficients.pitch = 1.0,
                    AeroOutput::Yaw => seed.coefficients.yaw = 1.0,
                    AeroOutput::InducedDrag => seed.induced_drag = 1.0,
                }
                seed
            })
            .collect();
        seeds.push(weighted);
        seeds.push(AeroGradients::default());
        let products = linearization.vjp(&seeds).unwrap();

        let scale = outputs
            .iter()
            .flat_map(|&o| gradient(o).into_iter().flatten())
            .map(|v| v.abs().max())
            .fold(0.0, f64::max);
        let compare = |label: &str, actual: &[Vec<Vec3>], expected: &[Vec<Vec3>]| {
            for (a, e) in actual.iter().flatten().zip(expected.iter().flatten()) {
                assert!(
                    (a - e).abs().max() <= 1.0e-12 * scale,
                    "{case:?} {label}: {a:?} vs {e:?}"
                );
            }
        };
        for (index, &output) in outputs.iter().enumerate() {
            compare(
                &format!("{output:?}"),
                &products[index].surfaces,
                &gradient(output),
            );
        }
        let combined: Vec<Vec<Vec3>> = gradient(AeroOutput::Lift)
            .iter()
            .zip(gradient(AeroOutput::Pitch))
            .zip(gradient(AeroOutput::InducedDrag))
            .map(|((l, p), d)| {
                l.iter()
                    .zip(&p)
                    .zip(&d)
                    .map(|((l, p), d)| 0.7 * l - 1.3 * p + 2.1 * d)
                    .collect()
            })
            .collect();
        compare("weighted", &products[7].surfaces, &combined);
        assert!(
            products[8]
                .surfaces
                .iter()
                .flatten()
                .all(|v| *v == Vec3::zeros())
        );

        let directions = directions(&input, 2);
        let selection = OutputSelection {
            side: false,
            ..OutputSelection::all()
        };
        let values = linearization.jvp(&directions, selection).unwrap();
        for (k, direction) in directions.iter().enumerate() {
            for &output in &outputs {
                let expected = if output == AeroOutput::Side {
                    0.0
                } else {
                    nodes_dot(&gradient(output), &direction.surfaces)
                };
                assert_close(
                    &format!("{case:?} jvp {output:?} direction {k}"),
                    values[k].get(output),
                    expected,
                    expected.abs().max(1.0e-12),
                    1.0e-10,
                );
            }
        }
        assert!(linearization.jvp(&[], selection).unwrap().is_empty());
        assert!(
            linearization
                .jvp(&directions, OutputSelection::none())
                .unwrap()
                .iter()
                .all(|v| outputs.iter().all(|&o| v.get(o) == 0.0))
        );
    }
}

#[test]
fn invalid_inputs_are_rejected() {
    let case = Case::Wing;
    let input = mesh_input(case);
    let condition = condition(case);
    let solver = solved(&input, &condition);
    let strips = solver.mesh().strip_count();
    let points = moment_points(strips);
    let linearization = MeshLinearization::new(&solver, &condition).unwrap();
    let good = directions(&input, 1);

    assert!(
        linearization
            .strip_load_jvp(&[], &points, &[])
            .unwrap()
            .is_empty()
    );
    let mut short = good.clone();
    short[0].surfaces[0].pop();
    let mut infinite = good.clone();
    infinite[0].surfaces[0][0].x = f64::NAN;
    for direction in [short, infinite] {
        assert!(matches!(
            linearization.strip_load_jvp(&direction, &points, &[]),
            Err(ZephyrError::InvalidGeometry(_))
        ));
        assert!(matches!(
            linearization.jvp(&direction, OutputSelection::all()),
            Err(ZephyrError::InvalidGeometry(_))
        ));
    }
    assert!(matches!(
        linearization.strip_load_jvp(&good, &points[1..], &[]),
        Err(ZephyrError::InvalidGeometry(_))
    ));
    assert!(matches!(
        linearization.strip_load_jvp(&good, &points, &[points.clone(), points.clone()]),
        Err(ZephyrError::InvalidGeometry(_))
    ));
    let mut seed = AeroGradients::default();
    seed.coefficients.drag = f64::INFINITY;
    assert!(matches!(
        linearization.vjp(&[seed]),
        Err(ZephyrError::InvalidGeometry(_))
    ));

    let adjoint = StripLoadAdjoint::new(&solver, &condition, &points).unwrap();
    let mut column = cotangents(strips, 1).remove(0);
    column.moment.pop();
    assert!(matches!(
        adjoint.moment_point_cotangents(&[column]),
        Err(ZephyrError::InvalidGeometry(_))
    ));

    // A condition other than the one solved is a stale linearization.
    let other = FlightCondition {
        alpha: 0.2,
        ..condition.clone()
    };
    assert!(matches!(
        MeshLinearization::new(&solver, &other),
        Err(ZephyrError::InvalidSolution)
    ));
}
