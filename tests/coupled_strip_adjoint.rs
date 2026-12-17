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

//! Reverse-mode strip-load sensitivities to the mesh nodes.
//!
//! `StripLoadAdjoint` exists for aeroelastic coupling, where the structure needs
//! the derivative of each strip's resultant force and moment — not of an
//! aircraft-level coefficient — with respect to a mesh that moves with the
//! deformation. These difference the same functional the adjoint contracts,
//! re-solving the lattice at each perturbed mesh, so the check covers the
//! implicit circulation path as well as the explicit Kutta–Joukowski one.

use zephyr_vlm::aero::ForceCalculator;
use zephyr_vlm::core::{DEGREES_TO_RADIANS, Vec3};
use zephyr_vlm::geometry::{MeshInput, SurfaceMesh};
use zephyr_vlm::gradients::{StripLoadAdjoint, StripLoadCotangent};
use zephyr_vlm::solver::{FlightCondition, VortexLatticeSolver};

const NX: usize = 2;
const NY: usize = 3;

/// A swept, tapered, dihedralled mesh.
///
/// Deliberately not rectangular: a flat untwisted panel makes several geometry
/// terms vanish at once, so it can hide a sign error in the normal or the moment
/// arm that a general planform exposes.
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
    if duplicated {
        surface.y_duplicated = true;
        surface.y_duplicate_plane = 0.0;
    }
    let mut input = MeshInput::default();
    input.surfaces.push(surface);
    input.reference.area = 1.6;
    input.reference.chord = 0.8;
    input.reference.span = 2.0;
    input.reference.moment_reference_point = Vec3::new(0.25, 0.0, 0.0);
    input
}

fn condition() -> FlightCondition {
    FlightCondition {
        alpha: 4.0 * DEGREES_TO_RADIANS,
        beta: 2.0 * DEGREES_TO_RADIANS,
        roll_rate: 0.03,
        pitch_rate: -0.02,
        yaw_rate: 0.01,
        ..FlightCondition::default()
    }
}

/// Moment points that do not move with the mesh, matching how a coupled solver
/// supplies its beam control points.
fn moment_points(strip_count: usize) -> Vec<Vec3> {
    (0..strip_count)
        .map(|strip| {
            let fraction = (strip as f64 + 0.5) / strip_count as f64;
            Vec3::new(0.3 + 0.1 * fraction, 2.0 * fraction - 1.0, 0.05)
        })
        .collect()
}

/// Two independent functionals of the strip loads, with no symmetry that could
/// mask a transposed index.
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

/// Solves the mesh and evaluates every functional at that solution.
///
/// The resultants are rebuilt from `StripLoads` exactly as a coupled solver
/// does: the reported force and moment are area- and chord-normalized
/// coefficients about the strip quarter chord, carrying AVL's roll and yaw sign
/// flips, so they are redimensionalized, unflipped, and transported to the
/// functional's moment point.
fn functionals(input: &MeshInput, points: &[Vec3], columns: &[StripLoadCotangent]) -> Vec<f64> {
    functionals_at(input, points, columns, &condition())
}

/// The same, at a flight condition the caller chooses.
fn functionals_at(
    input: &MeshInput,
    points: &[Vec3],
    columns: &[StripLoadCotangent],
    condition: &FlightCondition,
) -> Vec<f64> {
    let mut solver = VortexLatticeSolver::new();
    solver.set_mesh(input).unwrap();
    let solution = solver.solve(condition).unwrap();
    let results = ForceCalculator::new().compute_with_references(
        &input.reference,
        solver.mesh(),
        &solution,
        condition,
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

/// Differences every node coordinate of the surface against the adjoint.
fn check(duplicated: bool) {
    let input = mesh_input(duplicated);
    let mut solver = VortexLatticeSolver::new();
    solver.set_mesh(&input).unwrap();
    solver.solve(&condition()).unwrap();

    let strip_count = solver.mesh().strip_count();
    assert_eq!(strip_count, if duplicated { 2 * NY } else { NY });
    let points = moment_points(strip_count);
    let columns = cotangents(strip_count);

    let condition = condition();
    let adjoint = StripLoadAdjoint::new(&solver, &condition, &points).unwrap();
    let cotangent = adjoint.mesh_node_cotangents(&input, &columns).unwrap();
    assert_eq!(cotangent.len(), columns.len());

    let step = 1.0e-7;
    let mut worst = 0.0f64;
    for node in 0..input.surfaces[0].node_count() {
        for direction in 0..3 {
            let mut plus = input.clone();
            let mut minus = input.clone();
            plus.surfaces[0].nodes[node][direction] += step;
            minus.surfaces[0].nodes[node][direction] -= step;
            let high = functionals(&plus, &points, &columns);
            let low = functionals(&minus, &points, &columns);

            for column in 0..columns.len() {
                let difference = (high[column] - low[column]) / (2.0 * step);
                let analytical = cotangent[column].surfaces[0][node][direction];
                let scale = 1.0 + difference.abs().max(analytical.abs());
                let error = (analytical - difference).abs() / scale;
                worst = worst.max(error);
                assert!(
                    error < 1.0e-6,
                    "column {column}, node {node}, direction {direction}: \
                     adjoint {analytical:e} vs difference {difference:e}"
                );
            }
        }
    }
    assert!(worst > 0.0, "every component was identically zero");
}

#[test]
fn mesh_node_cotangents_match_finite_differences() {
    check(false);
}

#[test]
fn mesh_node_cotangents_match_finite_differences_on_a_duplicated_surface() {
    check(true);
}

#[test]
fn a_symmetry_plane_is_rejected_rather_than_silently_ignored() {
    use zephyr_vlm::core::SymmetryType;
    use zephyr_vlm::solver::SymmetryConfig;

    let input = mesh_input(false);
    let mut solver = VortexLatticeSolver::new();
    solver.set_mesh(&input).unwrap();
    solver.set_symmetry(SymmetryConfig {
        y_symmetry: SymmetryType::Symmetric,
        ..SymmetryConfig::default()
    });
    solver.solve(&condition()).unwrap();

    let condition = condition();
    let points = moment_points(solver.mesh().strip_count());
    assert!(StripLoadAdjoint::new(&solver, &condition, &points).is_err());
}

#[test]
fn a_moment_point_count_mismatch_is_an_error() {
    let input = mesh_input(false);
    let mut solver = VortexLatticeSolver::new();
    solver.set_mesh(&input).unwrap();
    solver.solve(&condition()).unwrap();

    let condition = condition();
    assert!(StripLoadAdjoint::new(&solver, &condition, &[Vec3::zeros()]).is_err());
}

/// The flight-condition half of the same adjoint, against central differences.
///
/// The angles reach a strip's load explicitly, through the total velocity the
/// Kutta-Joukowski force is built from, and implicitly, through the
/// flow-tangency right-hand side that sets the circulation. A check on only one
/// of them would pass with the other missing, so this differences the whole
/// functional and both angles.
#[test]
fn flight_condition_cotangents_match_finite_differences() {
    let input = mesh_input(false);
    let mut solver = VortexLatticeSolver::new();
    solver.set_mesh(&input).unwrap();
    solver.solve(&condition()).unwrap();

    let strip_count = solver.mesh().strip_count();
    let points = moment_points(strip_count);
    let columns = cotangents(strip_count);

    let flight = condition();
    let adjoint = StripLoadAdjoint::new(&solver, &flight, &points).unwrap();
    let derivatives = adjoint.flight_condition_cotangents(&columns).unwrap();
    assert_eq!(derivatives.len(), columns.len());

    let step = 1e-7;
    for (name, is_alpha) in [("alpha", true), ("beta", false)] {
        let mut evaluated = Vec::with_capacity(2);
        for sign in [1.0, -1.0] {
            let mut perturbed = condition();
            if is_alpha {
                perturbed.alpha += sign * step;
            } else {
                perturbed.beta += sign * step;
            }
            evaluated.push(functionals_at(&input, &points, &columns, &perturbed));
        }

        for (column, total) in derivatives.iter().enumerate() {
            let fd = (evaluated[0][column] - evaluated[1][column]) / (2.0 * step);
            let analytical = if is_alpha {
                total.by_alpha
            } else {
                total.by_beta
            };
            let scale = 1.0_f64.max(analytical.abs()).max(fd.abs());
            assert!(
                (analytical - fd).abs() / scale < 1e-6,
                "d(functional {column})/d({name}): {analytical:e} vs {fd:e}"
            );
        }
    }
}

/// A cotangent that does not describe this lattice is an error, not a wrong
/// answer.
#[test]
fn a_flight_condition_cotangent_of_the_wrong_length_is_an_error() {
    let input = mesh_input(false);
    let mut solver = VortexLatticeSolver::new();
    solver.set_mesh(&input).unwrap();
    solver.solve(&condition()).unwrap();
    let points = moment_points(solver.mesh().strip_count());
    let flight = condition();
    let adjoint = StripLoadAdjoint::new(&solver, &flight, &points).unwrap();

    let short = vec![StripLoadCotangent::zeros(solver.mesh().strip_count() - 1)];
    assert!(adjoint.flight_condition_cotangents(&short).is_err());
    assert!(adjoint.flight_condition_cotangents(&[]).unwrap().is_empty());
}

#[test]
fn threaded_geometry_gradients_are_reproducible_and_match_resolves() {
    // An uneven block count, above the parallel threshold.
    let mut surface = SurfaceMesh::new("Wing", 2, 65);
    for i in 0..=2 {
        for j in 0..=65 {
            let eta = j as f64 / 65.0;
            surface
                .set_node(
                    i,
                    j,
                    Vec3::new(
                        0.2 * eta + (1.0 - 0.3 * eta) * i as f64 / 2.0,
                        6.0 * eta,
                        0.1 * eta,
                    ),
                )
                .unwrap();
        }
    }
    let mut input = MeshInput::default();
    input.surfaces.push(surface);
    let flight = condition();
    let points = moment_points(65);
    let columns = cotangents(65);
    let evaluate = |threads| {
        let calculate = || {
            let mut solver = VortexLatticeSolver::new();
            solver.set_mesh(&input).unwrap();
            solver.solve(&flight).unwrap();
            StripLoadAdjoint::new(&solver, &flight, &points)
                .unwrap()
                .mesh_node_cotangents(&input, &columns)
                .unwrap()
        };
        #[cfg(feature = "parallel")]
        {
            rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .unwrap()
                .install(calculate)
        }
        #[cfg(not(feature = "parallel"))]
        {
            let _ = threads;
            calculate()
        }
    };
    let serial = evaluate(1);
    #[cfg(feature = "parallel")]
    for threads in [2, 4, 8] {
        let threaded = evaluate(threads);
        for (a, b) in serial.iter().zip(&threaded) {
            assert_eq!(a.surfaces, b.surfaces);
        }
    }
    // Test-only independent directional difference through a whole re-solve.
    let directions: Vec<_> = (0..input.surfaces[0].node_count())
        .map(|i| {
            let t = i as f64;
            Vec3::new(0.02 * t.sin(), 0.03 * t.cos(), 0.01 * (0.7 * t).sin())
        })
        .collect();
    let h = 1e-5;
    let mut plus = input.clone();
    let mut minus = input.clone();
    for ((p, m), d) in plus.surfaces[0]
        .nodes
        .iter_mut()
        .zip(&mut minus.surfaces[0].nodes)
        .zip(&directions)
    {
        *p += h * d;
        *m -= h * d;
    }
    let forward = functionals_at(&plus, &points, &columns, &flight);
    let backward = functionals_at(&minus, &points, &columns, &flight);
    for ((gradient, p), m) in serial.iter().zip(forward).zip(backward) {
        let analytic: f64 = gradient.surfaces[0]
            .iter()
            .zip(&directions)
            .map(|(g, d)| g.dot(d))
            .sum();
        assert!((analytic - (p - m) / (2.0 * h)).abs() < 1e-6);
    }
}

/// A duplicated mesh carrying a symmetric flap, an antisymmetric aileron and
/// a leading-edge device that shares panels with the flap.
fn controlled_input() -> MeshInput {
    use zephyr_vlm::geometry::MeshControlSurface;
    let mut input = mesh_input(true);
    let line = |root: f64, tip: f64| -> Vec<f64> {
        (0..=NY)
            .map(|j| root + (tip - root) * j as f64 / NY as f64)
            .collect()
    };
    let mut flap = MeshControlSurface::trailing_edge("flap", 0..2, line(1.3, 1.45));
    flap.gain = 0.8;
    let mut aileron = MeshControlSurface::trailing_edge("aileron", 2..NY, line(1.6, 1.4));
    aileron.duplicate_sign = -1.0;
    let mut slat = MeshControlSurface::trailing_edge("slat", 1..3, line(0.6, 0.7));
    slat.leading_edge = true;
    slat.gain = -0.6;
    input.surfaces[0].controls = vec![flap, aileron, slat];
    input
}

fn controlled_condition() -> FlightCondition {
    FlightCondition {
        mach: 0.3,
        control_deflections: vec![
            ("aileron".into(), -0.06),
            ("flap".into(), 0.11),
            ("slat".into(), 0.04),
        ],
        ..condition()
    }
}

#[test]
fn strip_loads_are_the_resultants_the_cotangents_contract() {
    let input = controlled_input();
    let condition = controlled_condition();
    let mut solver = VortexLatticeSolver::new();
    solver.set_mesh(&input).unwrap();
    solver.solve(&condition).unwrap();
    let strip_count = solver.mesh().strip_count();
    let points = moment_points(strip_count);
    let columns = cotangents(strip_count);
    let adjoint = StripLoadAdjoint::new(&solver, &condition, &points).unwrap();
    let (forces, moments) = adjoint.strip_loads();
    assert_eq!(forces.len(), strip_count);
    let expected = functionals_at(&input, &points, &columns, &condition);
    for (column, expected) in columns.iter().zip(expected) {
        let value: f64 = (0..strip_count)
            .map(|s| column.force[s].dot(&forces[s]) + column.moment[s].dot(&moments[s]))
            .sum();
        assert!(
            (value - expected).abs() < 1e-12 * (1.0 + expected.abs()),
            "{value} != {expected}"
        );
    }
}

#[test]
fn operating_cotangents_match_finite_differences_for_every_scalar() {
    let input = controlled_input();
    let condition = controlled_condition();
    let mut solver = VortexLatticeSolver::new();
    solver.set_mesh(&input).unwrap();
    solver.solve(&condition).unwrap();
    let strip_count = solver.mesh().strip_count();
    let points = moment_points(strip_count);
    let columns = cotangents(strip_count);
    let adjoint = StripLoadAdjoint::new(&solver, &condition, &points).unwrap();
    let analytic = adjoint.operating_cotangents(&columns).unwrap();
    assert!(adjoint.operating_cotangents(&[]).unwrap().is_empty());

    // The same batched solve must reproduce the two narrower entry points.
    let flight = adjoint.flight_condition_cotangents(&columns).unwrap();
    let controls = adjoint.control_cotangents(&columns).unwrap();
    for ((all, flight), controls) in analytic.iter().zip(&flight).zip(&controls) {
        assert_eq!(all.by_alpha, flight.by_alpha);
        assert_eq!(all.by_beta, flight.by_beta);
        assert_eq!(&all.by_controls, controls);
    }

    let step = 1e-6;
    let difference = |change: &dyn Fn(&mut MeshInput, &mut FlightCondition, f64)| -> Vec<f64> {
        let evaluate = |sign: f64| {
            let (mut input, mut condition) = (input.clone(), condition.clone());
            change(&mut input, &mut condition, sign * step);
            functionals_at(&input, &points, &columns, &condition)
        };
        evaluate(1.0)
            .iter()
            .zip(evaluate(-1.0))
            .map(|(plus, minus)| (plus - minus) / (2.0 * step))
            .collect()
    };
    let check = |name: &str, analytic: Vec<f64>, numeric: Vec<f64>| {
        for (a, n) in analytic.iter().zip(&numeric) {
            assert!(
                (a - n).abs() < 2e-7 + 2e-6 * n.abs(),
                "{name}: analytic {a}, finite difference {n}"
            );
        }
    };
    let pick = |f: &dyn Fn(&zephyr_vlm::gradients::StripLoadOperatingDerivatives) -> f64| {
        analytic.iter().map(f).collect::<Vec<_>>()
    };
    check(
        "mach",
        pick(&|d| d.by_mach),
        difference(&|_, c, h| c.mach += h),
    );
    check(
        "roll rate",
        pick(&|d| d.by_roll_rate),
        difference(&|_, c, h| c.roll_rate += h),
    );
    check(
        "pitch rate",
        pick(&|d| d.by_pitch_rate),
        difference(&|_, c, h| c.pitch_rate += h),
    );
    check(
        "yaw rate",
        pick(&|d| d.by_yaw_rate),
        difference(&|_, c, h| c.yaw_rate += h),
    );
    for axis in 0..3 {
        check(
            "reference point",
            pick(&|d| d.by_reference_point[axis]),
            difference(&|m, _, h| m.reference.moment_reference_point[axis] += h),
        );
    }
    for (slot, name) in ["aileron", "flap", "slat"].into_iter().enumerate() {
        assert_eq!(analytic[0].by_controls[slot].0, name);
        check(
            name,
            pick(&|d| d.by_controls[slot].1),
            difference(&|_, c, h| {
                c.control_deflections
                    .iter_mut()
                    .find(|(n, _)| n == name)
                    .unwrap()
                    .1 += h;
            }),
        );
    }
}

#[test]
fn mesh_control_cotangents_match_finite_differences_in_gain_and_hinge() {
    let input = controlled_input();
    let condition = controlled_condition();
    let mut solver = VortexLatticeSolver::new();
    solver.set_mesh(&input).unwrap();
    solver.solve(&condition).unwrap();
    let strip_count = solver.mesh().strip_count();
    let points = moment_points(strip_count);
    let columns = cotangents(strip_count);
    let adjoint = StripLoadAdjoint::new(&solver, &condition, &points).unwrap();
    let analytic = adjoint.mesh_control_cotangents(&input, &columns).unwrap();
    assert!(
        adjoint
            .mesh_control_cotangents(&input, &[])
            .unwrap()
            .is_empty()
    );
    assert!(
        adjoint
            .mesh_control_cotangents(&mesh_input(true), &columns)
            .is_err()
    );
    let step = 1e-6;
    let difference = |change: &dyn Fn(&mut MeshInput, f64)| -> Vec<f64> {
        let evaluate = |sign: f64| {
            let mut input = input.clone();
            change(&mut input, sign * step);
            functionals_at(&input, &points, &columns, &condition)
        };
        evaluate(1.0)
            .iter()
            .zip(evaluate(-1.0))
            .map(|(plus, minus)| (plus - minus) / (2.0 * step))
            .collect()
    };
    for control in [0, 1, 2] {
        let by_gain = difference(&|m, h| m.surfaces[0].controls[control].gain += h);
        for (column, numeric) in by_gain.iter().enumerate() {
            let entry = &analytic[column][control];
            assert_eq!((entry.surface, entry.control), (0, control));
            assert!(
                (entry.by_gain - numeric).abs() < 2e-7 + 2e-6 * numeric.abs(),
                "gain {control}: analytic {}, finite difference {numeric}",
                entry.by_gain
            );
        }
        for station in 0..=NY {
            let by_hinge = difference(&|m, h| m.surfaces[0].controls[control].hinge[station] += h);
            for (column, numeric) in by_hinge.iter().enumerate() {
                let value = analytic[column][control].by_hinge[station];
                assert!(
                    (value - numeric).abs() < 2e-7 + 2e-6 * numeric.abs(),
                    "hinge {control}[{station}]: analytic {value}, finite difference {numeric}"
                );
            }
        }
    }

    // A control with no gain rotates nothing and reports zeros.
    let mut idle = input.clone();
    idle.surfaces[0].controls[2].gain = 0.0;
    let mut solver = VortexLatticeSolver::new();
    solver.set_mesh(&idle).unwrap();
    solver.solve(&condition).unwrap();
    let adjoint = StripLoadAdjoint::new(&solver, &condition, &points).unwrap();
    let result = adjoint.mesh_control_cotangents(&idle, &columns).unwrap();
    assert_eq!(result[0][2].by_gain, 0.0);
    assert!(result[0][2].by_hinge.iter().all(|value| *value == 0.0));
}
