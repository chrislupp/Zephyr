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

//! The reverse Trefftz geometry product, `trefftz_geometry_vjp`.
//!
//! Checked two ways on a two-surface lattice, so the cross-surface core radius
//! is active: against central differences of the `ForceCalculator` far-field
//! primal along a geometry perturbation, holding circulation fixed, and for
//! exact duality with the forward `trefftz_geometry_jvp`. The core fractions
//! are chosen per case to put the core radius on its chord branch and on its
//! width branch.

use approx::assert_abs_diff_eq;
use zephyr_vlm::aero::{AerodynamicResults, ForceCalculator};
use zephyr_vlm::core::{SpacingType, Vec3, VecX};
use zephyr_vlm::geometry::{Aircraft, ReferenceQuantities, Section, Surface};
use zephyr_vlm::gradients::{TrefftzGeometryCotangent, trefftz_geometry_jvp, trefftz_geometry_vjp};
use zephyr_vlm::solver::{FlightCondition, SolutionState, VortexLattice};

const REFERENCE_AREA: f64 = 3.0;
const FD_STEP: f64 = 1.0e-6;
/// Circulation per vortex: three strips of two chordwise vortices.
const GAMMA: [f64; 6] = [0.6, 0.4, 0.7, 0.5, 0.3, 0.5];
const SEEDS: [[f64; 3]; 4] = [
    [1.0, 0.0, 0.0],
    [0.0, 1.0, 0.0],
    [0.0, 0.0, 1.0],
    [0.7, -1.3, 2.1],
];

/// Core-radius fractions `(chord, width)` that make each branch active
/// between the two surfaces: the chord term dominates in the first, the width
/// term in the second.
const CHORD_BRANCH: (f64, f64) = (0.3, 0.05);
const WIDTH_BRANCH: (f64, f64) = (0.01, 0.6);

/// An inner surface over `y` in `[0, 1]` and a dihedral outer panel, each
/// with two chordwise panels. `t` moves the outer tip and its chord, so the
/// derivative along `t` touches endpoints on both surfaces' shared station,
/// the outer strip's width, and its chord.
fn lattice(t: f64) -> VortexLattice {
    let mut inner = Surface::new("Inner");
    inner.set_chordwise_panel_count(2);
    inner.set_spanwise_panel_count(2);
    inner.set_spanwise_spacing(SpacingType::Uniform);
    inner.set_component_index(0);
    inner.add_section(Section::new(Vec3::new(0.0, 0.0, 0.0), 1.0, 0.0));
    inner.add_section(Section::new(
        Vec3::new(0.1, 1.0 - 0.2 * t, 0.05 * t),
        0.9,
        0.0,
    ));

    let mut outer = Surface::new("Outer");
    outer.set_chordwise_panel_count(2);
    outer.set_spanwise_panel_count(1);
    outer.set_spanwise_spacing(SpacingType::Uniform);
    outer.set_component_index(1);
    outer.add_section(Section::new(
        Vec3::new(0.1, 1.0 - 0.2 * t, 0.05 * t),
        0.9,
        0.0,
    ));
    outer.add_section(Section::new(
        Vec3::new(0.25, 1.6 + 0.3 * t, 0.3 + 0.2 * t),
        0.6 + 0.4 * t,
        0.0,
    ));

    let mut aircraft = Aircraft::new("Trefftz VJP Fixture");
    aircraft.add_surface(inner);
    aircraft.add_surface(outer);
    let mut mesh = VortexLattice::new();
    mesh.generate_from_aircraft(&aircraft).unwrap();
    mesh
}

fn solution() -> SolutionState {
    SolutionState {
        circulation: VecX::from_column_slice(&GAMMA),
        is_valid: true,
        ..SolutionState::default()
    }
}

fn far_field(mesh: &VortexLattice, (chord, width): (f64, f64)) -> [f64; 3] {
    let mut calculator = ForceCalculator::new();
    calculator.set_trefftz_core_radius(chord, width);
    let reference = ReferenceQuantities {
        area: REFERENCE_AREA,
        chord: 1.0,
        span: 3.2,
        moment_reference_point: Vec3::zeros(),
    };
    let results: AerodynamicResults = calculator.compute_with_references(
        &reference,
        mesh,
        &solution(),
        &FlightCondition::default(),
    );
    [
        results.far_field_lift,
        results.far_field_side,
        results.far_field_induced_drag,
    ]
}

/// Lattice-quantity direction of `d lattice / dt` at `t = 0`, by central
/// difference of the generated meshes. The quantities are affine in `t`, so
/// this is exact to rounding.
struct Direction {
    bound_left: Vec<Vec3>,
    bound_right: Vec<Vec3>,
    strip_chord: Vec<f64>,
}

fn direction() -> Direction {
    let plus = lattice(FD_STEP);
    let minus = lattice(-FD_STEP);
    let scale = 0.5 / FD_STEP;
    Direction {
        bound_left: plus
            .vortices()
            .iter()
            .zip(minus.vortices())
            .map(|(p, m)| (p.bound_vortex_left - m.bound_vortex_left) * scale)
            .collect(),
        bound_right: plus
            .vortices()
            .iter()
            .zip(minus.vortices())
            .map(|(p, m)| (p.bound_vortex_right - m.bound_vortex_right) * scale)
            .collect(),
        strip_chord: plus
            .strips()
            .iter()
            .zip(minus.strips())
            .map(|(p, m)| (p.chord_center - m.chord_center) * scale)
            .collect(),
    }
}

fn pair(cotangent: &TrefftzGeometryCotangent, direction: &Direction) -> f64 {
    let left: f64 = cotangent
        .bound_left
        .iter()
        .zip(&direction.bound_left)
        .map(|(c, d)| c.dot(d))
        .sum();
    let right: f64 = cotangent
        .bound_right
        .iter()
        .zip(&direction.bound_right)
        .map(|(c, d)| c.dot(d))
        .sum();
    let chord: f64 = cotangent
        .strip_chord
        .iter()
        .zip(&direction.strip_chord)
        .map(|(c, d)| c * d)
        .sum();
    left + right + chord
}

fn vjp(mesh: &VortexLattice, fractions: (f64, f64), seed: [f64; 3]) -> TrefftzGeometryCotangent {
    trefftz_geometry_vjp(
        mesh,
        &solution(),
        REFERENCE_AREA,
        fractions.0,
        fractions.1,
        seed,
    )
    .unwrap()
}

fn assert_matches_primal_differences(fractions: (f64, f64)) {
    let mesh = lattice(0.0);
    let direction = direction();
    let plus = far_field(&lattice(FD_STEP), fractions);
    let minus = far_field(&lattice(-FD_STEP), fractions);
    let difference: Vec<f64> = (0..3)
        .map(|k| (plus[k] - minus[k]) / (2.0 * FD_STEP))
        .collect();
    assert!(
        difference.iter().all(|d| d.abs() > 1.0e-5),
        "every output must move along the direction, got {difference:?}"
    );
    for seed in SEEDS {
        let expected: f64 = (0..3).map(|k| seed[k] * difference[k]).sum();
        let actual = pair(&vjp(&mesh, fractions, seed), &direction);
        assert_abs_diff_eq!(actual, expected, epsilon = 1.0e-8);
    }
}

#[test]
fn the_vjp_matches_primal_differences_on_the_chord_core_branch() {
    assert_matches_primal_differences(CHORD_BRANCH);
}

#[test]
fn the_vjp_matches_primal_differences_on_the_width_core_branch() {
    assert_matches_primal_differences(WIDTH_BRANCH);
}

#[test]
fn the_chord_cotangent_appears_only_on_the_chord_branch() {
    let mesh = lattice(0.0);
    let drag = [0.0, 0.0, 1.0];
    let on_chord = vjp(&mesh, CHORD_BRANCH, drag);
    let on_width = vjp(&mesh, WIDTH_BRANCH, drag);
    assert!(on_chord.strip_chord.iter().any(|c| c.abs() > 1.0e-6));
    assert!(on_width.strip_chord.iter().all(|c| *c == 0.0));
}

#[test]
fn the_vjp_is_the_transpose_of_the_jvp() {
    let mesh = lattice(0.0);
    // An arbitrary direction, not one the fixture can generate, including
    // `x` components that the Trefftz plane must ignore.
    let wave = |i: usize, k: f64| ((i as f64 + 1.0) * k).sin();
    let left: Vec<Vec3> = (0..mesh.vortex_count())
        .map(|i| Vec3::new(wave(i, 0.3), wave(i, 0.7), wave(i, 1.1)))
        .collect();
    let right: Vec<Vec3> = (0..mesh.vortex_count())
        .map(|i| Vec3::new(wave(i, 1.3), wave(i, 0.5), wave(i, 0.9)))
        .collect();
    let chord: Vec<f64> = (0..mesh.strip_count()).map(|i| wave(i, 1.7)).collect();
    let direction = Direction {
        bound_left: left.clone(),
        bound_right: right.clone(),
        strip_chord: chord.clone(),
    };
    for fractions in [CHORD_BRANCH, WIDTH_BRANCH] {
        let forward = trefftz_geometry_jvp(
            &mesh,
            &solution(),
            REFERENCE_AREA,
            fractions.0,
            fractions.1,
            &left,
            &right,
            &chord,
        )
        .unwrap();
        for seed in SEEDS {
            let expected: f64 = (0..3).map(|k| seed[k] * forward[k]).sum();
            let actual = pair(&vjp(&mesh, fractions, seed), &direction);
            assert_abs_diff_eq!(actual, expected, epsilon = 1.0e-12);
        }
    }
}

#[test]
fn only_trailing_vortices_receive_y_and_z_cotangents() {
    let mesh = lattice(0.0);
    let cotangent = vjp(&mesh, CHORD_BRANCH, SEEDS[3]);
    assert_eq!(cotangent.bound_left.len(), mesh.vortex_count());
    assert_eq!(cotangent.strip_chord.len(), mesh.strip_count());
    for strip in mesh.strips() {
        let trailing = strip.first_vortex_index + strip.num_vortices - 1;
        for index in strip.first_vortex_index..trailing {
            assert_eq!(cotangent.bound_left[index], Vec3::zeros());
            assert_eq!(cotangent.bound_right[index], Vec3::zeros());
        }
    }
    assert!(
        cotangent
            .bound_left
            .iter()
            .chain(&cotangent.bound_right)
            .all(|c| c.x == 0.0)
    );
}

#[test]
fn an_invalid_solution_gives_a_zero_cotangent() {
    let mesh = lattice(0.0);
    let invalid = SolutionState {
        is_valid: false,
        ..solution()
    };
    let cotangent =
        trefftz_geometry_vjp(&mesh, &invalid, REFERENCE_AREA, 0.3, 0.05, SEEDS[3]).unwrap();
    assert!(
        cotangent
            .bound_left
            .iter()
            .chain(&cotangent.bound_right)
            .all(|c| *c == Vec3::zeros())
    );
    assert!(cotangent.strip_chord.iter().all(|c| *c == 0.0));
}

#[test]
fn a_nonfinite_seed_is_rejected() {
    let mesh = lattice(0.0);
    for bad in [f64::NAN, f64::INFINITY] {
        let result = trefftz_geometry_vjp(
            &mesh,
            &solution(),
            REFERENCE_AREA,
            0.3,
            0.05,
            [0.0, bad, 1.0],
        );
        assert!(result.is_err());
    }
}
