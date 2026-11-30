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

//! `ProfileDrag::pullback` against central differences of the same functional,
//! for every input it differentiates: corners, inviscid force, Kulfan weights,
//! flight angles, airspeed and viscosity.

#![cfg(feature = "bora")]

use zephyr_vlm::core::Vec3;
use zephyr_vlm::solver::FlightCondition;
use zephyr_vlm::viscous::{
    AeroInput, LiftMapping, ModelSize, NeuralFoil, ProfileDrag, ProfileInput, input_index,
};

const CORNERS: [Vec3; 4] = [
    Vec3::new(0.0, 0.0, 0.0),
    Vec3::new(0.2, 1.0, 0.3),
    Vec3::new(1.0, 0.0, -0.02),
    Vec3::new(1.05, 1.0, 0.28),
];

fn base(lift_mapping: LiftMapping) -> (ProfileInput, FlightCondition) {
    let lift = if lift_mapping == LiftMapping::Linear {
        1.7
    } else {
        0.6
    };
    let input = ProfileInput {
        airfoil: AeroInput::default(),
        corners: CORNERS,
        inviscid_force: Vec3::new(-0.02, -0.15, lift),
        normal_sign: 1.0,
        speed: 35.0,
        kinematic_viscosity: 1.5e-5,
        minimum_confidence: 0.0,
        lift_mapping,
    };
    let condition = FlightCondition {
        alpha: 0.07,
        beta: 0.03,
        ..FlightCondition::default()
    };
    (input, condition)
}

fn check_mapping(lift_mapping: LiftMapping) {
    let model = NeuralFoil::new(ModelSize::Small).unwrap();
    let reference = Vec3::new(0.3, 0.4, 0.1);
    let bar_force = Vec3::new(0.7, -0.2, 0.4);
    let bar_moment = Vec3::new(-0.3, 0.8, 0.2);
    let functional = |input: &ProfileInput, condition: &FlightCondition| {
        let p = ProfileDrag::evaluate(&model, input, condition).unwrap();
        bar_force.dot(&p.force) + bar_moment.dot(&(p.point - reference).cross(&p.force))
    };
    let (input, condition) = base(lift_mapping);
    let profile = ProfileDrag::evaluate(&model, &input, &condition).unwrap();
    let pullback = profile.pullback(bar_force, bar_moment, reference);
    assert!(
        profile
            .force
            .dot(&Vec3::new(0.07_f64.cos(), 0.0, 0.07_f64.sin()))
            > 0.0
    );

    let check = |exact: f64,
                 perturb: &dyn Fn(&mut ProfileInput, &mut FlightCondition, f64),
                 step| {
        let (mut hi, mut hi_condition) = base(lift_mapping);
        let (mut lo, mut lo_condition) = base(lift_mapping);
        perturb(&mut hi, &mut hi_condition, step);
        perturb(&mut lo, &mut lo_condition, -step);
        let fd = (functional(&hi, &hi_condition) - functional(&lo, &lo_condition)) / (2.0 * step);
        assert!(
            (exact - fd).abs() < 1e-7 + 3e-5 * fd.abs(),
            "{exact} vs {fd}"
        );
    };
    for i in 0..4 {
        for d in 0..3 {
            check(
                pullback.corners[i][d],
                &|p, _, h| p.corners[i][d] += h,
                1e-6,
            );
        }
    }
    for d in 0..3 {
        check(
            pullback.inviscid_force[d],
            &|p, _, h| p.inviscid_force[d] += h,
            1e-6,
        );
    }
    for i in 0..8 {
        check(
            pullback.airfoil[input_index::UPPER_WEIGHTS + i],
            &|p, _, h| p.airfoil.kulfan.upper_weights[i] += h,
            1e-6,
        );
        check(
            pullback.airfoil[input_index::LOWER_WEIGHTS + i],
            &|p, _, h| p.airfoil.kulfan.lower_weights[i] += h,
            1e-6,
        );
    }
    assert_eq!(pullback.airfoil[input_index::ALPHA], 0.0);
    assert_eq!(pullback.airfoil[input_index::RE], 0.0);
    check(pullback.alpha, &|_, c, h| c.alpha += h, 1e-6);
    check(pullback.beta, &|_, c, h| c.beta += h, 1e-6);
    check(pullback.speed, &|p, _, h| p.speed += h, 1e-3);
    check(
        pullback.kinematic_viscosity,
        &|p, _, h| p.kinematic_viscosity += h,
        1e-10,
    );
}

#[test]
fn profile_pullback_matches_central_differences() {
    check_mapping(LiftMapping::Matched);
}

#[test]
fn linear_lift_profile_pullback_matches_central_differences() {
    check_mapping(LiftMapping::Linear);
}

#[test]
fn invalid_profile_inputs_are_errors() {
    let model = NeuralFoil::new(ModelSize::Small).unwrap();
    let (input, condition) = base(LiftMapping::Matched);
    let rejects = |change: &dyn Fn(&mut ProfileInput, &mut FlightCondition)| {
        let (mut bad, mut bad_condition) = (input.clone(), condition.clone());
        change(&mut bad, &mut bad_condition);
        assert!(ProfileDrag::evaluate(&model, &bad, &bad_condition).is_err());
    };
    rejects(&|p, _| p.speed = 0.0);
    rejects(&|p, _| p.kinematic_viscosity = f64::NAN);
    rejects(&|p, _| p.normal_sign = 0.5);
    rejects(&|p, _| p.minimum_confidence = 1.5);
    rejects(&|_, c| c.pitch_rate = 0.01);
    rejects(&|_, c| c.alpha = f64::INFINITY);
    rejects(&|p, _| p.corners[1] = p.corners[0]);
    rejects(&|p, _| p.inviscid_force.x = f64::NAN);
    // A lift far beyond the section's attached branch.
    rejects(&|p, _| p.inviscid_force.z = 50.0);
    // Linear mapping at a confidence no prediction meets.
    rejects(&|p, _| {
        p.lift_mapping = LiftMapping::Linear;
        p.minimum_confidence = 1.0;
    });
}
