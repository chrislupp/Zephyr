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

//! Trim on the selective analysis, in full and half-wing mode, against the
//! lattice trim and re-converged differences.
#[path = "common/mesh_trim.rs"]
mod fixture;
use std::collections::BTreeMap;
use zephyr_vlm::analysis::{Analysis, AnalysisRequest, Input, Output, SolverMode};
use zephyr_vlm::error::ZephyrError;
use zephyr_vlm::geometry::Aircraft;
use zephyr_vlm::solver::FlightCondition;
use zephyr_vlm::trim::{
    AeroQuantity, ControlMixer, MeshTrimProblem, MeshTrimSolver, SelectiveTrimSolution,
    TrimBalance, TrimVariable,
};

/// The quantities of the symmetric solution.
const SYMMETRIC: [AeroQuantity; 6] = [
    AeroQuantity::CL,
    AeroQuantity::CD,
    AeroQuantity::Cm,
    AeroQuantity::Fx,
    AeroQuantity::Fz,
    AeroQuantity::My,
];

/// The fixture's condition without its lateral part, as half-wing mode needs.
fn symmetric_condition() -> FlightCondition {
    FlightCondition {
        beta: 0.0,
        roll_rate: 0.0,
        yaw_rate: 0.0,
        ..fixture::condition()
    }
}

fn selective(
    mode: SolverMode,
    condition: &FlightCondition,
    problem: &MeshTrimProblem,
    targets: &[f64],
    external: &[f64; 6],
) -> SelectiveTrimSolution {
    MeshTrimSolver
        .solve_selective(
            Analysis::from_mesh(&fixture::mesh()),
            mode,
            condition,
            problem,
            targets,
            external,
        )
        .unwrap()
}

fn invalid_trim<T: std::fmt::Debug>(result: Result<T, ZephyrError>, fragment: &str) {
    match result {
        Err(ZephyrError::InvalidTrim(message)) => {
            assert!(message.contains(fragment), "{message}")
        }
        other => panic!("expected an invalid trim naming '{fragment}', got {other:?}"),
    }
}

#[test]
fn full_mode_matches_the_lattice_trim_and_its_partials() {
    let mesh = fixture::mesh();
    let condition = fixture::condition();
    let problem = fixture::problem();
    let external = [5.0, 0.0, -900.0, 0.0, 20.0, 0.0];
    let targets = fixture::targets(&mesh, &condition, &problem, &external);
    let reference = MeshTrimSolver
        .solve(&mesh, &condition, &problem, &targets, &external)
        .unwrap();
    let mut solution = selective(SolverMode::Full, &condition, &problem, &targets, &external);
    assert_eq!(solution.mode, SolverMode::Full);
    for (a, b) in solution.states.iter().zip(reference.states.iter()) {
        fixture::close(*a, *b);
    }
    for (a, b) in solution.values.iter().zip(&reference.values) {
        fixture::close(*a, *b);
    }
    assert!(
        solution
            .diagnostics
            .residuals
            .iter()
            .all(|r| r.abs() < 1e-6)
    );
    let expected = reference
        .compute_partials(&mesh, &AeroQuantity::ALL, true)
        .unwrap();
    let exact = solution.compute_partials(&AeroQuantity::ALL, true).unwrap();
    assert_eq!(
        exact.keys().collect::<Vec<_>>(),
        expected.keys().collect::<Vec<_>>()
    );
    for (key, block) in &expected {
        assert_eq!(block.len(), exact[key].len(), "{key:?}");
        for (a, b) in exact[key].iter().zip(block) {
            fixture::close(*a, *b);
        }
    }
}

#[test]
fn half_wing_trim_matches_the_full_trim_of_a_symmetric_case() {
    let mesh = fixture::mesh();
    let condition = symmetric_condition();
    let problem = fixture::problem();
    let external = [5.0, 0.0, -900.0, 0.0, 20.0, 0.0];
    let targets = fixture::targets(&mesh, &condition, &problem, &external);
    let reference = MeshTrimSolver
        .solve(&mesh, &condition, &problem, &targets, &external)
        .unwrap();
    let mut solution = selective(
        SolverMode::HalfWing,
        &condition,
        &problem,
        &targets,
        &external,
    );
    assert_eq!(solution.mode, SolverMode::HalfWing);
    fixture::close(solution.condition.alpha, condition.alpha);
    for (a, b) in solution.states.iter().zip(reference.states.iter()) {
        fixture::close(*a, *b);
    }
    for quantity in SYMMETRIC {
        fixture::close(
            solution.values[quantity as usize],
            reference.values[quantity as usize],
        );
    }
    let expected = reference.compute_partials(&mesh, &SYMMETRIC, true).unwrap();
    let exact = solution.compute_partials(&SYMMETRIC, true).unwrap();
    assert_eq!(
        exact.keys().collect::<Vec<_>>(),
        expected.keys().collect::<Vec<_>>()
    );
    // Every block, the lateral inputs' included: by symmetry the full trim
    // finds those zero, which is what the half system reports.
    for (key, block) in &expected {
        for (a, b) in exact[key].iter().zip(block) {
            fixture::close(*a, *b);
        }
    }
    for input in ["beta", "roll_rate", "yaw_rate"] {
        assert_eq!(exact[&("CL".into(), input.into())], vec![0.0]);
        assert_eq!(exact[&("alpha".into(), input.into())], vec![0.0]);
    }
    assert!(
        exact[&("CD".into(), "Wing".into())]
            .iter()
            .any(|v| v.abs() > 1e-6)
    );

    // The half system is the one solved: half the unknowns, and a further
    // evaluation at the trimmed condition reuses the solve.
    let request = AnalysisRequest {
        mode: SolverMode::HalfWing,
        outputs: vec![Output::Lift],
        ..AnalysisRequest::default()
    };
    let trimmed = solution.condition.clone();
    let result = solution.analysis.evaluate(&trimmed, &request).unwrap();
    assert_eq!(result.work.unknowns, 12);
    assert_eq!(result.work.factorizations, 0);
    fixture::close(result.outputs[&Output::Lift], solution.values[0]);
}

#[test]
fn half_wing_partials_match_reconverged_differences() {
    let mesh = fixture::mesh();
    let condition = symmetric_condition();
    let problem = fixture::problem();
    let external = [5.0, 0.0, -900.0, 0.0, 20.0, 0.0];
    let targets = fixture::targets(&mesh, &condition, &problem, &external);
    let mut solution = selective(
        SolverMode::HalfWing,
        &condition,
        &problem,
        &targets,
        &external,
    );
    let gain = Input::ControlGain {
        surface: 0,
        control: 0,
    };
    let exact = solution
        .compute_partials_with(&SYMMETRIC, true, &[("flap_gain".into(), gain)])
        .unwrap();
    let cases = [
        ("Wing", 17),
        ("Tail", 28),
        ("dynamic_pressure", 0),
        ("mach", 0),
        ("pitch_rate", 0),
        ("control_flap", 0),
        ("control_tab", 0),
        ("moment_ref_x", 0),
        ("moment_ref_z", 0),
        ("reference_area", 0),
        ("reference_chord", 0),
        ("trim_target_Fz", 0),
        ("trim_target_My", 0),
        ("external_Fz", 0),
        ("external_My", 0),
        ("flap_gain", 0),
    ];
    for (name, index) in cases {
        let h = if name == "dynamic_pressure"
            || name.starts_with("trim_target")
            || name.starts_with("external_")
        {
            1e-3
        } else {
            1e-5
        };
        let mut results = Vec::new();
        for delta in [h, -h] {
            let mut m = mesh.clone();
            let mut c = condition.clone();
            let mut t = targets.clone();
            let mut e = external;
            match name {
                "Wing" | "Tail" => {
                    let s = usize::from(name == "Tail");
                    m.surfaces[s].nodes[index / 3][index % 3] += delta;
                }
                "dynamic_pressure" => c.dynamic_pressure += delta,
                "mach" => c.mach += delta,
                "pitch_rate" => c.pitch_rate += delta,
                "moment_ref_x" => m.reference.moment_reference_point.x += delta,
                "moment_ref_z" => m.reference.moment_reference_point.z += delta,
                "reference_area" => m.reference.area += delta,
                "reference_chord" => m.reference.chord += delta,
                "trim_target_Fz" => t[0] += delta,
                "trim_target_My" => t[1] += delta,
                "external_Fz" => e[2] += delta,
                "external_My" => e[4] += delta,
                "flap_gain" => m.surfaces[0].controls[0].gain += delta,
                _ => {
                    c.control_deflections
                        .iter_mut()
                        .find(|(n, _)| name == format!("control_{n}"))
                        .unwrap()
                        .1 += delta
                }
            }
            results.push(
                MeshTrimSolver
                    .solve_selective(
                        Analysis::from_mesh(&m),
                        SolverMode::HalfWing,
                        &c,
                        &problem,
                        &t,
                        &e,
                    )
                    .unwrap(),
            );
        }
        for q in SYMMETRIC {
            fixture::close(
                exact[&(q.name().into(), name.into())][index],
                (results[0].values[q as usize] - results[1].values[q as usize]) / (2.0 * h),
            );
        }
        for (i, variable) in problem.variables.iter().enumerate() {
            fixture::close(
                exact[&(variable.name.clone(), name.into())][index],
                (results[0].states[i] - results[1].states[i]) / (2.0 * h),
            );
        }
    }
    assert!(exact[&("CD".into(), "flap_gain".into())][0].abs() > 1e-6);
}

#[test]
fn half_wing_trim_drives_a_control_mixer() {
    let mesh = fixture::mesh();
    let condition = symmetric_condition();
    let mut problem = fixture::problem();
    problem.variables[1].name = "control_pitch".into();
    problem.mixer = Some(ControlMixer {
        commands: vec!["control_pitch".into()],
        surfaces: vec!["elevator".into(), "tab".into()],
        matrix: vec![vec![1.0], vec![-0.4]],
        offsets: vec![0.01, 0.02],
        bounds: BTreeMap::from([("elevator".into(), [-0.3, 0.3])]),
    });
    let true_condition = problem
        .condition(
            &condition,
            &zephyr_vlm::core::VecX::from_vec(vec![0.075, 0.05]),
        )
        .unwrap();
    let targets = fixture::targets(&mesh, &true_condition, &problem, &[0.0; 6]);
    let reference = MeshTrimSolver
        .solve(&mesh, &condition, &problem, &targets, &[0.0; 6])
        .unwrap();
    let mut solution = selective(
        SolverMode::HalfWing,
        &condition,
        &problem,
        &targets,
        &[0.0; 6],
    );
    fixture::close(solution.states[1], 0.05);
    let expected = reference
        .compute_partials(&mesh, &[AeroQuantity::CD], true)
        .unwrap();
    let exact = solution
        .compute_partials(&[AeroQuantity::CD], true)
        .unwrap();
    for (key, block) in &expected {
        for (a, b) in exact[key].iter().zip(block) {
            fixture::close(*a, *b);
        }
    }
    fixture::close(
        exact[&("control_tab".into(), "trim_target_Fz".into())][0],
        -0.4 * exact[&("control_pitch".into(), "trim_target_Fz".into())][0],
    );
}

#[test]
fn half_wing_trim_refuses_what_the_half_system_cannot_hold() {
    let mesh = fixture::mesh();
    let condition = symmetric_condition();
    let problem = fixture::problem();
    let targets = fixture::targets(&mesh, &condition, &problem, &[0.0; 6]);
    let solve = |mesh: &zephyr_vlm::geometry::MeshInput,
                 condition: &FlightCondition,
                 problem: &MeshTrimProblem| {
        MeshTrimSolver.solve_selective(
            Analysis::from_mesh(mesh),
            SolverMode::HalfWing,
            condition,
            problem,
            &targets,
            &[0.0; 6],
        )
    };

    for name in ["beta", "roll_rate", "yaw_rate"] {
        let mut lateral = problem.clone();
        lateral.variables[1] = TrimVariable::new(name, 0.0);
        invalid_trim(solve(&mesh, &condition, &lateral), name);
    }

    let mut rolling = problem.clone();
    rolling.balances[1] = TrimBalance::new(AeroQuantity::Cl, 1.0);
    invalid_trim(solve(&mesh, &condition, &rolling), "cannot balance Cl");

    // An antisymmetric control, solved directly or through a mixer.
    let mut aileron = mesh.clone();
    aileron.surfaces[0].controls[0].duplicate_sign = -1.0;
    let mut direct = problem.clone();
    direct.variables[1].name = "control_flap".into();
    invalid_trim(
        solve(&aileron, &condition, &direct),
        "antisymmetric control flap",
    );
    let mut mixed = problem.clone();
    mixed.variables[1].name = "control_roll".into();
    mixed.mixer = Some(ControlMixer {
        commands: vec!["control_roll".into()],
        surfaces: vec!["flap".into()],
        matrix: vec![vec![1.0]],
        offsets: vec![0.0],
        bounds: BTreeMap::new(),
    });
    invalid_trim(
        solve(&aileron, &condition, &mixed),
        "antisymmetric control flap",
    );

    // What the analysis itself requires of a half-wing solve still applies.
    let sideslip = FlightCondition {
        beta: 0.01,
        ..condition.clone()
    };
    let error = solve(&mesh, &sideslip, &problem).unwrap_err();
    assert!(error.to_string().contains("zero sideslip"), "{error}");
    let mut single = mesh.clone();
    single.surfaces[1].y_duplicated = false;
    let error = solve(&single, &condition, &problem).unwrap_err();
    assert!(
        error.to_string().contains("duplicated about y = 0"),
        "{error}"
    );

    // The same problems are admissible in full mode.
    let mut lateral = problem.clone();
    lateral.variables[1] = TrimVariable::new("beta", 0.0);
    lateral.balances[1] = TrimBalance::new(AeroQuantity::CY, 1.0);
    assert!(
        MeshTrimSolver
            .solve_selective(
                Analysis::from_mesh(&mesh),
                SolverMode::Full,
                &fixture::condition(),
                &lateral,
                &[targets[0], 0.0],
                &[0.0; 6],
            )
            .is_ok()
    );
}

#[test]
fn selective_trim_needs_a_direct_mesh_and_keeps_the_analysis_settings() {
    let mesh = fixture::mesh();
    let condition = symmetric_condition();
    let problem = fixture::problem();
    let targets = fixture::targets(&mesh, &condition, &problem, &[0.0; 6]);
    invalid_trim(
        MeshTrimSolver.solve_selective(
            Analysis::from_aircraft(&Aircraft::new("section-based")),
            SolverMode::Full,
            &condition,
            &problem,
            &targets,
            &[0.0; 6],
        ),
        "direct mesh",
    );

    let plain = selective(SolverMode::Full, &condition, &problem, &targets, &[0.0; 6]);
    let mut analysis = Analysis::from_mesh(&mesh);
    analysis.set_mirror_reuse(true);
    analysis.set_symmetric_factorization(true);
    let mut reused = MeshTrimSolver
        .solve_selective(
            analysis,
            SolverMode::Full,
            &condition,
            &problem,
            &targets,
            &[0.0; 6],
        )
        .unwrap();
    for (a, b) in reused.states.iter().zip(plain.states.iter()) {
        fixture::close(*a, *b);
    }
    let mut plain = plain;
    let expected = plain.compute_partials(&SYMMETRIC, true).unwrap();
    let exact = reused.compute_partials(&SYMMETRIC, true).unwrap();
    for (key, block) in &expected {
        for (a, b) in exact[key].iter().zip(block) {
            fixture::close(*a, *b);
        }
    }
}
