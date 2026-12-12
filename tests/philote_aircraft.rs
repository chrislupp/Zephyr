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

//! The section-based aircraft discipline: AVL geometry in, with each
//! section's chord, twist and leading edge as inputs, and every partial
//! checked against differences of the discipline's own `compute`.

#![cfg(feature = "philote")]

use std::collections::HashMap;

use ndarray::{ArrayD, IxDyn};
use philote_mdo::traits::{Discipline, ExplicitDiscipline};
use philote_mdo::{ArrayMap, PartialMap};
use serde_json::{Value, json};
use zephyr_vlm::analysis::{Analysis, AnalysisRequest, Output};
use zephyr_vlm::io::AvlReader;
use zephyr_vlm::philote::AircraftDiscipline;
use zephyr_vlm::solver::FlightCondition;

/// A swept, twisted wing with a flap and an aileron, and a tail with an
/// elevator, both mirrored. `symmetry` is the header's `iYsym`.
fn avl(symmetry: i32, mirrored: bool) -> String {
    let duplicate = if mirrored { "YDUPLICATE\n0.0\n" } else { "" };
    format!(
        "Section test aircraft
0.2
{symmetry} 0 0.0
6.0 1.0 6.0
0.25 0.0 0.0
SURFACE
Main wing
4 0.0 6 0.0
{duplicate}SECTION
0.0 0.0 0.0 1.2 2.0
CONTROL
flap 1.0 0.72 0.0 0.0 0.0 1.0
SECTION
0.2 1.5 0.1 1.0 1.0
CONTROL
flap 1.0 0.72 0.0 0.0 0.0 1.0
CONTROL
aileron 1.0 0.68 0.0 0.0 0.0 -1.0
SECTION
0.5 3.0 0.25 0.7 -1.0
CONTROL
aileron 1.0 0.68 0.0 0.0 0.0 -1.0
SURFACE
Tail
3 0.0 4 0.0
{duplicate}SECTION
3.5 0.0 0.3 0.7 0.0
CONTROL
elevator 1.0 0.6 0.0 0.0 0.0 1.0
SECTION
3.7 1.2 0.35 0.5 0.5
CONTROL
elevator 1.0 0.6 0.0 0.0 0.0 1.0
"
    )
}

fn array(values: &[f64]) -> ArrayD<f64> {
    ArrayD::from_shape_vec(IxDyn(&[values.len()]), values.to_vec()).unwrap()
}

fn started(configuration: &[(&str, Value)]) -> AircraftDiscipline {
    let mut discipline = AircraftDiscipline::default();
    discipline.initialize().unwrap();
    let options: HashMap<String, Value> = configuration
        .iter()
        .map(|(key, value)| ((*key).to_owned(), value.clone()))
        .collect();
    discipline.set_options(&options).unwrap();
    discipline
}

fn configured(configuration: &[(&str, Value)]) -> AircraftDiscipline {
    let mut discipline = started(configuration);
    discipline.setup().unwrap();
    discipline.setup_partials().unwrap();
    discipline
}

/// The aircraft's own section values and a general operating condition.
fn inputs(discipline: &AircraftDiscipline, symmetric: bool) -> ArrayMap {
    let mut inputs: ArrayMap = HashMap::new();
    for surface in discipline.aircraft().unwrap().surfaces() {
        let stem = surface.name().replace(' ', "_");
        let sections = surface.sections();
        let column = |read: &dyn Fn(&zephyr_vlm::geometry::Section) -> f64| {
            array(&sections.iter().map(read).collect::<Vec<_>>())
        };
        inputs.insert(format!("{stem}_chord"), column(&|s| s.chord()));
        inputs.insert(format!("{stem}_twist"), column(&|s| s.twist_degrees()));
        inputs.insert(format!("{stem}_x_le"), column(&|s| s.leading_edge().x));
        inputs.insert(format!("{stem}_y_le"), column(&|s| s.leading_edge().y));
        inputs.insert(format!("{stem}_z_le"), column(&|s| s.leading_edge().z));
    }
    let lateral = if symmetric { 0.0 } else { 1.0 };
    for (name, value) in [
        ("alpha", 0.06),
        ("beta", 0.03 * lateral),
        ("mach", 0.3),
        ("roll_rate", 0.01 * lateral),
        ("pitch_rate", 0.004),
        ("yaw_rate", -0.003 * lateral),
        ("reference_area", 6.0),
        ("reference_chord", 1.0),
        ("reference_span", 6.0),
        ("moment_ref_x", 0.25),
        ("moment_ref_y", 0.04 * lateral),
        ("moment_ref_z", -0.02),
    ] {
        inputs.insert(name.into(), array(&[value]));
    }
    for control in discipline.aircraft().unwrap().control_surface_names() {
        let value = match control.as_str() {
            "flap" => 0.1,
            "aileron" => -0.05 * lateral,
            _ => -0.04,
        };
        inputs.insert(format!("control_{control}"), array(&[value]));
    }
    inputs
}

/// Compare every returned partial against a centered difference of `compute`,
/// each output component scaled by the larger of its Jacobian row and its own
/// value, so an exactly zero partial of a large load is held to that load's
/// roundoff. `floor` is an absolute allowance for outputs a trim balance pins
/// at zero, whose whole Jacobian row is roundoff. `skip` names inputs whose
/// differences are not meaningful.
async fn assert_partials_match(
    discipline: &AircraftDiscipline,
    inputs: &ArrayMap,
    partials: &PartialMap,
    tolerance: f64,
    floor: f64,
    skip: &[&str],
) {
    let base = discipline.compute(inputs).await.unwrap();
    let mut checked = 0usize;
    for (name, values) in inputs {
        if skip.contains(&name.as_str()) {
            continue;
        }
        let columns = values.len();
        for index in 0..columns {
            let step = 1e-6 * values.as_slice().unwrap()[index].abs().max(1.0);
            let mut plus = inputs.clone();
            let mut minus = inputs.clone();
            plus.get_mut(name).unwrap().as_slice_mut().unwrap()[index] += step;
            minus.get_mut(name).unwrap().as_slice_mut().unwrap()[index] -= step;
            let forward = discipline.compute(&plus).await.unwrap();
            let backward = discipline.compute(&minus).await.unwrap();
            for (output, value) in &base {
                let Some(block) = partials.get(&(output.clone(), name.clone())) else {
                    continue;
                };
                let block = block.as_slice().unwrap();
                for row in 0..value.len() {
                    let exact = block[row * columns + index];
                    let numeric = (forward[output][row] - backward[output][row]) / (2.0 * step);
                    let scale = block[row * columns..(row + 1) * columns]
                        .iter()
                        .fold(value[row].abs(), |largest, v| largest.max(v.abs()));
                    assert!(
                        (exact - numeric).abs() <= tolerance * scale + floor,
                        "d{output}[{row}]/d{name}[{index}]: {exact} != {numeric}"
                    );
                    checked += 1;
                }
            }
        }
    }
    assert!(checked > 0, "no partials were compared");
}

const EVERY_OUTPUT: &str =
    "CL,CD,CY,Cl,Cm,Cn,CDi_near,CDv,CL_far,CY_far,CDi,e,Ch_flap,Ch_aileron,Ch_elevator";

#[tokio::test]
async fn the_aircraft_s_own_values_reproduce_the_library_s_analysis() {
    let discipline = configured(&[
        ("avl_geometry", avl(0, true).into()),
        ("outputs", "CL,CD,Cm,CDi,Ch_flap".into()),
    ]);
    let inputs = inputs(&discipline, false);
    let outputs = discipline.compute(&inputs).await.unwrap();
    assert_eq!(outputs.len(), 5);

    let mut aircraft = AvlReader::default().read_str(&avl(0, true)).unwrap();
    aircraft.set_moment_reference_point(zephyr_vlm::core::Vec3::new(0.25, 0.04, -0.02));
    let mut analysis = Analysis::from_aircraft(&aircraft);
    let names = analysis.control_names();
    assert_eq!(names, ["aileron", "elevator", "flap"]);
    let condition = FlightCondition {
        alpha: 0.06,
        beta: 0.03,
        mach: 0.3,
        roll_rate: 0.01,
        pitch_rate: 0.004,
        yaw_rate: -0.003,
        control_deflections: vec![
            ("aileron".into(), -0.05),
            ("elevator".into(), -0.04),
            ("flap".into(), 0.1),
        ],
        ..FlightCondition::default()
    };
    let expected = analysis
        .evaluate(
            &condition,
            &AnalysisRequest {
                outputs: vec![
                    Output::Lift,
                    Output::Drag,
                    Output::Pitch,
                    Output::FarFieldInducedDrag,
                    Output::HingeMoment(2),
                ],
                ..AnalysisRequest::default()
            },
        )
        .unwrap();
    for (name, output) in [
        ("CL", Output::Lift),
        ("CD", Output::Drag),
        ("Cm", Output::Pitch),
        ("CDi", Output::FarFieldInducedDrag),
        ("Ch_flap", Output::HingeMoment(2)),
    ] {
        assert!(
            (outputs[name][0] - expected.outputs[&output]).abs() < 1e-13,
            "{name}"
        );
    }
    assert!(outputs["CL"][0] > 0.2);

    let meta = discipline.registry().var_meta();
    for (name, length, units) in [
        ("Main_wing_chord", 3, "m"),
        ("Main_wing_twist", 3, "deg"),
        ("Tail_y_le", 2, "m"),
        ("alpha", 1, "rad"),
        ("control_aileron", 1, "rad"),
        ("reference_area", 1, "m**2"),
    ] {
        let variable = meta.iter().find(|m| m.name == name).unwrap();
        assert_eq!(variable.shape, vec![length as i64], "{name}");
        assert_eq!(variable.units, units, "{name}");
    }
}

#[tokio::test]
async fn every_output_has_exact_partials_in_every_section_and_scalar() {
    let discipline = configured(&[
        ("avl_geometry", avl(0, true).into()),
        ("outputs", EVERY_OUTPUT.into()),
    ]);
    let inputs = inputs(&discipline, false);
    let partials = discipline.compute_partials(&inputs).await.unwrap();
    // Fifteen outputs by ten section arrays, twelve scalars and three
    // controls.
    assert_eq!(partials.len(), 15 * 25);
    assert_eq!(
        partials[&("CL".to_string(), "Main_wing_twist".to_string())].len(),
        3
    );
    assert_partials_match(&discipline, &inputs, &partials, 2e-6, 1e-9, &[]).await;
}

#[tokio::test]
async fn half_wing_mode_matches_the_full_aircraft_and_its_partials() {
    let options = [
        ("avl_geometry", Value::from(avl(0, true))),
        ("outputs", "CL,CD,Cm,CDi,e,Ch_flap".into()),
        (
            "fixed_inputs",
            "beta,roll_rate,yaw_rate,control_aileron,moment_ref_y".into(),
        ),
    ];
    let full = configured(&options);
    let mut half_options = options.to_vec();
    half_options.push(("analysis_mode", "half_wing".into()));
    half_options.push(("symmetric_factorization", true.into()));
    half_options.push(("mirror_reuse", true.into()));
    let half = configured(&half_options);
    let inputs = inputs(&full, true);
    let (whole, mirrored) = (
        full.compute(&inputs).await.unwrap(),
        half.compute(&inputs).await.unwrap(),
    );
    for (name, value) in &whole {
        assert!((value[0] - mirrored[name][0]).abs() < 1e-11, "{name}");
    }
    let (whole, mirrored) = (
        full.compute_partials(&inputs).await.unwrap(),
        half.compute_partials(&inputs).await.unwrap(),
    );
    assert!(whole.keys().all(|(_, input)| input != "beta"));
    assert_eq!(whole.len(), mirrored.len());
    for (key, values) in &whole {
        for (a, b) in values.iter().zip(mirrored[key].iter()) {
            assert!(
                (a - b).abs() < 1e-9 * a.abs().max(1.0),
                "{key:?}: {a} != {b}"
            );
        }
    }
    // A lateral condition is not a half-wing one.
    let mut lateral = inputs.clone();
    lateral.insert("beta".into(), array(&[0.02]));
    assert!(half.compute(&lateral).await.is_err());
}

#[test]
fn an_aircraft_with_an_image_plane_is_refused() {
    let error = started(&[("avl_geometry", avl(1, false).into())])
        .setup()
        .unwrap_err();
    assert!(error.to_string().contains("YDUPLICATE"), "{error}");
    // The library's selective analysis refuses it too, rather than solve
    // without the image.
    let aircraft = AvlReader::default().read_str(&avl(1, false)).unwrap();
    let error = Analysis::from_aircraft(&aircraft)
        .evaluate(
            &FlightCondition::default(),
            &AnalysisRequest {
                outputs: vec![Output::Lift],
                ..AnalysisRequest::default()
            },
        )
        .unwrap_err();
    assert!(error.to_string().contains("image planes"), "{error}");
}

#[tokio::test]
async fn the_geometry_comes_from_a_file_an_option_or_the_constructor() {
    let path = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/fixtures/rect.avl");
    let from_file = configured(&[("avl_file", path.into())]);
    let aircraft = AvlReader::default().read_path(path).unwrap();
    let mut direct = AircraftDiscipline::new(aircraft);
    direct.initialize().unwrap();
    direct.setup().unwrap();
    direct.setup_partials().unwrap();
    let inputs = inputs(&from_file, false);
    let (a, b) = (
        from_file.compute(&inputs).await.unwrap(),
        direct.compute(&inputs).await.unwrap(),
    );
    assert_eq!(a.len(), 6);
    for (name, value) in &a {
        assert_eq!(value[0], b[name][0], "{name}");
    }
    // A later geometry option replaces the aircraft.
    let mut replaced = started(&[("avl_file", path.into())]);
    replaced
        .set_options(&HashMap::from([(
            "avl_geometry".to_owned(),
            Value::from(avl(0, true)),
        )]))
        .unwrap();
    assert_eq!(replaced.aircraft().unwrap().surfaces().len(), 2);
}

#[tokio::test]
async fn invalid_configurations_and_inputs_are_rejected() {
    let mut empty = AircraftDiscipline::default();
    empty.initialize().unwrap();
    let error = empty.setup().unwrap_err();
    assert!(error.to_string().contains("avl_file"), "{error}");

    for (option, value) in [
        ("avl_geometry", json!("not an aircraft")),
        ("avl_geometry", json!(3)),
        ("avl_file", json!("/nonexistent/aircraft.avl")),
        ("outputs", json!("CL,CX")),
        ("outputs", json!("CL,CL")),
        ("outputs", json!("")),
        ("outputs", json!("Ch_")),
        ("analysis_mode", json!("quarter")),
        ("mirror_reuse", json!("maybe")),
        ("panels", json!(4)),
    ] {
        assert!(
            empty
                .set_options(&HashMap::from([(option.to_owned(), value.clone())]))
                .is_err(),
            "{option} = {value}"
        );
    }

    let error = started(&[
        ("avl_geometry", avl(0, true).into()),
        ("outputs", "Ch_spoiler".into()),
    ])
    .setup()
    .unwrap_err();
    assert!(error.to_string().contains("unknown control"), "{error}");
    let error = started(&[
        ("avl_geometry", avl(0, true).into()),
        ("fixed_inputs", "Fin_chord".into()),
    ])
    .setup()
    .unwrap_err();
    assert!(error.to_string().contains("Fin_chord"), "{error}");

    let discipline = configured(&[("avl_geometry", avl(0, true).into())]);
    let inputs = inputs(&discipline, false);
    let mut short = inputs.clone();
    short.insert("Main_wing_chord".into(), array(&[1.0, 1.0]));
    assert!(discipline.compute(&short).await.is_err());
    let mut missing = inputs.clone();
    missing.remove("control_flap");
    assert!(discipline.compute_partials(&missing).await.is_err());
    let mut degenerate = inputs.clone();
    degenerate.insert("reference_area".into(), array(&[0.0]));
    assert!(discipline.compute(&degenerate).await.is_err());
    // Half-wing mode needs every surface mirrored.
    let half = configured(&[
        ("avl_geometry", avl(0, false).into()),
        ("analysis_mode", "half_wing".into()),
    ]);
    assert!(half.compute(&inputs).await.is_err());
    assert_eq!(discipline.name(), "ZephyrAircraft");
    assert!(discipline.is_differentiable() && discipline.provides_gradients());
}
