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

//! Internal trim on the selective analysis: `trim` with the `analysis_*`
//! options, in half-wing and full mode.
#![cfg(feature = "philote")]
#[path = "common/mesh_trim.rs"]
mod fixture;
use ndarray::{ArrayD, IxDyn};
use philote_mdo::{
    ArrayMap, PartialMap,
    traits::{Discipline, ExplicitDiscipline},
};
use serde_json::{Value, json};
use std::collections::{BTreeSet, HashMap};
use zephyr_vlm::philote::VlmDiscipline;
use zephyr_vlm::solver::FlightCondition;

/// The outputs the trimmed cases select.
const OUTPUTS: [&str; 6] = ["CL", "CD", "Cm", "CDi", "e", "Ch_flap"];
/// The states the fixture's trim solves for.
const STATES: [&str; 2] = ["alpha", "control_elevator"];
/// Inputs every case differentiates against; none is antisymmetric.
const INPUTS: [&str; 16] = [
    "Wing",
    "Tail",
    "mach",
    "dynamic_pressure",
    "pitch_rate",
    "control_flap",
    "control_tab",
    "moment_ref_x",
    "moment_ref_z",
    "reference_area",
    "reference_chord",
    "reference_span",
    "trim_target_Fz",
    "trim_target_My",
    "external_Fz",
    "external_My",
];

fn array(v: Vec<f64>) -> ArrayD<f64> {
    ArrayD::from_shape_vec(IxDyn(&[v.len()]), v).unwrap()
}

/// The fixture's surfaces, controls and trim, without any output selection.
fn base() -> HashMap<String, Value> {
    HashMap::from([
        ("num_surfaces".into(), json!(2)),
        ("surface_names".into(), json!(["Wing", "Tail"])),
        ("surface_nx".into(), json!([2, 2])),
        ("surface_ny".into(), json!([3, 3])),
        ("surface_y_duplicated".into(), json!([true, true])),
        (
            "controls".into(),
            json!([
                {"surface":"Wing", "name":"flap", "span_start":0, "span_end":3, "hinge":1.2},
                {"surface":"Tail", "name":"elevator", "span_start":0, "span_end":3, "hinge":1.2},
                {"surface":"Tail", "name":"tab", "span_start":1, "span_end":3, "hinge":1.6}
            ]),
        ),
        (
            "trim".into(),
            json!({"enabled":true, "variables":["alpha", "control_elevator"],
            "balances":[{"quantity":"Fz", "scale":1000.0}, {"quantity":"My", "scale":1000.0}],
            "initial_guess":{"alpha":0.03, "control_elevator":0.0},
            "bounds":{"alpha":[-0.3, 0.3], "control_elevator":[-0.4, 0.4]},
            "variable_scales":{"alpha":0.1, "control_elevator":0.2}}),
        ),
    ])
}

/// Every output and state against every one of `inputs`.
fn gradients(outputs: &[&str], inputs: &[&str]) -> Value {
    let mut map = serde_json::Map::new();
    for output in outputs {
        map.insert((*output).into(), json!(inputs));
    }
    Value::Object(map)
}

/// The trim on the selective analysis, in `mode`.
fn selective(mode: &str, inputs: &[&str]) -> HashMap<String, Value> {
    let mut config = base();
    config.insert("analysis_mode".into(), json!(mode));
    config.insert("analysis_outputs".into(), json!(OUTPUTS));
    let names: Vec<&str> = OUTPUTS.iter().chain(&STATES).copied().collect();
    config.insert("analysis_gradients".into(), gradients(&names, inputs));
    config
}

/// The same trim on the ordinary path.
fn ordinary() -> HashMap<String, Value> {
    let mut config = base();
    config.insert("outputs".into(), json!(OUTPUTS));
    config
}

/// The fixture's condition without its lateral part, as half-wing mode needs.
fn symmetric_condition() -> FlightCondition {
    FlightCondition {
        beta: 0.0,
        roll_rate: 0.0,
        yaw_rate: 0.0,
        ..fixture::condition()
    }
}

fn inputs(c: &FlightCondition) -> ArrayMap {
    let mesh = fixture::mesh();
    let p = fixture::problem();
    let mut inputs = HashMap::new();
    for s in &mesh.surfaces {
        inputs.insert(
            s.name.clone(),
            array(s.nodes.iter().flat_map(|v| [v.x, v.y, v.z]).collect()),
        );
    }
    for (name, value) in [
        ("reference_area", mesh.reference.area),
        ("reference_chord", mesh.reference.chord),
        ("reference_span", mesh.reference.span),
        ("moment_ref_x", mesh.reference.moment_reference_point.x),
        ("moment_ref_y", mesh.reference.moment_reference_point.y),
        ("moment_ref_z", mesh.reference.moment_reference_point.z),
        ("beta", c.beta),
        ("mach", c.mach),
        ("dynamic_pressure", c.dynamic_pressure),
        ("roll_rate", c.roll_rate),
        ("pitch_rate", c.pitch_rate),
        ("yaw_rate", c.yaw_rate),
        ("control_flap", c.control_deflections[1].1),
        ("control_tab", c.control_deflections[2].1),
    ] {
        inputs.insert(name.into(), array(vec![value]));
    }
    for q in ["Fx", "Fy", "Fz", "Mx", "My", "Mz"] {
        inputs.insert(format!("external_{q}"), array(vec![0.0]));
    }
    for (b, value) in p
        .balances
        .iter()
        .zip(fixture::targets(&mesh, c, &p, &[0.0; 6]))
    {
        inputs.insert(b.target_input.clone(), array(vec![value]));
    }
    inputs
}

fn discipline(config: &HashMap<String, Value>) -> VlmDiscipline {
    let mut d = VlmDiscipline::default();
    d.initialize().unwrap();
    d.set_options(config).unwrap();
    d.setup().unwrap();
    d.setup_partials().unwrap();
    d
}

/// The message of a configuration `setup` refuses.
fn setup_error(config: &HashMap<String, Value>) -> String {
    let mut d = VlmDiscipline::default();
    d.initialize().unwrap();
    d.set_options(config).unwrap();
    d.setup().unwrap_err().to_string()
}

/// Entries of an input sampled by the difference checks: every one of a
/// short array, a spread of a node array.
fn sampled(length: usize) -> Vec<usize> {
    if length <= 4 {
        (0..length).collect()
    } else {
        vec![2, 17, length - 4]
    }
}

/// Check every returned partial against a centered difference of `compute`,
/// which reconverges the trim at each perturbed input.
async fn assert_reconverged(d: &VlmDiscipline, inputs: &ArrayMap, partials: &PartialMap) {
    let names: BTreeSet<&String> = partials.keys().map(|(_, input)| input).collect();
    for name in names {
        let h = if name == "dynamic_pressure"
            || name.starts_with("trim_target")
            || name.starts_with("external_")
        {
            1e-3
        } else {
            1e-5
        };
        for index in sampled(inputs[name].len()) {
            let mut plus = inputs.clone();
            let mut minus = inputs.clone();
            plus.get_mut(name).unwrap()[index] += h;
            minus.get_mut(name).unwrap()[index] -= h;
            let p = d.compute(&plus).await.unwrap();
            let m = d.compute(&minus).await.unwrap();
            for ((output, input), block) in partials {
                if input == name {
                    let expected = (p[output][0] - m[output][0]) / (2.0 * h);
                    let actual = block.iter().nth(index).copied().unwrap();
                    assert!(
                        (actual - expected).abs() < 5e-7 + 3e-5 * expected.abs(),
                        "d {output} / d {input}[{index}]: {actual} != {expected}"
                    );
                }
            }
        }
    }
}

#[tokio::test]
async fn half_wing_trim_matches_the_ordinary_trim() {
    let i = inputs(&symmetric_condition());
    let reference = discipline(&ordinary());
    let expected = reference.compute(&i).await.unwrap();
    let expected_partials = reference.compute_partials(&i).await.unwrap();

    let d = discipline(&selective("half_wing", &INPUTS));
    // A gradient request converges the trim without a function request.
    let partials = d.compute_partials(&i).await.unwrap();
    let outputs = d.compute(&i).await.unwrap();
    assert_eq!(outputs.len(), OUTPUTS.len() + STATES.len());
    for name in OUTPUTS.iter().chain(&STATES) {
        fixture::close(outputs[*name][0], expected[*name][0]);
    }
    fixture::close(outputs["alpha"][0], fixture::condition().alpha);
    assert_eq!(
        partials.len(),
        (OUTPUTS.len() + STATES.len()) * INPUTS.len()
    );
    for (key, block) in &partials {
        let reference = &expected_partials[key];
        assert_eq!(block.len(), reference.len(), "{key:?}");
        for (a, b) in block.iter().zip(reference.iter()) {
            fixture::close(*a, *b);
        }
    }
    assert!(
        partials[&("e".into(), "Wing".into())]
            .iter()
            .any(|v| v.abs() > 1e-6)
    );
    assert!(partials[&("CDi".into(), "trim_target_Fz".into())][0].abs() > 1e-9);
    // The trim ran on the half system and is cached.
    assert!(
        d.trim_diagnostics()
            .unwrap()
            .unwrap()
            .residuals
            .iter()
            .all(|r| r.abs() < 1e-6)
    );
    assert_eq!(d.symmetric_factorization_applies().unwrap(), Some(false));
    assert_eq!(partials, d.compute_partials(&i).await.unwrap());
    assert_eq!(outputs, d.compute(&i).await.unwrap());
}

#[tokio::test]
async fn half_wing_trim_partials_match_reconverged_differences() {
    let i = inputs(&symmetric_condition());
    let d = discipline(&selective("half_wing", &INPUTS));
    let partials = d.compute_partials(&i).await.unwrap();
    assert_reconverged(&d, &i, &partials).await;
}

#[tokio::test]
async fn full_mode_trim_matches_the_ordinary_trim_with_lateral_inputs() {
    let all: Vec<&str> = INPUTS
        .iter()
        .copied()
        .chain(["beta", "roll_rate", "yaw_rate", "moment_ref_y"])
        .collect();
    let i = inputs(&fixture::condition());
    let reference = discipline(&ordinary());
    let expected = reference.compute(&i).await.unwrap();
    let expected_partials = reference.compute_partials(&i).await.unwrap();

    let mut config = selective("full", &all);
    config.insert("symmetric_factorization".into(), json!(true));
    config.insert("mirror_reuse".into(), json!(true));
    let d = discipline(&config);
    let outputs = d.compute(&i).await.unwrap();
    let partials = d.compute_partials(&i).await.unwrap();
    for name in OUTPUTS.iter().chain(&STATES) {
        fixture::close(outputs[*name][0], expected[*name][0]);
    }
    assert_eq!(partials.len(), (OUTPUTS.len() + STATES.len()) * all.len());
    for (key, block) in &partials {
        for (a, b) in block.iter().zip(expected_partials[key].iter()) {
            fixture::close(*a, *b);
        }
    }
    assert!(partials[&("alpha".into(), "beta".into())][0].abs() > 1e-9);
    assert_eq!(d.symmetric_factorization_applies().unwrap(), Some(true));

    // The solver settings can still change after setup, and drop the trim.
    let mut d = d;
    d.set_options(&HashMap::from([(
        "symmetric_factorization".into(),
        json!(false),
    )]))
    .unwrap();
    assert!(d.trim_diagnostics().unwrap().is_none());
    let again = d.compute(&i).await.unwrap();
    assert_eq!(d.symmetric_factorization_applies().unwrap(), Some(false));
    for name in OUTPUTS.iter().chain(&STATES) {
        fixture::close(again[*name][0], outputs[*name][0]);
    }
    assert!(
        d.set_options(&HashMap::from([(
            "analysis_mode".into(),
            json!("half_wing")
        )]))
        .is_err()
    );
}

#[tokio::test]
async fn a_mixer_and_control_geometry_follow_the_half_wing_trim() {
    let mut config = base();
    let trim = config.get_mut("trim").unwrap();
    trim["variables"] = json!(["alpha", "control_pitch"]);
    trim["balances"] = json!([{"quantity":"CL"}, {"quantity":"Cm"}]);
    trim["initial_guess"] = json!({"alpha":0.03, "control_pitch":0.0});
    trim["bounds"] = json!({"alpha":[-0.3, 0.3], "control_pitch":[-0.4, 0.4]});
    trim["variable_scales"] = json!({"alpha":0.1, "control_pitch":0.2});
    trim["mixer"] = json!({"commands":["control_pitch"], "surfaces":["elevator", "tab"],
        "matrix":[[1.0], [-0.4]], "offsets":[0.01, 0.02], "bounds":{"elevator":[-0.3, 0.3]}});
    config.insert("control_geometry_inputs".into(), json!(true));
    config.insert("panel_outputs".into(), json!(true));
    config.insert("analysis_mode".into(), json!("half_wing"));
    config.insert("analysis_outputs".into(), json!(["CD", "Ch_elevator"]));
    let names = [
        "CD",
        "Ch_elevator",
        "alpha",
        "control_pitch",
        "control_elevator",
        "control_tab",
    ];
    let wrt = [
        "Wing",
        "dynamic_pressure",
        "control_flap",
        "trim_target_CL",
        "trim_target_Cm",
        "Wing_flap_gain",
        "Tail_elevator_gain",
        "Tail_elevator_hinge",
    ];
    config.insert("analysis_gradients".into(), gradients(&names, &wrt));

    let mut i = inputs(&symmetric_condition());
    i.remove("control_tab");
    i.retain(|n, _| !n.starts_with("external_") && !n.starts_with("trim_target_"));
    i.insert("trim_target_CL".into(), array(vec![0.5]));
    i.insert("trim_target_Cm".into(), array(vec![-0.03]));
    i.insert("Wing_flap_gain".into(), array(vec![1.0]));
    i.insert("Tail_elevator_gain".into(), array(vec![1.0]));
    i.insert("Tail_tab_gain".into(), array(vec![1.0]));
    i.insert("Wing_flap_hinge".into(), array(vec![1.2; 4]));
    i.insert("Tail_elevator_hinge".into(), array(vec![1.2; 4]));
    i.insert("Tail_tab_hinge".into(), array(vec![1.6; 4]));

    let d = discipline(&config);
    let meta = d.get_variable_definitions().unwrap();
    let units = |name: &str| meta.iter().find(|m| m.name == name).unwrap().units.clone();
    assert_eq!(units("alpha"), "rad");
    assert_eq!(units("control_tab"), "rad");
    assert_eq!(units("CD"), "");
    assert!(!meta.iter().any(|m| m.name == "control_elevator"
        && m.r#type == philote_mdo::philote_info::VariableType::KInput as i32));

    let outputs = d.compute(&i).await.unwrap();
    let pitch = outputs["control_pitch"][0];
    fixture::close(outputs["control_elevator"][0], pitch + 0.01);
    fixture::close(outputs["control_tab"][0], -0.4 * pitch + 0.02);
    // The panel arrays are those of the trimmed condition.
    assert_eq!(outputs["Wing_circulation"].len(), 6);
    assert!(outputs["Tail_coefficients"].iter().any(|v| v.abs() > 1e-6));

    let partials = d.compute_partials(&i).await.unwrap();
    assert_eq!(partials.len(), names.len() * wrt.len());
    assert_eq!(
        partials[&("CD".into(), "Tail_elevator_hinge".into())].len(),
        4
    );
    for input in wrt {
        fixture::close(
            partials[&("control_tab".into(), input.into())][0],
            -0.4 * partials[&("control_pitch".into(), input.into())][0],
        );
    }
    // Scalar outputs only: the panel arrays are not differentiated.
    let scalars: PartialMap = partials.clone();
    assert_reconverged(&d, &i, &scalars).await;

    // The ordinary path finds the same totals.
    let mut plain = config.clone();
    for name in ["analysis_mode", "analysis_outputs", "analysis_gradients"] {
        plain.remove(name);
    }
    plain.insert("outputs".into(), json!(["CD", "Ch_elevator"]));
    let reference = discipline(&plain);
    let values = reference.compute(&i).await.unwrap();
    for name in ["Wing_circulation", "Tail_circulation", "Wing_span_loading"] {
        for (a, b) in outputs[name].iter().zip(values[name].iter()) {
            fixture::close(*a, *b);
        }
    }
    let expected = reference.compute_partials(&i).await.unwrap();
    for (key, block) in &partials {
        for (a, b) in block.iter().zip(expected[key].iter()) {
            fixture::close(*a, *b);
        }
    }
}

#[tokio::test]
async fn half_wing_trim_refuses_what_the_half_system_cannot_hold() {
    // A gradient with respect to a state the trim solves for.
    let message = setup_error(&selective("half_wing", &["alpha"]));
    assert!(
        message.contains("'alpha', which the trim solves for"),
        "{message}"
    );
    let message = setup_error(&selective("half_wing", &["nonsense"]));
    assert!(
        message.contains("unknown analysis input 'nonsense'"),
        "{message}"
    );

    // An antisymmetric input has no derivative on the half system.
    for input in ["beta", "roll_rate", "yaw_rate"] {
        let message = setup_error(&selective("half_wing", &[input]));
        assert!(message.contains("no antisymmetric response"), "{message}");
    }
    let mut aileron = selective("half_wing", &["control_flap"]);
    aileron.get_mut("controls").unwrap()[0]["duplicate_sign"] = json!(-1.0);
    let message = setup_error(&aileron);
    assert!(message.contains("no antisymmetric response"), "{message}");

    // A lateral trim state or balance.
    let mut lateral = selective("half_wing", &["mach"]);
    lateral.insert("analysis_gradients".into(), gradients(&["CL"], &["mach"]));
    let trim = lateral.get_mut("trim").unwrap();
    trim["variables"] = json!(["alpha", "beta"]);
    trim["initial_guess"] = json!({"alpha":0.03, "beta":0.0});
    trim["bounds"] = json!({"alpha":[-0.3, 0.3], "beta":[-0.4, 0.4]});
    trim["variable_scales"] = json!({"alpha":0.1, "beta":0.2});
    let message = setup_error(&lateral);
    assert!(
        message.contains("half-wing trim cannot solve for beta"),
        "{message}"
    );
    let mut rolling = selective("half_wing", &["mach"]);
    rolling.get_mut("trim").unwrap()["balances"] =
        json!([{"quantity":"Fz", "scale":1000.0}, {"quantity":"Mx", "scale":1000.0}]);
    let message = setup_error(&rolling);
    assert!(
        message.contains("half-wing trim cannot balance Mx"),
        "{message}"
    );

    // A solved state is an output only with trim.
    let mut untrimmed = selective("half_wing", &["mach"]);
    untrimmed.remove("trim");
    let message = setup_error(&untrimmed);
    assert!(
        message.contains("unknown analysis output 'alpha'"),
        "{message}"
    );
    let mut unknown = selective("half_wing", &["mach"]);
    unknown.insert(
        "analysis_gradients".into(),
        gradients(&["control_rudder"], &["mach"]),
    );
    let message = setup_error(&unknown);
    assert!(
        message.contains("unknown analysis output 'control_rudder'"),
        "{message}"
    );

    // The other selections still exclude the analysis options.
    let mut fixed = selective("half_wing", &["mach"]);
    fixed.insert("fixed_inputs".into(), json!(["mach"]));
    assert!(setup_error(&fixed).contains("cannot be combined"));

    // What a half-wing solve requires of the condition is reported by the trim.
    let d = discipline(&selective("half_wing", &["mach"]));
    let error = d
        .compute(&inputs(&fixture::condition()))
        .await
        .unwrap_err()
        .to_string();
    assert!(error.contains("zero sideslip"), "{error}");
    assert!(d.trim_diagnostics().unwrap().is_none());
    let mut bad = inputs(&symmetric_condition());
    bad.get_mut("mach").unwrap()[0] = f64::NAN;
    assert!(d.compute(&bad).await.is_err());
    // ... and a valid evaluation afterwards is unaffected.
    assert!(d.compute(&inputs(&symmetric_condition())).await.is_ok());
}
