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

//! Control surfaces through the VLM discipline: hinge moments as outputs, and
//! each control's hinge line and gain as inputs, with every partial checked
//! against differences of the discipline's own `compute`.

#![cfg(feature = "philote")]

use std::collections::HashMap;

use ndarray::{ArrayD, IxDyn};
use philote_mdo::traits::{Discipline, ExplicitDiscipline};
use philote_mdo::{ArrayMap, PartialMap};
use serde_json::{Value, json};
use zephyr_vlm::philote::VlmDiscipline;

fn array(values: &[f64]) -> ArrayD<f64> {
    ArrayD::from_shape_vec(IxDyn(&[values.len()]), values.to_vec()).unwrap()
}

fn configured(configuration: &HashMap<String, Value>) -> VlmDiscipline {
    let mut discipline = VlmDiscipline::default();
    discipline.initialize().unwrap();
    discipline.set_options(configuration).unwrap();
    discipline.setup().unwrap();
    discipline.setup_partials().unwrap();
    discipline
}

fn cambered_nodes(nx: usize, ny: usize, x0: f64, chord: f64, span: f64, z0: f64) -> ArrayD<f64> {
    let mut nodes = Vec::with_capacity((nx + 1) * (ny + 1) * 3);
    for i in 0..=nx {
        for j in 0..=ny {
            let eta = j as f64 / ny as f64;
            let xi = i as f64 / nx as f64;
            nodes.push(x0 + 0.2 * eta + chord * (1.0 - 0.3 * eta) * xi);
            nodes.push(span * eta);
            nodes.push(z0 + 0.05 * eta * eta + 0.02 * xi * eta);
        }
    }
    array(&nodes)
}

/// Each declared control's surface, name, hinge line and gain. No hinge sits
/// on a node row, where the coverage of a panel has a corner.
fn controls() -> Vec<(&'static str, &'static str, Vec<f64>, f64)> {
    vec![
        ("Wing", "flap", vec![1.6, 1.65, 1.7, 1.75, 1.8], 1.0),
        ("Wing", "aileron", vec![2.1, 2.15, 2.2, 2.3, 2.4], 0.8),
        ("Wing", "slat", vec![0.7, 0.72, 0.74, 0.76, 0.78], 1.0),
        ("Tail", "elevator", vec![1.2, 1.25, 1.3, 1.35], 1.0),
        ("Tail", "flap", vec![1.4, 1.45, 1.5, 1.55], -0.5),
        ("Fin", "rudder", vec![1.3, 1.35, 1.4], 1.0),
    ]
}

/// A mirrored wing and tail and a centreline fin carrying every kind of
/// control: symmetric, antisymmetric, leading edge, one name on two surfaces,
/// and two controls sharing panels.
fn configuration(extra: &[(&str, Value)]) -> HashMap<String, Value> {
    let spans = [(0, 2), (2, 4), (1, 4), (0, 3), (0, 1), (0, 2)];
    let definitions: Vec<Value> = controls()
        .into_iter()
        .zip(spans)
        .map(|((surface, name, hinge, gain), (start, end))| {
            json!({
                "surface": surface, "name": name, "span_start": start, "span_end": end,
                "hinge": hinge, "gain": gain,
                "duplicate_sign": if name == "aileron" { -1.0 } else { 1.0 },
                "leading_edge": name == "slat",
            })
        })
        .collect();
    let mut configuration: HashMap<String, Value> = HashMap::from([
        ("surface_names".into(), json!(["Wing", "Tail", "Fin"])),
        ("surface_nx".into(), json!([3, 2, 2])),
        ("surface_ny".into(), json!([4, 3, 2])),
        ("surface_y_duplicated".into(), json!([true, true, false])),
        ("surface_component_index".into(), json!([0, 1, 2])),
        ("controls".into(), json!(definitions)),
    ]);
    for (key, value) in extra {
        configuration.insert((*key).into(), value.clone());
    }
    configuration
}

fn inputs(control_geometry: bool) -> ArrayMap {
    let mut inputs: ArrayMap = HashMap::new();
    inputs.insert("Wing".into(), cambered_nodes(3, 4, 0.0, 1.0, 3.0, 0.0));
    inputs.insert("Tail".into(), cambered_nodes(2, 3, 3.5, 0.6, 1.2, 0.3));
    // A vertical fin: the half-wing shape stood on end.
    let fin: Vec<f64> = cambered_nodes(2, 2, 3.4, 0.7, 1.0, 0.0)
        .as_slice()
        .unwrap()
        .chunks_exact(3)
        .flat_map(|node| [node[0], 0.1 * node[2], 0.3 + node[1]])
        .collect();
    inputs.insert("Fin".into(), array(&fin));
    for (name, value) in [
        ("reference_area", 6.0),
        ("reference_chord", 1.1),
        ("reference_span", 6.0),
        ("moment_ref_x", 0.3),
        ("moment_ref_y", 0.05),
        ("moment_ref_z", -0.02),
        ("alpha", 0.07),
        ("beta", 0.03),
        ("mach", 0.35),
        ("dynamic_pressure", 1500.0),
        ("roll_rate", 0.01),
        ("pitch_rate", 0.004),
        ("yaw_rate", -0.003),
        ("control_flap", 0.12),
        ("control_aileron", -0.06),
        ("control_slat", 0.05),
        ("control_elevator", -0.04),
        ("control_rudder", 0.08),
    ] {
        inputs.insert(name.into(), array(&[value]));
    }
    if control_geometry {
        for (surface, name, hinge, gain) in controls() {
            inputs.insert(format!("{surface}_{name}_hinge"), array(&hinge));
            inputs.insert(format!("{surface}_{name}_gain"), array(&[gain]));
        }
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
    discipline: &VlmDiscipline,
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

const HINGE_OUTPUTS: &str = "CL,Fz,My,Ch_flap,Ch_aileron,Ch_slat,Ch_elevator,Ch_rudder,\
                             hinge_moment_flap,hinge_moment_rudder";

#[tokio::test]
async fn hinge_moments_are_outputs_with_exact_partials() {
    let discipline = configured(&configuration(&[("outputs", HINGE_OUTPUTS.into())]));
    let inputs = inputs(false);
    let outputs = discipline.compute(&inputs).await.unwrap();
    assert_eq!(outputs.len(), 10);
    let scale = 1500.0 * 6.0 * 1.1;
    for name in ["flap", "rudder"] {
        let coefficient = outputs[&format!("Ch_{name}")][0];
        let moment = outputs[&format!("hinge_moment_{name}")][0];
        assert!(coefficient.abs() > 1e-5, "Ch_{name} = {coefficient}");
        assert!((moment - scale * coefficient).abs() < 1e-9 * moment.abs());
    }
    let meta = discipline.registry().var_meta();
    let units = |name: &str| meta.iter().find(|m| m.name == name).unwrap().units.clone();
    assert_eq!(units("Ch_flap"), "");
    assert_eq!(units("hinge_moment_flap"), "N*m");

    let partials = discipline.compute_partials(&inputs).await.unwrap();
    // Every output against three node arrays and eighteen scalars.
    assert_eq!(partials.len(), 10 * 21);
    assert_eq!(
        partials,
        discipline.compute_partials(&inputs).await.unwrap()
    );
    assert_partials_match(&discipline, &inputs, &partials, 1e-6, 0.0, &[]).await;

    // A dimensional hinge moment needs no coefficient selected alongside it.
    let alone = configured(&configuration(&[("outputs", "hinge_moment_flap".into())]));
    let values = alone.compute(&inputs).await.unwrap();
    assert_eq!(values.len(), 1);
    assert_eq!(values["hinge_moment_flap"], outputs["hinge_moment_flap"]);
    let alone_partials = alone.compute_partials(&inputs).await.unwrap();
    assert_eq!(alone_partials.len(), 21);
    for (key, values) in &alone_partials {
        for (a, b) in values.iter().zip(partials[key].iter()) {
            assert!((a - b).abs() <= 1e-12 * b.abs().max(1.0), "{key:?}");
        }
    }

    // The selective path reports the same coefficients.
    let selective = configured(&configuration(&[(
        "analysis_outputs",
        "Ch_flap,Ch_rudder,CL".into(),
    )]));
    for (name, value) in selective.compute(&inputs).await.unwrap() {
        assert!((value[0] - outputs[&name][0]).abs() < 1e-12, "{name}");
    }
}

#[tokio::test]
async fn control_hinge_lines_and_gains_are_inputs_with_exact_partials() {
    let outputs = "CL,CD,CY,Cl,Cm,Cn,Fx,Fy,Fz,Mx,My,Mz,CDi_near,CL_far,CY_far,CDi,e,\
                   Ch_flap,Ch_aileron,Ch_elevator,hinge_moment_slat";
    let discipline = configured(&configuration(&[
        ("outputs", outputs.into()),
        ("control_geometry_inputs", true.into()),
    ]));
    let meta = discipline.registry().var_meta();
    let shape = |name: &str| meta.iter().find(|m| m.name == name).unwrap().shape.clone();
    assert_eq!(shape("Wing_flap_hinge"), [5]);
    assert_eq!(shape("Tail_flap_hinge"), [4]);
    assert_eq!(shape("Fin_rudder_gain"), [1]);

    let inputs = inputs(true);
    let partials = discipline.compute_partials(&inputs).await.unwrap();
    // Twenty-one inputs as before, and a hinge line and a gain per control.
    assert_eq!(partials.len(), 21 * (21 + 12));
    assert_partials_match(&discipline, &inputs, &partials, 1e-6, 0.0, &[]).await;

    // The inputs supersede the option's own values: at those values the
    // results are those of the discipline without the option.
    let plain = configured(&configuration(&[("outputs", outputs.into())]));
    let reference = plain.compute(&self::inputs(false)).await.unwrap();
    for (name, value) in discipline.compute(&inputs).await.unwrap() {
        assert_eq!(value, reference[&name], "{name}");
    }
    // And a changed gain is honored.
    let mut doubled = inputs.clone();
    doubled.insert("Wing_flap_gain".into(), array(&[2.0]));
    let changed = discipline.compute(&doubled).await.unwrap();
    assert!((changed["CL"][0] - reference["CL"][0]).abs() > 1e-3);

    // Fixing them leaves neither the partials nor the adjoint work behind.
    let fixed: Vec<String> = controls()
        .iter()
        .flat_map(|(surface, name, _, _)| {
            [
                format!("{surface}_{name}_hinge"),
                format!("{surface}_{name}_gain"),
            ]
        })
        .collect();
    let held = configured(&configuration(&[
        ("outputs", outputs.into()),
        ("control_geometry_inputs", true.into()),
        ("fixed_inputs", json!(fixed)),
    ]));
    let held_partials = held.compute_partials(&inputs).await.unwrap();
    assert_eq!(held_partials.len(), 21 * 21);
    for (key, values) in &held_partials {
        for (a, b) in values.iter().zip(partials[key].iter()) {
            assert!((a - b).abs() <= 1e-10 * b.abs().max(1.0), "{key:?}");
        }
    }
}

#[tokio::test]
async fn an_invalid_hinge_or_a_missing_control_input_is_rejected() {
    let discipline = configured(&configuration(&[("control_geometry_inputs", true.into())]));
    let mut inputs = inputs(true);
    inputs.insert("Wing_flap_hinge".into(), array(&[1.6, 1.6, 9.0, 1.6, 1.6]));
    assert!(discipline.compute(&inputs).await.is_err());
    inputs.remove("Wing_flap_hinge");
    assert!(discipline.compute(&inputs).await.is_err());
    inputs.insert("Wing_flap_hinge".into(), array(&[1.6, 1.6]));
    assert!(discipline.compute(&inputs).await.is_err());
}

fn trimmed_configuration(extra: &[(&str, Value)]) -> HashMap<String, Value> {
    let mut configuration = configuration(&[
        (
            "trim",
            json!({"enabled": true, "variables": ["alpha", "control_elevator"],
                "balances": [{"quantity": "Fz", "scale": 1000.0}, {"quantity": "Cm"}],
                "initial_guess": {"alpha": 0.03, "control_elevator": 0.0},
                "bounds": {"alpha": [-0.3, 0.3], "control_elevator": [-0.5, 0.5]},
                "variable_scales": {"alpha": 0.1, "control_elevator": 0.2}}),
        ),
        (
            "outputs",
            "CL,CD,Fz,My,CDi,e,Ch_elevator,Ch_flap,hinge_moment_elevator".into(),
        ),
    ]);
    for (key, value) in extra {
        configuration.insert((*key).into(), value.clone());
    }
    configuration
}

fn trimmed_inputs(control_geometry: bool) -> ArrayMap {
    let mut inputs = inputs(control_geometry);
    inputs.remove("alpha");
    inputs.remove("control_elevator");
    inputs.insert("trim_target_Fz".into(), array(&[3200.0]));
    inputs.insert("trim_target_Cm".into(), array(&[0.0]));
    for name in ["Fx", "Fy", "Fz", "Mx", "My", "Mz"] {
        inputs.insert(format!("external_{name}"), array(&[0.0]));
    }
    inputs
}

#[tokio::test]
async fn hinge_moments_and_control_geometry_carry_the_trim_response() {
    let discipline = configured(&trimmed_configuration(&[(
        "control_geometry_inputs",
        true.into(),
    )]));
    let inputs = trimmed_inputs(true);
    let outputs = discipline.compute(&inputs).await.unwrap();
    // Nine functions and the two solved states.
    assert_eq!(outputs.len(), 11);
    assert!((outputs["Fz"][0] - 3200.0).abs() < 1e-6);
    assert!(!outputs.contains_key("Cm"));
    let partials = discipline.compute_partials(&inputs).await.unwrap();
    assert!(partials.contains_key(&("alpha".into(), "Tail_elevator_hinge".into())));
    assert!(partials.contains_key(&("Ch_elevator".into(), "trim_target_Fz".into())));
    // The re-converged differences carry the Newton tolerance, hence the
    // looser bound than at a prescribed operating condition.
    assert_partials_match(&discipline, &inputs, &partials, 2e-5, 1e-6, &[]).await;

    // Without the control-geometry inputs the totals are unchanged.
    let plain = configured(&trimmed_configuration(&[]));
    let reference = plain
        .compute_partials(&trimmed_inputs(false))
        .await
        .unwrap();
    for (key, values) in &reference {
        for (a, b) in values.iter().zip(partials[key].iter()) {
            assert!((a - b).abs() <= 1e-9 * b.abs().max(1.0), "{key:?}");
        }
    }
}

#[tokio::test]
async fn the_selective_path_takes_hinge_moments_and_control_geometry() {
    let gradients = json!({
        "CL": ["alpha", "Wing", "Wing_flap_hinge", "Wing_flap_gain", "Tail_elevator_gain"],
        "CDi": ["Wing_aileron_hinge", "Fin_rudder_gain", "control_flap"],
        "Ch_flap": ["alpha", "beta", "mach", "Wing", "Tail", "control_flap",
                    "Wing_flap_hinge", "Tail_flap_hinge", "Wing_flap_gain", "reference_chord"],
        "Ch_rudder": ["Fin", "Fin_rudder_hinge", "yaw_rate"],
    });
    let discipline = configured(&configuration(&[
        ("analysis_outputs", "CL,Ch_flap".into()),
        ("analysis_gradients", gradients),
        ("control_geometry_inputs", true.into()),
    ]));
    let inputs = inputs(true);
    let outputs = discipline.compute(&inputs).await.unwrap();
    // The two requested, and the two a gradient names.
    assert_eq!(outputs.len(), 4);
    let partials = discipline.compute_partials(&inputs).await.unwrap();
    assert_eq!(partials.len(), 5 + 3 + 10 + 3);
    assert_partials_match(&discipline, &inputs, &partials, 1e-6, 0.0, &[]).await;
}

#[tokio::test]
async fn half_wing_analysis_takes_hinge_moments_and_control_geometry() {
    let controls = json!([
        {"surface": "Wing", "name": "flap", "span_start": 0, "span_end": 2,
         "hinge": [1.6, 1.65, 1.7, 1.75, 1.8], "gain": 0.8},
        {"surface": "Wing", "name": "slat", "span_start": 1, "span_end": 4,
         "hinge": 0.7, "leading_edge": true}
    ]);
    let gradients = json!({
        "CL": ["alpha", "Wing", "Wing_flap_hinge", "Wing_flap_gain"],
        "Ch_flap": ["alpha", "mach", "pitch_rate", "Wing", "control_flap", "control_slat",
                    "Wing_flap_hinge", "Wing_slat_hinge", "Wing_slat_gain"],
    });
    let base: HashMap<String, Value> = HashMap::from([
        ("surface_names".into(), json!(["Wing"])),
        ("surface_nx".into(), json!([3])),
        ("surface_ny".into(), json!([4])),
        ("surface_y_duplicated".into(), json!([true])),
        ("controls".into(), controls),
        ("control_geometry_inputs".into(), true.into()),
        ("analysis_outputs".into(), "CL,Ch_flap,Ch_slat".into()),
        ("analysis_gradients".into(), gradients),
    ]);
    let mut half = base.clone();
    half.insert("analysis_mode".into(), "half_wing".into());
    let (full, half) = (configured(&base), configured(&half));

    let mut inputs: ArrayMap = HashMap::new();
    inputs.insert("Wing".into(), cambered_nodes(3, 4, 0.0, 1.0, 3.0, 0.0));
    for (name, value) in [
        ("reference_area", 5.1),
        ("reference_chord", 0.85),
        ("reference_span", 6.0),
        ("moment_ref_x", 0.3),
        ("moment_ref_y", 0.0),
        ("moment_ref_z", -0.02),
        ("alpha", 0.07),
        ("beta", 0.0),
        ("mach", 0.3),
        ("dynamic_pressure", 1500.0),
        ("roll_rate", 0.0),
        ("pitch_rate", 0.004),
        ("yaw_rate", 0.0),
        ("control_flap", 0.1),
        ("control_slat", 0.04),
        ("Wing_flap_gain", 0.8),
        ("Wing_slat_gain", 1.0),
    ] {
        inputs.insert(name.into(), array(&[value]));
    }
    inputs.insert(
        "Wing_flap_hinge".into(),
        array(&[1.6, 1.65, 1.7, 1.75, 1.8]),
    );
    inputs.insert("Wing_slat_hinge".into(), array(&[0.7; 5]));

    let expected = full.compute(&inputs).await.unwrap();
    for (name, value) in half.compute(&inputs).await.unwrap() {
        assert!((value[0] - expected[&name][0]).abs() < 1e-11, "{name}");
    }
    let partials = half.compute_partials(&inputs).await.unwrap();
    let reference = full.compute_partials(&inputs).await.unwrap();
    assert_eq!(partials.len(), 13);
    for (key, values) in &partials {
        // The half-wing node gradient folds the mirror differently on the
        // root row; every other entry agrees with full mode.
        if key.1 == "Wing" {
            continue;
        }
        for (a, b) in values.iter().zip(reference[key].iter()) {
            assert!(
                (a - b).abs() <= 1e-9 * b.abs().max(1.0),
                "{key:?}: {a} != {b}"
            );
        }
    }
    // Differences that keep the flow symmetric: every declared input but the
    // lateral ones the half-wing system cannot take.
    assert_partials_match(
        &half,
        &inputs,
        &partials,
        1e-6,
        0.0,
        &["beta", "roll_rate", "yaw_rate", "Wing"],
    )
    .await;
}

#[test]
fn hinge_outputs_and_control_geometry_are_validated() {
    let build = |extra: &[(&str, Value)]| {
        let mut discipline = VlmDiscipline::default();
        discipline.initialize().unwrap();
        discipline.set_options(&configuration(extra))?;
        discipline.setup()?;
        Ok::<_, philote_mdo::PhiloteError>(discipline)
    };
    // A hinge moment must name a declared control; the check waits for setup
    // because the controls may be configured by a later request.
    for outputs in ["Ch_spoiler", "hinge_moment_spoiler"] {
        let error = build(&[("outputs", outputs.into())]).unwrap_err();
        assert!(error.to_string().contains("unknown control"), "{error}");
    }
    let error = build(&[("analysis_outputs", "Ch_spoiler".into())]).unwrap_err();
    assert!(error.to_string().contains("unknown control"), "{error}");
    for outputs in ["Ch_", "hinge_moment_", "Ch"] {
        let mut discipline = VlmDiscipline::default();
        discipline.initialize().unwrap();
        assert!(
            discipline
                .set_options(&configuration(&[("outputs", outputs.into())]))
                .is_err(),
            "{outputs}"
        );
    }
    // A control-geometry input exists only with the option on.
    let error = build(&[("analysis_gradients", json!({"CL": ["Wing_flap_gain"]}))]).unwrap_err();
    assert!(
        error.to_string().contains("unknown analysis input"),
        "{error}"
    );
    // The option shapes the registry, so it cannot change after setup.
    let mut discipline = build(&[]).unwrap();
    assert!(
        discipline
            .set_options(&HashMap::from([(
                "control_geometry_inputs".to_string(),
                Value::from(true)
            )]))
            .is_err()
    );
    assert!(
        discipline
            .set_options(&HashMap::from([(
                "control_geometry_inputs".to_string(),
                Value::from("maybe")
            )]))
            .is_err()
    );
}
