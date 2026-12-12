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

//! Bora profile drag through the VLM discipline: the strip arrays that carry
//! it and the `CDp` total, with every partial checked against differences of
//! the discipline's own `compute`, which re-matches every strip's profile.

#![cfg(all(feature = "philote", feature = "bora"))]

use std::collections::HashMap;

use ndarray::{ArrayD, IxDyn};
use philote_mdo::traits::{Discipline, ExplicitDiscipline};
use philote_mdo::{ArrayMap, PartialMap};
use serde_json::{Value, json};
use zephyr_vlm::philote::VlmDiscipline;

const RATES: [&str; 3] = ["roll_rate", "pitch_rate", "yaw_rate"];

fn array(values: &[f64]) -> ArrayD<f64> {
    ArrayD::from_shape_vec(IxDyn(&[values.len()]), values.to_vec()).unwrap()
}

fn started(extra: &[(&str, Value)]) -> VlmDiscipline {
    let mut configuration: HashMap<String, Value> = HashMap::from([
        ("surface_names".into(), json!(["Wing"])),
        ("surface_nx".into(), json!([2])),
        ("surface_ny".into(), json!([3])),
        ("surface_y_duplicated".into(), json!([true])),
        (
            "controls".into(),
            json!([{"surface": "Wing", "name": "flap", "span_start": 0, "span_end": 2,
                    "hinge": [1.3, 1.35, 1.4, 1.45]}]),
        ),
        ("strip_loads".into(), true.into()),
        ("outputs".into(), "CL,CD".into()),
        // The profile drag is defined at zero angular rates only.
        ("fixed_inputs".into(), RATES.join(",").into()),
        (
            "profile_drag".into(),
            json!({"model_size": "xxsmall", "airfoil": {"n_crit": 8.0}}),
        ),
    ]);
    for (key, value) in extra {
        configuration.insert((*key).into(), value.clone());
    }
    let mut discipline = VlmDiscipline::default();
    discipline.initialize().unwrap();
    discipline.set_options(&configuration).unwrap();
    discipline
}

fn configured(extra: &[(&str, Value)]) -> VlmDiscipline {
    let mut discipline = started(extra);
    discipline.setup().unwrap();
    discipline.setup_partials().unwrap();
    discipline
}

fn inputs(control_geometry: bool) -> ArrayMap {
    let mut nodes = Vec::new();
    for i in 0..=2 {
        for j in 0..=3 {
            let (xi, eta) = (i as f64 / 2.0, j as f64 / 3.0);
            nodes.push(0.2 * eta + (1.0 - 0.3 * eta) * xi);
            nodes.push(3.0 * eta);
            nodes.push(0.05 * eta * eta + 0.02 * xi * eta);
        }
    }
    let mut inputs: ArrayMap = HashMap::from([("Wing".to_string(), array(&nodes))]);
    for (name, value) in [
        ("reference_area", 5.1),
        ("reference_chord", 0.85),
        ("reference_span", 6.0),
        ("moment_ref_x", 0.3),
        ("moment_ref_y", 0.05),
        ("moment_ref_z", -0.02),
        ("alpha", 0.07),
        ("beta", 0.02),
        ("mach", 0.2),
        ("dynamic_pressure", 750.0),
        ("roll_rate", 0.0),
        ("pitch_rate", 0.0),
        ("yaw_rate", 0.0),
        ("control_flap", 0.05),
        ("airspeed", 35.0),
        ("kinematic_viscosity", 1.5e-5),
    ] {
        inputs.insert(name.into(), array(&[value]));
    }
    if control_geometry {
        inputs.insert("Wing_flap_hinge".into(), array(&[1.3, 1.35, 1.4, 1.45]));
        inputs.insert("Wing_flap_gain".into(), array(&[1.0]));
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
            // Relative for the viscosity, whose size is far below one.
            let size = values.as_slice().unwrap()[index].abs();
            let step = 1e-6
                * if name == "kinematic_viscosity" {
                    size
                } else {
                    size.max(1.0)
                };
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

#[tokio::test]
async fn profile_drag_joins_the_strip_loads_and_totals_to_cdp() {
    let discipline = configured(&[]);
    let inputs = inputs(false);
    let outputs = discipline.compute(&inputs).await.unwrap();
    let inviscid = configured(&[("profile_drag", Value::Null)])
        .compute(&{
            let mut inputs = inputs.clone();
            inputs.remove("airspeed");
            inputs.remove("kinematic_viscosity");
            inputs
        })
        .await
        .unwrap();
    assert!(!inviscid.contains_key("CDp"));
    // A profile drag coefficient of an attached section, on a wing whose
    // planform is close to its reference area.
    let cdp = outputs["CDp"][0];
    assert!((0.003..0.03).contains(&cdp), "{cdp}");
    // The one-way correction leaves the lattice's own coefficients alone.
    assert_eq!(outputs["CD"][0], inviscid["CD"][0]);
    // Every strip gains a force along the freestream, which the total is.
    let (sin, cos) = 0.07_f64.sin_cos();
    let mut total = 0.0;
    for name in ["Wing_strip_force", "Wing_mirror_strip_force"] {
        for (with, without) in outputs[name]
            .as_slice()
            .unwrap()
            .chunks_exact(3)
            .zip(inviscid[name].as_slice().unwrap().chunks_exact(3))
        {
            let along = (with[0] - without[0]) * cos + (with[2] - without[2]) * sin;
            assert!(along > 0.0, "{name}");
            total += along;
        }
    }
    assert!((total / (750.0 * 5.1) - cdp).abs() < 1e-12);

    let meta = discipline.registry().var_meta();
    for (name, units) in [
        ("airspeed", "m/s"),
        ("kinematic_viscosity", "m**2/s"),
        ("CDp", ""),
    ] {
        assert_eq!(meta.iter().find(|m| m.name == name).unwrap().units, units);
    }
}

#[tokio::test]
async fn profile_drag_has_exact_partials_in_every_input() {
    let discipline = configured(&[("control_geometry_inputs", true.into())]);
    let inputs = inputs(true);
    let partials = discipline.compute_partials(&inputs).await.unwrap();
    for input in [
        "Wing",
        "alpha",
        "airspeed",
        "kinematic_viscosity",
        "Wing_flap_hinge",
    ] {
        for output in ["CDp", "Wing_strip_force", "Wing_mirror_strip_moment"] {
            assert!(
                partials.contains_key(&(output.into(), input.into())),
                "{output} by {input}"
            );
        }
    }
    // The lattice's coefficients do not see the profile drag's inputs.
    assert!(!partials.contains_key(&("CL".into(), "airspeed".into())));
    assert!(partials[&("CDp".to_string(), "airspeed".to_string())][0] < 0.0);
    assert_partials_match(&discipline, &inputs, &partials, 5e-6, 1e-8, &RATES).await;
}

#[tokio::test]
async fn profile_drag_carries_the_trim_response() {
    let trim = json!({"enabled": true, "variables": ["alpha"],
        "balances": [{"quantity": "CL"}],
        "initial_guess": {"alpha": 0.03}, "bounds": {"alpha": [-0.3, 0.3]}});
    let discipline = configured(&[
        ("trim", trim),
        (
            "declared_partials",
            json!({
                "CDp": ["trim_target_CL", "mach", "airspeed", "control_flap", "reference_area"],
                "Wing_strip_force": ["trim_target_CL", "kinematic_viscosity"],
            }),
        ),
    ]);
    let mut inputs = inputs(false);
    inputs.remove("alpha");
    inputs.insert("trim_target_CL".into(), array(&[0.45]));
    let outputs = discipline.compute(&inputs).await.unwrap();
    assert!((outputs["CL"][0] - 0.45).abs() < 1e-9);
    let partials = discipline.compute_partials(&inputs).await.unwrap();
    assert_eq!(partials.len(), 7);
    // More lift, more profile drag.
    assert!(partials[&("CDp".to_string(), "trim_target_CL".to_string())][0] > 0.0);
    let skip = ["Wing", "roll_rate", "pitch_rate", "yaw_rate"];
    assert_partials_match(&discipline, &inputs, &partials, 2e-5, 1e-8, &skip).await;
}

#[tokio::test]
async fn profile_drag_options_and_conditions_are_validated() {
    // It acts on the strip loads.
    let error = started(&[("strip_loads", false.into())])
        .setup()
        .unwrap_err();
    assert!(error.to_string().contains("strip_loads"), "{error}");
    let error = started(&[(
        "profile_drag",
        json!({"model_size": "xxsmall", "airfoils": {"Tail": {}}}),
    )])
    .setup()
    .unwrap_err();
    assert!(error.to_string().contains("'Tail'"), "{error}");

    let mut discipline = configured(&[]);
    for value in [
        json!(true),
        json!({"model_size": "enormous"}),
        json!({"lift_mapping": "guessed"}),
        json!({"minimum_confidence": 2.0}),
        json!({"minimum_confidence": "high"}),
        json!({"enabled": "yes"}),
        json!({"airfoil": []}),
        json!({"airfoil": {"upper_weights": [0.1, 0.2]}}),
        json!({"airfoil": {"upper_weights": [0, 0, 0, 0, 0, 0, 0, "x"]}}),
        json!({"airfoil": {"camber": 0.02}}),
        json!({"airfoils": [1]}),
        json!({"reynolds": 1e6}),
    ] {
        let options = HashMap::from([("profile_drag".to_owned(), value.clone())]);
        assert!(discipline.set_options(&options).is_err(), "{value}");
    }
    // The settings may change after setup; turning the option off may not.
    let retuned = json!({"model_size": "xxsmall", "lift_mapping": "linear",
        "minimum_confidence": 0.0,
        "airfoils": {"Wing": {"leading_edge_weight": 0.02, "te_thickness": 0.002,
                              "xtr_upper": 0.3, "xtr_lower": 0.5,
                              "upper_weights": [0.18, 0.2, 0.2, 0.2, 0.2, 0.2, 0.2, 0.18],
                              "lower_weights": [-0.15, -0.1, -0.1, -0.1, -0.1, -0.1, -0.1, -0.1]}}});
    discipline
        .set_options(&HashMap::from([("profile_drag".to_owned(), retuned)]))
        .unwrap();
    let inputs = inputs(false);
    assert!(discipline.compute(&inputs).await.unwrap()["CDp"][0] > 0.0);
    for value in [Value::Null, json!({"enabled": false})] {
        let error = discipline
            .set_options(&HashMap::from([("profile_drag".to_owned(), value)]))
            .unwrap_err();
        assert!(error.to_string().contains("before setup"), "{error}");
    }
    assert!(format!("{discipline:?}").contains("xxsmall"));

    // Angular rates, an unphysical speed and a missing input are refused.
    for (name, value) in [
        ("pitch_rate", 0.01),
        ("airspeed", 0.0),
        ("kinematic_viscosity", -1.0),
    ] {
        let mut bad = inputs.clone();
        bad.insert(name.into(), array(&[value]));
        assert!(discipline.compute(&bad).await.is_err(), "{name}");
        assert!(discipline.compute_partials(&bad).await.is_err(), "{name}");
    }
    let mut missing = inputs.clone();
    missing.remove("airspeed");
    assert!(discipline.compute(&missing).await.is_err());
}
