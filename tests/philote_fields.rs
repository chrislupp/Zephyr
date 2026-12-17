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

//! The field outputs of the VLM discipline: strip loads with their exact
//! partials, the panel arrays on both evaluation paths, and image planes.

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

fn started(configuration: &HashMap<String, Value>) -> VlmDiscipline {
    let mut discipline = VlmDiscipline::default();
    discipline.initialize().unwrap();
    discipline.set_options(configuration).unwrap();
    discipline
}

fn configured(configuration: &HashMap<String, Value>) -> VlmDiscipline {
    let mut discipline = started(configuration);
    discipline.setup().unwrap();
    discipline.setup_partials().unwrap();
    discipline
}

fn cambered_nodes(nx: usize, ny: usize, x0: f64, chord: f64, span: f64, z0: f64) -> Vec<f64> {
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
    nodes
}

/// A mirrored wing with a flap and an aileron, and a centreline fin with a
/// rudder: mirrored and unmirrored strips, symmetric and antisymmetric
/// controls.
fn configuration(extra: &[(&str, Value)]) -> HashMap<String, Value> {
    let controls = json!([
        {"surface": "Wing", "name": "flap", "span_start": 0, "span_end": 2,
         "hinge": [1.6, 1.65, 1.7, 1.75, 1.8], "gain": 0.9},
        {"surface": "Wing", "name": "aileron", "span_start": 2, "span_end": 4,
         "hinge": [2.1, 2.15, 2.2, 2.3, 2.4], "duplicate_sign": -1.0},
        {"surface": "Fin", "name": "rudder", "span_start": 0, "span_end": 2,
         "hinge": [1.3, 1.35, 1.4]}
    ]);
    let mut configuration: HashMap<String, Value> = HashMap::from([
        ("surface_names".into(), json!(["Wing", "Fin"])),
        ("surface_nx".into(), json!([3, 2])),
        ("surface_ny".into(), json!([4, 2])),
        ("surface_y_duplicated".into(), json!([true, false])),
        ("surface_component_index".into(), json!([0, 1])),
        ("controls".into(), controls),
    ]);
    for (key, value) in extra {
        configuration.insert((*key).into(), value.clone());
    }
    configuration
}

fn fin_nodes() -> Vec<f64> {
    // A vertical fin: the half-wing shape stood on end.
    cambered_nodes(2, 2, 3.4, 0.7, 1.0, 0.0)
        .chunks_exact(3)
        .flat_map(|node| [node[0], 0.1 * node[2], 0.3 + node[1]])
        .collect()
}

fn inputs(control_geometry: bool) -> ArrayMap {
    let mut inputs: ArrayMap = HashMap::new();
    inputs.insert(
        "Wing".into(),
        array(&cambered_nodes(3, 4, 0.0, 1.0, 3.0, 0.0)),
    );
    inputs.insert("Fin".into(), array(&fin_nodes()));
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
        ("control_rudder", 0.08),
    ] {
        inputs.insert(name.into(), array(&[value]));
    }
    if control_geometry {
        for (name, hinge, gain) in [
            ("Wing_flap", vec![1.6, 1.65, 1.7, 1.75, 1.8], 0.9),
            ("Wing_aileron", vec![2.1, 2.15, 2.2, 2.3, 2.4], 1.0),
            ("Fin_rudder", vec![1.3, 1.35, 1.4], 1.0),
        ] {
            inputs.insert(format!("{name}_hinge"), array(&hinge));
            inputs.insert(format!("{name}_gain"), array(&[gain]));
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

/// The quarter-chord point of each strip of a surface's node array.
fn strip_points(nodes: &[f64], nx: usize, ny: usize) -> Vec<[f64; 3]> {
    let node = |i: usize, j: usize, axis: usize| nodes[3 * (i * (ny + 1) + j) + axis];
    (0..ny)
        .map(|j| {
            std::array::from_fn(|axis| {
                0.375 * (node(0, j, axis) + node(0, j + 1, axis))
                    + 0.125 * (node(nx, j, axis) + node(nx, j + 1, axis))
            })
        })
        .collect()
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

#[tokio::test]
async fn strip_loads_resolve_the_total_force_and_moment() {
    let discipline = configured(&configuration(&[
        ("strip_loads", true.into()),
        ("outputs", "CL,Fx,Fy,Fz,Mx,My,Mz".into()),
    ]));
    let inputs = inputs(false);
    let outputs = discipline.compute(&inputs).await.unwrap();

    let meta = discipline.registry().var_meta();
    for (name, length, units) in [
        ("Wing_strip_force", 12, "N"),
        ("Wing_strip_moment", 12, "N*m"),
        ("Wing_mirror_strip_force", 12, "N"),
        ("Wing_mirror_strip_moment", 12, "N*m"),
        ("Fin_strip_force", 6, "N"),
        ("Fin_strip_moment", 6, "N*m"),
    ] {
        let variable = meta.iter().find(|m| m.name == name).unwrap();
        assert_eq!(variable.shape, vec![length as i64], "{name}");
        assert_eq!(variable.units, units, "{name}");
        assert_eq!(outputs[name].len(), length, "{name}");
    }
    assert!(!outputs.contains_key("Fin_mirror_strip_force"));

    // Summed over every strip, and carried to the reference point, the strip
    // loads are the discipline's own totals.
    let reference = [0.3, 0.05, -0.02];
    let wing = strip_points(inputs["Wing"].as_slice().unwrap(), 3, 4);
    let mirror: Vec<[f64; 3]> = wing.iter().map(|p| [p[0], -p[1], p[2]]).collect();
    let fin = strip_points(inputs["Fin"].as_slice().unwrap(), 2, 2);
    let (mut force, mut moment) = ([0.0; 3], [0.0; 3]);
    for (stem, points) in [("Wing", wing), ("Wing_mirror", mirror), ("Fin", fin)] {
        let forces = &outputs[&format!("{stem}_strip_force")];
        let moments = &outputs[&format!("{stem}_strip_moment")];
        for (strip, point) in points.iter().enumerate() {
            let f: [f64; 3] = std::array::from_fn(|axis| forces[3 * strip + axis]);
            let arm: [f64; 3] = std::array::from_fn(|axis| point[axis] - reference[axis]);
            let transported = cross(arm, f);
            for axis in 0..3 {
                force[axis] += f[axis];
                moment[axis] += moments[3 * strip + axis] + transported[axis];
            }
        }
    }
    for (axis, (f, m)) in [("Fx", "Mx"), ("Fy", "My"), ("Fz", "Mz")]
        .iter()
        .enumerate()
    {
        assert!(
            (force[axis] - outputs[*f][0]).abs() < 1e-9 * outputs["Fz"][0].abs(),
            "{f}: {} != {}",
            force[axis],
            outputs[*f][0]
        );
        assert!(
            (moment[axis] - outputs[*m][0]).abs() < 1e-9 * outputs["Fz"][0].abs(),
            "{m}: {} != {}",
            moment[axis],
            outputs[*m][0]
        );
    }
}

#[tokio::test]
async fn strip_loads_have_exact_partials_in_every_input() {
    let discipline = configured(&configuration(&[
        ("strip_loads", true.into()),
        ("control_geometry_inputs", true.into()),
        ("outputs", "CL".into()),
    ]));
    let inputs = inputs(true);
    let partials = discipline.compute_partials(&inputs).await.unwrap();
    // Six strip arrays and CL, by the two node arrays, the sixteen scalars and
    // the six control-geometry inputs; the reference lengths reach no strip
    // load, but the declaration is of the pair, not of its value.
    for output in [
        "Wing_strip_force",
        "Wing_mirror_strip_moment",
        "Fin_strip_moment",
    ] {
        for input in [
            "Wing",
            "Fin",
            "alpha",
            "mach",
            "control_aileron",
            "Wing_flap_hinge",
        ] {
            assert!(
                partials.contains_key(&(output.into(), input.into())),
                "{output} by {input}"
            );
        }
    }
    assert_eq!(
        partials[&("Wing_strip_force".into(), "Wing".into())].len(),
        12 * 60
    );
    assert_partials_match(&discipline, &inputs, &partials, 2e-6, 1e-7, &[]).await;
}

#[tokio::test]
async fn strip_loads_honor_fixed_inputs() {
    let discipline = configured(&configuration(&[
        ("strip_loads", true.into()),
        ("outputs", "CL".into()),
        ("fixed_inputs", "Wing,Fin,mach,control_rudder".into()),
    ]));
    let inputs = inputs(false);
    let partials = discipline.compute_partials(&inputs).await.unwrap();
    assert!(
        partials
            .keys()
            .all(|(_, input)| !["Wing", "Fin", "mach", "control_rudder"].contains(&input.as_str()))
    );
    assert!(partials.contains_key(&("Fin_strip_force".into(), "beta".into())));
    assert_partials_match(
        &discipline,
        &inputs,
        &partials,
        2e-6,
        1e-7,
        &["Wing", "Fin", "mach", "control_rudder"],
    )
    .await;
}

#[tokio::test]
async fn strip_loads_carry_the_trim_response() {
    let trim = json!({"enabled": true, "variables": ["alpha"],
        "balances": [{"quantity": "Fz", "scale": 1000.0}],
        "initial_guess": {"alpha": 0.03}, "bounds": {"alpha": [-0.3, 0.3]},
        "variable_scales": {"alpha": 0.1}});
    let discipline = configured(&configuration(&[
        ("strip_loads", true.into()),
        ("control_geometry_inputs", true.into()),
        ("trim", trim),
        ("outputs", "CL,Fz".into()),
    ]));
    let mut inputs = inputs(true);
    inputs.remove("alpha");
    inputs.insert("trim_target_Fz".into(), array(&[3200.0]));
    for name in ["Fx", "Fy", "Fz", "Mx", "My", "Mz"] {
        inputs.insert(format!("external_{name}"), array(&[0.0]));
    }
    let outputs = discipline.compute(&inputs).await.unwrap();
    assert!((outputs["Fz"][0] - 3200.0).abs() < 1e-6);
    // The strips carry the trimmed lift.
    let lift: f64 = ["Wing", "Wing_mirror", "Fin"]
        .iter()
        .flat_map(|stem| {
            outputs[&format!("{stem}_strip_force")]
                .iter()
                .skip(2)
                .step_by(3)
        })
        .sum();
    assert!((lift - 3200.0).abs() < 1e-6, "{lift}");

    let partials = discipline.compute_partials(&inputs).await.unwrap();
    assert!(partials.contains_key(&("Wing_strip_force".into(), "trim_target_Fz".into())));
    assert!(!partials.contains_key(&("Wing_strip_force".into(), "alpha".into())));
    assert_partials_match(&discipline, &inputs, &partials, 2e-5, 1e-5, &[]).await;
}

#[test]
fn strip_loads_are_fixed_at_setup_and_refuse_what_they_cannot_represent() {
    let mut discipline = configured(&configuration(&[("strip_loads", true.into())]));
    discipline
        .set_options(&HashMap::from([("strip_loads".into(), true.into())]))
        .unwrap();
    let error = discipline
        .set_options(&HashMap::from([("strip_loads".into(), false.into())]))
        .unwrap_err();
    assert!(error.to_string().contains("before setup"), "{error}");
    assert!(
        discipline
            .set_options(&HashMap::from([("strip_loads".into(), "maybe".into())]))
            .is_err()
    );

    let error = started(&configuration(&[
        ("strip_loads", true.into()),
        ("analysis_outputs", "CL".into()),
    ]))
    .setup()
    .unwrap_err();
    assert!(error.to_string().contains("strip_loads"), "{error}");

    let error = started(&configuration(&[
        ("strip_loads", true.into()),
        ("y_symmetry", "symmetric".into()),
        ("fixed_inputs", "Wing,Fin".into()),
    ]))
    .setup()
    .unwrap_err();
    assert!(error.to_string().contains("image planes"), "{error}");

    // A surface whose name would collide with a strip array is refused.
    let mut clash = configuration(&[("strip_loads", true.into())]);
    clash.insert("surface_names".into(), json!(["Wing", "Wing_strip_force"]));
    clash.insert("controls".into(), json!([]));
    assert!(started(&clash).setup().is_err());
}

// ============================================================================
// Panel arrays
// ============================================================================

const PANEL_ARRAYS: [&str; 4] = [
    "circulation",
    "span_loading",
    "induced_velocity",
    "coefficients",
];

#[tokio::test]
async fn panel_outputs_add_induced_velocity_and_surface_coefficients() {
    let discipline = configured(&configuration(&[("panel_outputs", true.into())]));
    let inputs = inputs(false);
    let outputs = discipline.compute(&inputs).await.unwrap();
    let meta = discipline.registry().var_meta();
    for (name, length, units) in [
        ("Wing_circulation", 12, "m"),
        ("Wing_span_loading", 4, "m"),
        ("Wing_induced_velocity", 36, ""),
        ("Wing_coefficients", 6, ""),
        ("Fin_induced_velocity", 12, ""),
        ("Fin_coefficients", 6, ""),
    ] {
        let variable = meta.iter().find(|m| m.name == name).unwrap();
        assert_eq!(variable.shape, vec![length as i64], "{name}");
        assert_eq!(variable.units, units, "{name}");
        assert_eq!(outputs[name].len(), length, "{name}");
    }
    // The surfaces' coefficients, mirrored halves included, add up to the
    // configuration's.
    for (index, total) in ["CL", "CD", "CY", "Cl", "Cm", "Cn"].iter().enumerate() {
        let sum = outputs["Wing_coefficients"][index] + outputs["Fin_coefficients"][index];
        assert!(
            (sum - outputs[*total][0]).abs() < 1e-12,
            "{total}: {sum} != {}",
            outputs[*total][0]
        );
    }
    // The arrays add no partials.
    let partials = discipline.compute_partials(&inputs).await.unwrap();
    assert!(
        partials
            .keys()
            .all(|(output, _)| !PANEL_ARRAYS.iter().any(|array| output.ends_with(array)))
    );
}

#[tokio::test]
async fn the_selective_path_reports_the_same_panel_arrays() {
    let inputs = inputs(false);
    let ordinary = configured(&configuration(&[("panel_outputs", true.into())]))
        .compute(&inputs)
        .await
        .unwrap();
    let discipline = configured(&configuration(&[
        ("panel_outputs", true.into()),
        ("analysis_outputs", "CL,CDi".into()),
        ("analysis_gradients", json!({"CL": ["alpha"]})),
    ]));
    let selective = discipline.compute(&inputs).await.unwrap();
    // CL, CDi and the four arrays of each of the two surfaces.
    assert_eq!(selective.len(), 10);
    for surface in ["Wing", "Fin"] {
        for array in PANEL_ARRAYS {
            let name = format!("{surface}_{array}");
            assert_eq!(selective[&name].len(), ordinary[&name].len(), "{name}");
            for (a, b) in selective[&name].iter().zip(ordinary[&name].iter()) {
                assert!((a - b).abs() < 1e-12, "{name}: {a} != {b}");
            }
        }
    }
    let partials = discipline.compute_partials(&inputs).await.unwrap();
    assert_eq!(partials.len(), 1);
}

/// The mirrored wing alone, at a symmetric condition: what half-wing mode and
/// a symmetric image plane both describe.
fn wing_configuration(extra: &[(&str, Value)]) -> HashMap<String, Value> {
    let mut configuration = configuration(extra);
    configuration.insert("surface_names".into(), json!(["Wing"]));
    configuration.insert("surface_nx".into(), json!([3]));
    configuration.insert("surface_ny".into(), json!([4]));
    configuration.insert("surface_y_duplicated".into(), json!([true]));
    configuration.insert("surface_component_index".into(), json!([0]));
    configuration.insert(
        "controls".into(),
        json!([{"surface": "Wing", "name": "flap", "span_start": 0, "span_end": 2,
                "hinge": [1.6, 1.65, 1.7, 1.75, 1.8], "gain": 0.9}]),
    );
    for (key, value) in extra {
        configuration.insert((*key).into(), value.clone());
    }
    configuration
}

fn wing_inputs() -> ArrayMap {
    let mut inputs = inputs(false);
    for name in ["Fin", "control_aileron", "control_rudder"] {
        inputs.remove(name);
    }
    for name in ["beta", "roll_rate", "yaw_rate", "moment_ref_y"] {
        inputs.insert(name.into(), array(&[0.0]));
    }
    inputs
}

#[tokio::test]
async fn half_wing_analysis_reports_the_whole_lattice_s_panel_arrays() {
    let inputs = wing_inputs();
    let ordinary = configured(&wing_configuration(&[("panel_outputs", true.into())]))
        .compute(&inputs)
        .await
        .unwrap();
    let half = configured(&wing_configuration(&[
        ("panel_outputs", true.into()),
        ("analysis_outputs", "CL".into()),
        ("analysis_mode", "half_wing".into()),
    ]))
    .compute(&inputs)
    .await
    .unwrap();
    for array in PANEL_ARRAYS {
        let name = format!("Wing_{array}");
        for (a, b) in half[&name].iter().zip(ordinary[&name].iter()) {
            assert!((a - b).abs() < 1e-10, "{name}: {a} != {b}");
        }
    }
}

// ============================================================================
// Image planes
// ============================================================================

const IMAGE_OUTPUTS: &str =
    "CL,CD,CY,Cl,Cm,Cn,Fx,Fz,My,CDi_near,CL_far,CY_far,Ch_flap,hinge_moment_flap";

/// The wing's real half alone, completed by a symmetric image in `y = 0`.
fn image_configuration(extra: &[(&str, Value)]) -> HashMap<String, Value> {
    let mut configuration = wing_configuration(&[
        ("outputs", IMAGE_OUTPUTS.into()),
        ("y_symmetry", "symmetric".into()),
        ("fixed_inputs", "Wing".into()),
    ]);
    configuration.insert("surface_y_duplicated".into(), json!([false]));
    for (key, value) in extra {
        configuration.insert((*key).into(), value.clone());
    }
    configuration
}

#[tokio::test]
async fn a_symmetric_image_plane_stands_in_for_the_mirrored_half() {
    let inputs = wing_inputs();
    let mirrored = configured(&wing_configuration(&[
        ("outputs", IMAGE_OUTPUTS.into()),
        ("panel_outputs", true.into()),
    ]))
    .compute(&inputs)
    .await
    .unwrap();
    let discipline = configured(&image_configuration(&[("panel_outputs", true.into())]));
    let outputs = discipline.compute(&inputs).await.unwrap();
    // The loads are those of the real half: half the mirrored wing's for the
    // symmetric quantities, and the half's own side force and rolling moment,
    // which the mirrored half would cancel.
    for name in [
        "CL",
        "CD",
        "Cm",
        "Fx",
        "Fz",
        "My",
        "CDi_near",
        "CL_far",
        "Ch_flap",
        "hinge_moment_flap",
    ] {
        let (half, whole) = (outputs[name][0], mirrored[name][0]);
        assert!(
            (2.0 * half - whole).abs() < 1e-10 * whole.abs().max(1.0),
            "{name}: {half} is not half of {whole}"
        );
    }
    assert!(outputs["Cl"][0].abs() > 0.1);
    for (a, b) in outputs["Wing_circulation"]
        .iter()
        .zip(mirrored["Wing_circulation"].iter())
    {
        assert!((a - b).abs() < 1e-10, "{a} != {b}");
    }

    let partials = discipline.compute_partials(&inputs).await.unwrap();
    assert!(partials.keys().all(|(_, input)| input != "Wing"));
    assert!(partials.contains_key(&("Ch_flap".into(), "control_flap".into())));
    assert_partials_match(&discipline, &inputs, &partials, 1e-6, 1e-9, &["Wing"]).await;
}

#[tokio::test]
async fn both_image_planes_have_exact_partials_off_the_origin() {
    // A ground plane below the wing and a symmetry plane off its root, at a
    // condition with sideslip and every rate.
    let discipline = configured(&image_configuration(&[
        ("y_symmetry_plane", (-0.1).into()),
        ("z_symmetry", "symmetric".into()),
        ("z_symmetry_plane", "-0.8".into()),
    ]));
    let mut inputs = wing_inputs();
    for (name, value) in [("beta", 0.03), ("roll_rate", 0.01), ("yaw_rate", -0.003)] {
        inputs.insert(name.into(), array(&[value]));
    }
    let free = configured(&image_configuration(&[("y_symmetry_plane", (-0.1).into())]))
        .compute(&inputs)
        .await
        .unwrap();
    let outputs = discipline.compute(&inputs).await.unwrap();
    // A same-sign image below the wing is a solid ground, which raises the
    // lift; an opposite-sign one is a free surface, which lowers it.
    assert!(outputs["CL"][0] > free["CL"][0] + 1e-3);
    let partials = discipline.compute_partials(&inputs).await.unwrap();
    assert_partials_match(&discipline, &inputs, &partials, 1e-6, 1e-9, &["Wing"]).await;
    let surface = configured(&image_configuration(&[
        ("y_symmetry_plane", (-0.1).into()),
        ("z_symmetry", "antisymmetric".into()),
        ("z_symmetry_plane", "-0.8".into()),
    ]));
    assert!(surface.compute(&inputs).await.unwrap()["CL"][0] < free["CL"][0] - 1e-3);
    let partials = surface.compute_partials(&inputs).await.unwrap();
    assert_partials_match(&surface, &inputs, &partials, 1e-6, 1e-9, &["Wing"]).await;

    // The planes' positions, unlike their kinds, may move after setup.
    let mut moved = configured(&image_configuration(&[]));
    moved
        .set_options(&HashMap::from([("y_symmetry_plane".into(), (-0.1).into())]))
        .unwrap();
    assert_eq!(
        moved.compute(&inputs).await.unwrap()["CL"][0],
        free["CL"][0]
    );
    let error = moved
        .set_options(&HashMap::from([("z_symmetry".into(), "symmetric".into())]))
        .unwrap_err();
    assert!(error.to_string().contains("before setup"), "{error}");
}

#[tokio::test]
async fn trim_converges_and_differentiates_through_an_image_plane() {
    let trim = json!({"enabled": true, "variables": ["alpha"],
        "balances": [{"quantity": "Fz", "scale": 1000.0}],
        "initial_guess": {"alpha": 0.03}, "bounds": {"alpha": [-0.3, 0.3]},
        "variable_scales": {"alpha": 0.1}});
    let discipline = configured(&image_configuration(&[
        ("trim", trim),
        ("outputs", "CL,CD,Fz,My,Ch_flap".into()),
    ]));
    let mut inputs = wing_inputs();
    inputs.remove("alpha");
    inputs.insert("trim_target_Fz".into(), array(&[1500.0]));
    for name in ["Fx", "Fy", "Fz", "Mx", "My", "Mz"] {
        inputs.insert(format!("external_{name}"), array(&[0.0]));
    }
    let outputs = discipline.compute(&inputs).await.unwrap();
    assert!((outputs["Fz"][0] - 1500.0).abs() < 1e-6);
    let partials = discipline.compute_partials(&inputs).await.unwrap();
    assert!(partials.contains_key(&("alpha".into(), "trim_target_Fz".into())));
    assert_partials_match(&discipline, &inputs, &partials, 2e-5, 1e-6, &["Wing"]).await;
}

#[test]
fn image_planes_refuse_what_they_cannot_differentiate_or_represent() {
    // Geometry derivatives do not exist through an image.
    let error = started(&image_configuration(&[("fixed_inputs", "mach".into())]))
        .setup()
        .unwrap_err();
    assert!(error.to_string().contains("list 'Wing'"), "{error}");
    let error = started(&image_configuration(&[(
        "control_geometry_inputs",
        true.into(),
    )]))
    .setup()
    .unwrap_err();
    assert!(error.to_string().contains("Wing_flap_hinge"), "{error}");
    // Fixing the control geometry as well is accepted.
    started(&image_configuration(&[
        ("control_geometry_inputs", true.into()),
        ("fixed_inputs", "Wing,Wing_flap_hinge,Wing_flap_gain".into()),
    ]))
    .setup()
    .unwrap();

    // The Trefftz-plane drag has no image wake.
    for output in ["CDi", "e"] {
        let error = started(&image_configuration(&[("outputs", output.into())]))
            .setup()
            .unwrap_err();
        assert!(error.to_string().contains("image wake"), "{error}");
    }

    let mut selective = image_configuration(&[("analysis_outputs", "CL".into())]);
    selective.remove("outputs");
    selective.remove("fixed_inputs");
    let error = started(&selective).setup().unwrap_err();
    assert!(error.to_string().contains("image planes"), "{error}");

    let mut discipline = VlmDiscipline::default();
    discipline.initialize().unwrap();
    for (option, value) in [
        ("y_symmetry", json!("mirrored")),
        ("z_symmetry", json!(1)),
        ("y_symmetry_plane", json!("left")),
        ("z_symmetry_plane", json!(f64::NAN)),
        ("z_symmetry_plane", json!([0.0])),
    ] {
        assert!(
            discipline
                .set_options(&HashMap::from([(option.into(), value.clone())]))
                .is_err(),
            "{option} = {value}"
        );
    }
    discipline
        .set_options(&HashMap::from([("y_symmetry".into(), " None ".into())]))
        .unwrap();
}

// ============================================================================
// Stability derivatives and dynamic modes
// ============================================================================

mod stability {
    use super::*;
    use zephyr_vlm::aero::{StabilityDerivativeCalculator, StabilityDerivatives};
    use zephyr_vlm::core::Vec3;
    use zephyr_vlm::dynamics::{EigenmodeAnalysis, FlightState, MassProperties};
    use zephyr_vlm::geometry::{Aircraft, MeshControlSurface, MeshInput, SurfaceMesh};
    use zephyr_vlm::solver::{FlightCondition, VortexLatticeSolver};

    fn aircraft() -> Aircraft {
        let mut aircraft = Aircraft::new("reference");
        aircraft.set_reference_area(6.0);
        aircraft.set_reference_chord(1.1);
        aircraft.set_reference_span(6.0);
        aircraft.set_moment_reference_point(Vec3::new(0.3, 0.0, -0.02));
        aircraft
    }

    /// The library's stability derivatives of the wing of
    /// [`wing_configuration`] at the condition of [`wing_inputs`], computed
    /// without the discipline.
    fn reference(alpha: f64) -> StabilityDerivatives {
        let mut surface = SurfaceMesh::new("Wing", 3, 4);
        surface.y_duplicated = true;
        let nodes = cambered_nodes(3, 4, 0.0, 1.0, 3.0, 0.0);
        for i in 0..=3 {
            for j in 0..=4 {
                let node = &nodes[3 * (i * 5 + j)..][..3];
                surface
                    .set_node(i, j, Vec3::new(node[0], node[1], node[2]))
                    .unwrap();
            }
        }
        let mut flap =
            MeshControlSurface::trailing_edge("flap", 0..2, vec![1.6, 1.65, 1.7, 1.75, 1.8]);
        flap.gain = 0.9;
        surface.controls.push(flap);
        let mut mesh = MeshInput::default();
        mesh.surfaces.push(surface);
        mesh.reference.area = 6.0;
        mesh.reference.chord = 1.1;
        mesh.reference.span = 6.0;
        mesh.reference.moment_reference_point = Vec3::new(0.3, 0.0, -0.02);
        let condition = FlightCondition {
            alpha,
            mach: 0.35,
            pitch_rate: 0.004,
            dynamic_pressure: 1500.0,
            control_deflections: vec![("flap".into(), 0.12)],
            ..FlightCondition::default()
        };
        let mut solver = VortexLatticeSolver::new();
        solver.set_mesh(&mesh).unwrap();
        solver.solve(&condition).unwrap();
        StabilityDerivativeCalculator
            .compute(&aircraft(), &mut solver, &condition)
            .unwrap()
    }

    fn close(actual: &ArrayD<f64>, expected: [f64; 6], name: &str) {
        assert_eq!(actual.len(), 6, "{name}");
        for (a, b) in actual.iter().zip(expected) {
            assert!(
                (a - b).abs() < 1e-12 * b.abs().max(1.0),
                "{name}: {a} != {b}"
            );
        }
    }

    fn row(c: &zephyr_vlm::aero::Coefficients) -> [f64; 6] {
        [c.lift, c.drag, c.side, c.roll, c.pitch, c.yaw]
    }

    #[tokio::test]
    async fn stability_outputs_are_the_library_s_derivatives() {
        let discipline = configured(&wing_configuration(&[("stability_outputs", true.into())]));
        let inputs = wing_inputs();
        let outputs = discipline.compute(&inputs).await.unwrap();
        let expected = reference(0.07);
        close(
            &outputs["stability_alpha"],
            row(&expected.by_alpha),
            "alpha",
        );
        close(&outputs["stability_beta"], row(&expected.by_beta), "beta");
        close(
            &outputs["stability_roll_rate"],
            row(&expected.by_roll_rate),
            "roll",
        );
        close(
            &outputs["stability_pitch_rate"],
            row(&expected.by_pitch_rate),
            "pitch",
        );
        close(
            &outputs["stability_yaw_rate"],
            row(&expected.by_yaw_rate),
            "yaw",
        );
        close(
            &outputs["stability_control_flap"],
            row(&expected.control_derivatives[0].coefficients),
            "flap",
        );
        // The neutral point is where the pitching moment stops changing with
        // lift, and the static margin its distance aft of the reference point.
        let (lift_slope, pitch_slope) =
            (outputs["stability_alpha"][0], outputs["stability_alpha"][4]);
        let neutral = 0.3 - pitch_slope / lift_slope * 1.1;
        assert!((outputs["neutral_point_x"][0] - neutral).abs() < 1e-12);
        assert!((outputs["static_margin"][0] + pitch_slope / lift_slope).abs() < 1e-12);
        // A lifting wing: the lift slope is a few per radian, and close to the
        // exact partial, which also carries the induced-velocity change.
        let partials = discipline.compute_partials(&inputs).await.unwrap();
        let exact = partials[&("CL".to_string(), "alpha".to_string())][0];
        assert!(
            (lift_slope - exact).abs() < 0.05 * exact,
            "{lift_slope} vs {exact}"
        );
        assert!(
            partials
                .keys()
                .all(|(output, _)| !output.starts_with("stability_")
                    && output != "neutral_point_x"
                    && output != "static_margin")
        );

        let meta = discipline.registry().var_meta();
        for (name, units) in [
            ("stability_alpha", "1/rad"),
            ("stability_pitch_rate", ""),
            ("stability_control_flap", "1/rad"),
            ("neutral_point_x", "m"),
            ("static_margin", ""),
        ] {
            assert_eq!(meta.iter().find(|m| m.name == name).unwrap().units, units);
        }
    }

    fn mode_inputs() -> ArrayMap {
        let mut inputs = wing_inputs();
        for (name, value) in [
            ("mass", 250.0),
            ("inertia_xx", 900.0),
            ("inertia_yy", 400.0),
            ("inertia_zz", 1200.0),
            ("air_density", 1.1),
            ("gravity", 9.81),
            ("pitch_attitude", 0.02),
        ] {
            inputs.insert(name.into(), array(&[value]));
        }
        inputs
    }

    #[tokio::test]
    async fn dynamic_modes_are_the_eigenvalues_of_the_library_s_systems() {
        let discipline = configured(&wing_configuration(&[("dynamic_modes", true.into())]));
        let inputs = mode_inputs();
        let outputs = discipline.compute(&inputs).await.unwrap();
        // The six coefficients and the four eigenvalue arrays; the derivative
        // groups are a separate option.
        assert_eq!(outputs.len(), 10);

        let derivatives = reference(0.07);
        let mass = MassProperties {
            mass: 250.0,
            i_xx: 900.0,
            i_yy: 400.0,
            i_zz: 1200.0,
            ..MassProperties::default()
        };
        let flight = FlightState {
            velocity: (2.0 * 1500.0 / 1.1_f64).sqrt(),
            alpha: 0.07,
            pitch_rate: 0.004,
            theta: 0.02,
            density: 1.1,
            gravity: 9.81,
            ..FlightState::default()
        };
        let analysis = EigenmodeAnalysis::new();
        let systems = [
            (
                "longitudinal",
                analysis.longitudinal_matrix(&aircraft(), &mass, &derivatives, &flight),
            ),
            (
                "lateral",
                analysis.lateral_matrix(&aircraft(), &mass, &derivatives, &flight),
            ),
        ];
        for (family, matrix) in systems {
            let real = &outputs[&format!("{family}_eigenvalues_real")];
            let imaginary = &outputs[&format!("{family}_eigenvalues_imag")];
            assert_eq!((real.len(), imaginary.len()), (4, 4));
            // The eigenvalues of a real matrix sum to its trace, multiply to
            // its determinant and come in conjugate pairs.
            let trace: f64 = (0..4).map(|i| matrix[(i, i)]).sum();
            assert!((real.sum() - trace).abs() < 1e-9 * trace.abs().max(1.0));
            assert!(imaginary.sum().abs() < 1e-12);
            let product = real
                .iter()
                .zip(imaginary.iter())
                .fold((1.0, 0.0), |(a, b), (c, d)| (a * c - b * d, a * d + b * c));
            let determinant = matrix.determinant();
            assert!(
                (product.0 - determinant).abs() < 1e-8 * determinant.abs().max(1.0),
                "{family}: {} != {determinant}",
                product.0
            );
            // Most damped first.
            assert!(real.iter().zip(real.iter().skip(1)).all(|(a, b)| a <= b));
        }
        let meta = discipline.registry().var_meta();
        for (name, units) in [
            ("mass", "kg"),
            ("inertia_yy", "kg*m**2"),
            ("air_density", "kg/m**3"),
            ("lateral_eigenvalues_imag", "1/s"),
        ] {
            assert_eq!(meta.iter().find(|m| m.name == name).unwrap().units, units);
        }
        let partials = discipline.compute_partials(&inputs).await.unwrap();
        assert!(
            partials
                .keys()
                .all(|(output, input)| !output.contains("eigenvalues") && input != "mass")
        );

        // An unphysical mass or density is refused, and so is a missing input.
        for (name, value) in [("mass", 0.0), ("air_density", -1.0), ("inertia_zz", 0.0)] {
            let mut bad = inputs.clone();
            bad.insert(name.into(), array(&[value]));
            assert!(discipline.compute(&bad).await.is_err(), "{name}");
        }
        let mut missing = inputs.clone();
        missing.remove("gravity");
        assert!(discipline.compute(&missing).await.is_err());
    }

    #[tokio::test]
    async fn stability_outputs_follow_the_trimmed_state() {
        let trim = json!({"enabled": true, "variables": ["alpha"],
            "balances": [{"quantity": "CL"}],
            "initial_guess": {"alpha": 0.03}, "bounds": {"alpha": [-0.3, 0.3]}});
        let discipline = configured(&wing_configuration(&[
            ("stability_outputs", true.into()),
            ("dynamic_modes", true.into()),
            ("trim", trim),
        ]));
        let mut inputs = mode_inputs();
        inputs.remove("alpha");
        inputs.insert("trim_target_CL".into(), array(&[0.5]));
        let outputs = discipline.compute(&inputs).await.unwrap();
        let expected = reference(outputs["alpha"][0]);
        for (a, b) in outputs["stability_alpha"]
            .iter()
            .zip(row(&expected.by_alpha))
        {
            assert!((a - b).abs() < 1e-9, "{a} != {b}");
        }
        assert_eq!(outputs["longitudinal_eigenvalues_real"].len(), 4);
    }

    #[test]
    fn stability_options_shape_the_discipline_and_stay_off_the_selective_path() {
        for option in ["stability_outputs", "dynamic_modes"] {
            let mut discipline = configured(&wing_configuration(&[(option, true.into())]));
            let error = discipline
                .set_options(&HashMap::from([(option.into(), false.into())]))
                .unwrap_err();
            assert!(error.to_string().contains("before setup"), "{error}");
            let error = started(&wing_configuration(&[
                (option, true.into()),
                ("analysis_outputs", "CL".into()),
            ]))
            .setup()
            .unwrap_err();
            assert!(error.to_string().contains(option), "{error}");
        }
        // A surface may not take the name of a mode input.
        let mut clash = wing_configuration(&[("dynamic_modes", true.into())]);
        clash.insert("surface_names".into(), json!(["mass"]));
        clash.insert("controls".into(), json!([]));
        assert!(started(&clash).setup().is_err());
    }
}

// ============================================================================
// Named partial pairs on the ordinary path
// ============================================================================

#[tokio::test]
async fn declared_partials_name_the_only_pairs_returned() {
    let pairs = json!({
        "CL": ["alpha", "Wing"],
        "Ch_flap": "control_flap",
        "Wing_strip_force": ["alpha"],
    });
    let discipline = configured(&configuration(&[
        ("strip_loads", true.into()),
        ("outputs", "CL,CD,Ch_flap".into()),
        ("declared_partials", pairs),
    ]));
    let inputs = inputs(false);
    let partials = discipline.compute_partials(&inputs).await.unwrap();
    let mut keys: Vec<_> = partials
        .keys()
        .map(|(output, input)| format!("{output}:{input}"))
        .collect();
    keys.sort();
    assert_eq!(
        keys,
        [
            "CL:Wing",
            "CL:alpha",
            "Ch_flap:control_flap",
            "Wing_strip_force:alpha"
        ]
    );
    // Every output is still computed, and the pairs kept are the full
    // discipline's.
    let outputs = discipline.compute(&inputs).await.unwrap();
    assert!(outputs.contains_key("CD") && outputs.contains_key("Fin_strip_moment"));
    let full = configured(&configuration(&[
        ("strip_loads", true.into()),
        ("outputs", "CL,CD,Ch_flap".into()),
    ]))
    .compute_partials(&inputs)
    .await
    .unwrap();
    for (key, values) in &partials {
        for (a, b) in values.iter().zip(full[key].iter()) {
            assert!((a - b).abs() <= 1e-12 * b.abs().max(1.0), "{key:?}");
        }
    }

    // An empty map restores every pair.
    let mut restored = started(&configuration(&[(
        "declared_partials",
        json!({"CL": ["alpha"]}),
    )]));
    restored
        .set_options(&HashMap::from([("declared_partials".into(), json!({}))]))
        .unwrap();
    restored.setup().unwrap();
    restored.setup_partials().unwrap();
    assert!(restored.compute_partials(&inputs).await.unwrap().len() > 50);
}

#[tokio::test]
async fn declared_partials_are_totals_through_trim() {
    let trim = json!({"enabled": true, "variables": ["alpha"],
        "balances": [{"quantity": "Fz", "scale": 1000.0}],
        "initial_guess": {"alpha": 0.03}, "bounds": {"alpha": [-0.3, 0.3]},
        "variable_scales": {"alpha": 0.1}});
    let pairs = json!({"CD": ["mach", "trim_target_Fz"], "alpha": ["control_flap"]});
    let discipline = configured(&configuration(&[
        ("trim", trim),
        ("outputs", "CL,CD".into()),
        ("declared_partials", pairs),
    ]));
    let mut inputs = inputs(false);
    inputs.remove("alpha");
    inputs.insert("trim_target_Fz".into(), array(&[3200.0]));
    for name in ["Fx", "Fy", "Fz", "Mx", "My", "Mz"] {
        inputs.insert(format!("external_{name}"), array(&[0.0]));
    }
    let partials = discipline.compute_partials(&inputs).await.unwrap();
    assert_eq!(partials.len(), 3);
    // The pairs not named are skipped by the comparison, which reads the
    // returned map; the three named are totals through the trimmed state.
    assert_partials_match(
        &discipline,
        &inputs,
        &partials,
        2e-5,
        1e-8,
        &["Wing", "Fin"],
    )
    .await;
}

#[test]
fn declared_partials_must_name_differentiable_pairs() {
    for (pairs, expected) in [
        (json!({"CX": ["alpha"]}), "'CX'"),
        (json!({"CL": ["altitude"]}), "'altitude'"),
        (json!({"CL": ["mach"]}), "'mach'"),
        (json!({"Wing_circulation": ["alpha"]}), "'Wing_circulation'"),
    ] {
        let error = started(&configuration(&[
            ("declared_partials", pairs),
            ("fixed_inputs", "mach".into()),
            ("panel_outputs", true.into()),
        ]))
        .setup()
        .unwrap_err();
        assert!(error.to_string().contains(expected), "{error}");
    }
    let mut discipline = VlmDiscipline::default();
    discipline.initialize().unwrap();
    assert!(
        discipline
            .set_options(&HashMap::from([(
                "declared_partials".into(),
                json!(["CL", "alpha"])
            )]))
            .is_err()
    );
    let error = started(&configuration(&[
        ("declared_partials", json!({"CL": ["alpha"]})),
        ("analysis_outputs", "CL".into()),
    ]))
    .setup()
    .unwrap_err();
    assert!(error.to_string().contains("declared_partials"), "{error}");
}

/// Without the `bora` feature the profile-drag option exists but cannot be
/// turned on.
#[cfg(not(feature = "bora"))]
#[test]
fn profile_drag_needs_the_bora_feature() {
    let mut discipline = started(&configuration(&[("strip_loads", true.into())]));
    for value in [json!({}), json!({"enabled": true}), json!("xlarge")] {
        let error = discipline
            .set_options(&HashMap::from([("profile_drag".into(), value)]))
            .unwrap_err();
        assert!(error.to_string().contains("`bora` feature"), "{error}");
    }
    for value in [Value::Null, json!({"enabled": false})] {
        discipline
            .set_options(&HashMap::from([("profile_drag".into(), value)]))
            .unwrap();
    }
    discipline.setup().unwrap();
}
