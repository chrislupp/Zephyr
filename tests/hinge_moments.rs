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

//! Hinge-moment outputs, and derivatives with respect to a mesh control's own
//! gain and hinge line.

mod common;

use zephyr_vlm::analysis::{
    Analysis, AnalysisRequest, GradientRequest, GradientValue, Input, Output, SolverMode,
};
use zephyr_vlm::core::Vec3;
use zephyr_vlm::geometry::{MeshControlSurface, MeshInput, SurfaceMesh};
use zephyr_vlm::solver::{FlightCondition, VortexLatticeSolver};

const NX: usize = 3;
const NY: usize = 4;

/// A swept, tapered, dihedral half wing mirrored about `y = 0`, carrying a
/// symmetric flap, an antisymmetric aileron and a leading-edge slat whose
/// span overlaps the flap, so some panels answer to two controls.
fn mesh() -> MeshInput {
    let mut s = SurfaceMesh::new("wing", NX, NY);
    s.y_duplicated = true;
    for i in 0..=NX {
        for j in 0..=NY {
            let eta = j as f64 / NY as f64;
            let chord = i as f64 / NX as f64;
            s.set_node(
                i,
                j,
                Vec3::new(
                    0.7 * eta + chord * (1.0 - 0.3 * eta),
                    4.0 * eta,
                    0.4 * eta - 0.08 * chord * eta + 0.03 * chord * (1.0 - chord),
                ),
            )
            .unwrap();
        }
    }
    let line = |root: f64, tip: f64| -> Vec<f64> {
        (0..=NY)
            .map(|j| root + (tip - root) * j as f64 / NY as f64)
            .collect()
    };
    let mut flap = MeshControlSurface::trailing_edge("flap", 0..2, line(1.6, 1.75));
    flap.gain = 0.8;
    let mut aileron = MeshControlSurface::trailing_edge("aileron", 2..NY, line(2.2, 2.35));
    aileron.duplicate_sign = -1.0;
    let mut slat = MeshControlSurface::trailing_edge("slat", 1..3, line(1.3, 1.2));
    slat.leading_edge = true;
    slat.gain = -0.6;
    s.controls = vec![flap, aileron, slat];
    let mut m = MeshInput::default();
    m.surfaces.push(s);
    m.reference.area = 6.8;
    m.reference.chord = 0.9;
    m.reference.span = 8.0;
    m.reference.moment_reference_point = Vec3::new(0.25, 0.3, 0.12);
    m
}

/// Sorted control names: `Output::HingeMoment` indexes this list.
const AILERON: usize = 0;
const FLAP: usize = 1;
const SLAT: usize = 2;

fn lateral() -> FlightCondition {
    FlightCondition {
        alpha: 0.09,
        beta: 0.03,
        mach: 0.25,
        roll_rate: 0.01,
        pitch_rate: 0.002,
        yaw_rate: -0.004,
        dynamic_pressure: 1.0,
        control_deflections: vec![
            ("aileron".into(), -0.06),
            ("flap".into(), 0.11),
            ("slat".into(), 0.04),
        ],
    }
}

fn symmetric() -> FlightCondition {
    FlightCondition {
        beta: 0.0,
        roll_rate: 0.0,
        yaw_rate: 0.0,
        control_deflections: vec![
            ("aileron".into(), 0.0),
            ("flap".into(), 0.11),
            ("slat".into(), 0.04),
        ],
        ..lateral()
    }
}

fn outputs(m: &MeshInput, c: &FlightCondition, mode: SolverMode, o: &[Output]) -> Vec<f64> {
    let result = Analysis::from_mesh(m)
        .evaluate(
            c,
            &AnalysisRequest {
                mode,
                outputs: o.to_vec(),
                ..AnalysisRequest::default()
            },
        )
        .unwrap();
    o.iter().map(|output| result.outputs[output]).collect()
}

/// The coefficient from the definition, summed panel by panel over the solved
/// full lattice, mirrored panels and all.
fn hinge_moment_by_hand(m: &MeshInput, c: &FlightCondition, name: &str) -> f64 {
    let mut solver = VortexLatticeSolver::new();
    solver.set_mesh(m).unwrap();
    let solution = solver.solve(c).unwrap();
    let lattice = solver.mesh();
    let freestream = VortexLatticeSolver::freestream_direction(c);
    let mut total = 0.0;
    for (i, (v, influences)) in lattice
        .vortices()
        .iter()
        .zip(lattice.control_influences())
        .enumerate()
    {
        let velocity = freestream
            + Vec3::new(
                solution.induced_velocity[(i, 0)],
                solution.induced_velocity[(i, 1)],
                solution.induced_velocity[(i, 2)],
            );
        let force = 2.0
            * solution.circulation[i]
            * velocity.cross(&(v.bound_vortex_right - v.bound_vortex_left));
        for influence in influences.iter().filter(|k| k.name == name) {
            let moment = (v.bound_vortex_center - influence.hinge_point).cross(&force);
            total += influence.gain * influence.hinge_axis.dot(&moment);
        }
    }
    total / (m.reference.area * m.reference.chord)
}

#[test]
fn a_hinge_moment_is_the_gain_weighted_moment_about_the_hinge_line() {
    let m = mesh();
    let names = Analysis::from_mesh(&m).control_names();
    assert_eq!(names, ["aileron", "flap", "slat"]);
    let hinges = [
        Output::HingeMoment(AILERON),
        Output::HingeMoment(FLAP),
        Output::HingeMoment(SLAT),
    ];
    for c in [lateral(), symmetric()] {
        let values = outputs(&m, &c, SolverMode::Full, &hinges);
        for (value, name) in values.iter().zip(&names) {
            let expected = hinge_moment_by_hand(&m, &c, name);
            assert!(
                (value - expected).abs() < 1e-13,
                "{name}: {value} != {expected}"
            );
        }
    }

    // Half-wing mode reports the same full-aircraft coefficients, and an
    // antisymmetric command has no generalized force in symmetric flow.
    let c = symmetric();
    let full = outputs(&m, &c, SolverMode::Full, &hinges);
    let half = outputs(&m, &c, SolverMode::HalfWing, &hinges);
    for (a, b) in full.iter().zip(&half) {
        assert!((a - b).abs() < 1e-11, "full {a} != half {b}");
    }
    assert!(full[AILERON].abs() < 1e-12);
    assert_eq!(half[AILERON], 0.0);

    // A lifting wing loads a trailing-edge flap toward trailing edge up: the
    // moment opposes a positive, trailing-edge-down deflection.
    assert!(full[FLAP] < -1e-4, "flap hinge moment {}", full[FLAP]);
}

#[test]
fn a_hinge_moment_index_must_name_a_control() {
    let m = mesh();
    let request = AnalysisRequest {
        outputs: vec![Output::HingeMoment(3)],
        ..AnalysisRequest::default()
    };
    assert!(
        Analysis::from_mesh(&m)
            .evaluate(&lateral(), &request)
            .is_err()
    );
    let request = AnalysisRequest {
        gradients: vec![GradientRequest {
            output: Output::HingeMoment(7),
            input: Input::Alpha,
        }],
        ..AnalysisRequest::default()
    };
    assert!(
        Analysis::from_mesh(&m)
            .evaluate(&lateral(), &request)
            .is_err()
    );
}

/// Every scalar input a hinge moment can be differentiated against.
fn scalar_inputs(mode: SolverMode) -> Vec<Input> {
    let mut inputs = vec![
        Input::Alpha,
        Input::PitchRate,
        Input::Mach,
        Input::DynamicPressure,
        Input::MomentReference(0),
        Input::MomentReference(2),
        Input::ReferenceArea,
        Input::ReferenceChord,
        Input::ReferenceSpan,
        Input::Control("flap".into()),
        Input::Control("slat".into()),
    ];
    if mode == SolverMode::Full {
        inputs.extend([
            Input::Beta,
            Input::RollRate,
            Input::YawRate,
            Input::MomentReference(1),
            Input::Control("aileron".into()),
        ]);
    }
    inputs
}

fn perturbed(
    m: &MeshInput,
    c: &FlightCondition,
    input: &Input,
    step: f64,
) -> (MeshInput, FlightCondition) {
    let (mut m, mut c) = (m.clone(), c.clone());
    match input {
        Input::Alpha => c.alpha += step,
        Input::Beta => c.beta += step,
        Input::RollRate => c.roll_rate += step,
        Input::PitchRate => c.pitch_rate += step,
        Input::YawRate => c.yaw_rate += step,
        Input::Mach => c.mach += step,
        Input::DynamicPressure => c.dynamic_pressure += step,
        Input::MomentReference(axis) => m.reference.moment_reference_point[*axis] += step,
        Input::ReferenceArea => m.reference.area += step,
        Input::ReferenceChord => m.reference.chord += step,
        Input::ReferenceSpan => m.reference.span += step,
        Input::Control(name) => {
            c.control_deflections
                .iter_mut()
                .find(|(n, _)| n == name)
                .unwrap()
                .1 += step;
        }
        Input::ControlGain { surface, control } => {
            m.surfaces[*surface].controls[*control].gain += step;
        }
        _ => unreachable!(),
    }
    (m, c)
}

#[test]
fn hinge_moments_have_exact_derivatives_with_respect_to_every_scalar_input() {
    let m = mesh();
    let hinges = [
        Output::HingeMoment(AILERON),
        Output::HingeMoment(FLAP),
        Output::HingeMoment(SLAT),
    ];
    for (mode, c) in [
        (SolverMode::Full, lateral()),
        (SolverMode::Full, symmetric()),
        (SolverMode::HalfWing, symmetric()),
    ] {
        let inputs = scalar_inputs(mode);
        let request = AnalysisRequest {
            mode,
            gradients: hinges
                .iter()
                .flat_map(|output| {
                    inputs.iter().map(|input| GradientRequest {
                        output: *output,
                        input: input.clone(),
                    })
                })
                .collect(),
            ..AnalysisRequest::default()
        };
        let result = Analysis::from_mesh(&m).evaluate(&c, &request).unwrap();
        let step = 1e-6;
        for input in &inputs {
            let (mp, cp) = perturbed(&m, &c, input, step);
            let (mm, cm) = perturbed(&m, &c, input, -step);
            let plus = outputs(&mp, &cp, mode, &hinges);
            let minus = outputs(&mm, &cm, mode, &hinges);
            for (k, output) in hinges.iter().enumerate() {
                let GradientValue::Scalar(analytic) = result
                    .gradients
                    .iter()
                    .find(|g| g.request.output == *output && g.request.input == *input)
                    .unwrap()
                    .value
                else {
                    panic!("expected a scalar")
                };
                let fd = (plus[k] - minus[k]) / (2.0 * step);
                assert!(
                    (fd - analytic).abs() < 2e-8 + 2e-6 * fd.abs(),
                    "{mode:?} {output:?} / {input:?}: analytic {analytic}, fd {fd}"
                );
            }
        }
    }
}

/// A fixed node perturbation that keeps root nodes on `y = 0`.
fn node_direction(m: &MeshInput) -> Vec<Vec3> {
    m.surfaces[0]
        .nodes
        .iter()
        .enumerate()
        .map(|(i, node)| {
            Vec3::new(
                (i as f64 * 0.7).sin(),
                if node.y == 0.0 {
                    0.0
                } else {
                    (i as f64 * 0.4).cos()
                },
                (i as f64 * 0.9).cos(),
            )
        })
        .collect()
}

#[test]
fn hinge_moments_follow_the_mesh_nodes_that_place_the_hinge() {
    let m = mesh();
    let hinges = [
        Output::HingeMoment(AILERON),
        Output::HingeMoment(FLAP),
        Output::HingeMoment(SLAT),
    ];
    let direction = node_direction(&m);
    let step = 1e-6;
    let moved = |sign: f64| {
        let mut p = m.clone();
        for (node, d) in p.surfaces[0].nodes.iter_mut().zip(&direction) {
            *node += sign * step * d;
        }
        p
    };
    for (mode, c) in [
        (SolverMode::Full, lateral()),
        (SolverMode::HalfWing, symmetric()),
    ] {
        let request = AnalysisRequest {
            mode,
            gradients: hinges
                .iter()
                .map(|output| GradientRequest {
                    output: *output,
                    input: Input::MeshNodes(0),
                })
                .collect(),
            ..AnalysisRequest::default()
        };
        let result = Analysis::from_mesh(&m).evaluate(&c, &request).unwrap();
        let plus = outputs(&moved(1.0), &c, mode, &hinges);
        let minus = outputs(&moved(-1.0), &c, mode, &hinges);
        for (k, g) in result.gradients.iter().enumerate() {
            let GradientValue::MeshNodes(nodes) = &g.value else {
                panic!("expected a node gradient")
            };
            let analytic: f64 = nodes.iter().zip(&direction).map(|(a, d)| a.dot(d)).sum();
            let fd = (plus[k] - minus[k]) / (2.0 * step);
            assert!(
                (fd - analytic).abs() < 2e-8 + 2e-6 * fd.abs(),
                "{mode:?} {:?}: analytic {analytic}, fd {fd}",
                g.request.output
            );
        }
    }
}

#[test]
fn every_output_has_exact_derivatives_with_respect_to_control_gains_and_hinge_lines() {
    let m = mesh();
    let mut all = Output::ALL.to_vec();
    // The mesh carries no section polar, so viscous drag is identically zero.
    all.retain(|o| *o != Output::ViscousDrag);
    all.extend([
        Output::HingeMoment(AILERON),
        Output::HingeMoment(FLAP),
        Output::HingeMoment(SLAT),
    ]);
    let step = 1e-6;
    for (mode, c) in [
        (SolverMode::Full, lateral()),
        (SolverMode::HalfWing, symmetric()),
    ] {
        for control in 0..3 {
            let request = AnalysisRequest {
                mode,
                gradients: all
                    .iter()
                    .flat_map(|output| {
                        [
                            GradientRequest {
                                output: *output,
                                input: Input::ControlGain {
                                    surface: 0,
                                    control,
                                },
                            },
                            GradientRequest {
                                output: *output,
                                input: Input::ControlHinge {
                                    surface: 0,
                                    control,
                                },
                            },
                        ]
                    })
                    .collect(),
                ..AnalysisRequest::default()
            };
            let result = Analysis::from_mesh(&m).evaluate(&c, &request).unwrap();
            let gain = Input::ControlGain {
                surface: 0,
                control,
            };
            let (mp, _) = perturbed(&m, &c, &gain, step);
            let (mm, _) = perturbed(&m, &c, &gain, -step);
            let by_gain: Vec<f64> = outputs(&mp, &c, mode, &all)
                .iter()
                .zip(outputs(&mm, &c, mode, &all))
                .map(|(p, m)| (p - m) / (2.0 * step))
                .collect();
            let by_hinge: Vec<Vec<f64>> = (0..=NY)
                .map(|j| {
                    let mut plus = m.clone();
                    plus.surfaces[0].controls[control].hinge[j] += step;
                    let mut minus = m.clone();
                    minus.surfaces[0].controls[control].hinge[j] -= step;
                    outputs(&plus, &c, mode, &all)
                        .iter()
                        .zip(outputs(&minus, &c, mode, &all))
                        .map(|(p, m)| (p - m) / (2.0 * step))
                        .collect()
                })
                .collect();
            for (k, output) in all.iter().enumerate() {
                let find = |input: &Input| {
                    &result
                        .gradients
                        .iter()
                        .find(|g| g.request.output == *output && g.request.input == *input)
                        .unwrap()
                        .value
                };
                let GradientValue::Scalar(analytic) = find(&gain) else {
                    panic!("expected a scalar")
                };
                assert!(
                    (by_gain[k] - analytic).abs() < 2e-8 + 2e-6 * by_gain[k].abs(),
                    "{mode:?} {output:?} / gain {control}: analytic {analytic}, fd {}",
                    by_gain[k]
                );
                let GradientValue::Values(analytic) = find(&Input::ControlHinge {
                    surface: 0,
                    control,
                }) else {
                    panic!("expected one value per hinge station")
                };
                assert_eq!(analytic.len(), NY + 1);
                for j in 0..=NY {
                    assert!(
                        (by_hinge[j][k] - analytic[j]).abs() < 2e-8 + 2e-6 * by_hinge[j][k].abs(),
                        "{mode:?} {output:?} / hinge {control}[{j}]: analytic {}, fd {}",
                        analytic[j],
                        by_hinge[j][k]
                    );
                }
            }
            // A hinge station outside the control's span moves nothing.
            let GradientValue::Values(lift) = &result
                .gradients
                .iter()
                .find(|g| {
                    g.request.output == Output::Lift
                        && matches!(g.request.input, Input::ControlHinge { .. })
                })
                .unwrap()
                .value
            else {
                panic!("expected one value per hinge station")
            };
            let span = &m.surfaces[0].controls[control].span;
            for (j, value) in lift.iter().enumerate() {
                let reaches = span.contains(&j) || j > 0 && span.contains(&(j - 1));
                assert!(reaches || *value == 0.0, "hinge station {j} of {control}");
            }
        }
    }
}

/// A hinge on a node row is where a panel's coverage has a corner, and it is
/// also the usual place for one. The derivative there is one-sided, toward
/// the panels the control deflects: the hinge moving aft for a trailing-edge
/// control and forward for a leading-edge one.
#[test]
fn a_hinge_on_a_node_row_has_the_one_sided_derivative_toward_the_deflecting_side() {
    let mut m = mesh();
    // The flap's hinge on node row 2 and the slat's on node row 1, at every
    // station, and the aileron's on a row at one station only.
    m.surfaces[0].controls[0].hinge = vec![2.0; NY + 1];
    m.surfaces[0].controls[1].hinge[3] = 2.0;
    m.surfaces[0].controls[2].hinge = vec![1.0; NY + 1];
    let all = [
        Output::Lift,
        Output::Drag,
        Output::Pitch,
        Output::Roll,
        Output::FarFieldInducedDrag,
        Output::HingeMoment(AILERON),
        Output::HingeMoment(FLAP),
        Output::HingeMoment(SLAT),
    ];
    let step = 1e-5;
    for (mode, c) in [
        (SolverMode::Full, lateral()),
        (SolverMode::HalfWing, symmetric()),
    ] {
        for (control, toward) in [(0, 1.0), (1, 1.0), (2, -1.0)] {
            let request = AnalysisRequest {
                mode,
                gradients: all
                    .iter()
                    .map(|output| GradientRequest {
                        output: *output,
                        input: Input::ControlHinge {
                            surface: 0,
                            control,
                        },
                    })
                    .collect(),
                ..AnalysisRequest::default()
            };
            let result = Analysis::from_mesh(&m).evaluate(&c, &request).unwrap();
            let base = outputs(&m, &c, mode, &all);
            let span = m.surfaces[0].controls[control].span.clone();
            for j in span.start..=span.end {
                let stepped = |count: f64| {
                    let mut moved = m.clone();
                    moved.surfaces[0].controls[control].hinge[j] += toward * count * step;
                    outputs(&moved, &c, mode, &all)
                };
                let (one, two) = (stepped(1.0), stepped(2.0));
                for (k, output) in all.iter().enumerate() {
                    // Second-order one-sided difference, on the side named.
                    let fd = toward * (-3.0 * base[k] + 4.0 * one[k] - two[k]) / (2.0 * step);
                    let GradientValue::Values(analytic) = &result.gradients[k].value else {
                        panic!("expected one value per hinge station")
                    };
                    assert!(
                        (fd - analytic[j]).abs() < 2e-8 + 2e-6 * fd.abs(),
                        "{mode:?} {output:?} / hinge {control}[{j}]: analytic {}, fd {fd}",
                        analytic[j]
                    );
                }
            }
        }
    }
}

#[test]
fn control_geometry_derivatives_need_a_mesh_control_with_a_gain() {
    let mut m = mesh();
    let request = |input: Input| AnalysisRequest {
        gradients: vec![GradientRequest {
            output: Output::Lift,
            input,
        }],
        ..AnalysisRequest::default()
    };
    for input in [
        Input::ControlGain {
            surface: 0,
            control: 3,
        },
        Input::ControlHinge {
            surface: 1,
            control: 0,
        },
    ] {
        assert!(
            Analysis::from_mesh(&m)
                .evaluate(&lateral(), &request(input))
                .is_err()
        );
    }
    // A control with zero gain rotates nothing: the lattice holds no panel of
    // it to differentiate.
    m.surfaces[0].controls[0].gain = 0.0;
    let error = Analysis::from_mesh(&m)
        .evaluate(
            &lateral(),
            &request(Input::ControlGain {
                surface: 0,
                control: 0,
            }),
        )
        .unwrap_err();
    assert!(error.to_string().contains("zero gain"), "{error}");
    // Section-based geometry has no mesh controls.
    let aircraft = common::tapered_twisted_wing_mirrored();
    assert!(
        Analysis::from_aircraft(&aircraft)
            .evaluate(
                &FlightCondition::default(),
                &request(Input::ControlGain {
                    surface: 0,
                    control: 0,
                }),
            )
            .is_err()
    );
}

#[test]
fn section_geometry_carries_hinge_moments_and_their_gradients() {
    use zephyr_vlm::geometry::ControlSurfaceDefinition;
    use zephyr_vlm::gradients::GeometryVariable;
    let mut aircraft = common::tapered_twisted_wing_mirrored();
    aircraft.set_moment_reference_point(Vec3::new(0.3, 0.2, 0.1));
    for s in aircraft.surfaces_mut()[0].sections_mut() {
        s.add_control_surface(ControlSurfaceDefinition {
            name: "flap".into(),
            hinge_x_fraction: 0.7,
            hinge_vector: Vec3::zeros(),
            sign: 1.0,
            gain: 1.0,
        });
    }
    assert_eq!(Analysis::from_aircraft(&aircraft).control_names(), ["flap"]);
    let c = FlightCondition {
        alpha: 0.09,
        mach: 0.25,
        pitch_rate: 0.002,
        control_deflections: vec![("flap".into(), 0.07)],
        ..FlightCondition::default()
    };
    let hinge = Output::HingeMoment(0);
    let value = |aircraft: &zephyr_vlm::geometry::Aircraft, mode: SolverMode| {
        Analysis::from_aircraft(aircraft)
            .evaluate(
                &c,
                &AnalysisRequest {
                    mode,
                    outputs: vec![hinge],
                    ..AnalysisRequest::default()
                },
            )
            .unwrap()
            .outputs[&hinge]
    };
    let full = value(&aircraft, SolverMode::Full);
    assert!(full < -1e-4, "flap hinge moment {full}");
    assert!((full - value(&aircraft, SolverMode::HalfWing)).abs() < 1e-11);

    for mode in [SolverMode::Full, SolverMode::HalfWing] {
        for variable in [
            GeometryVariable::Chord,
            GeometryVariable::Twist,
            GeometryVariable::LeadingEdgeX,
            GeometryVariable::LeadingEdgeZ,
        ] {
            let request = AnalysisRequest {
                mode,
                gradients: vec![
                    GradientRequest {
                        output: hinge,
                        input: Input::Section {
                            surface: 0,
                            section: 1,
                            variable,
                        },
                    },
                    GradientRequest {
                        output: hinge,
                        input: Input::Control("flap".into()),
                    },
                ],
                ..AnalysisRequest::default()
            };
            let result = Analysis::from_aircraft(&aircraft)
                .evaluate(&c, &request)
                .unwrap();
            let GradientValue::Scalar(analytic) = result.gradients[0].value else {
                panic!("expected a scalar")
            };
            let changed = |step: f64| {
                let mut changed = aircraft.clone();
                let section = &mut changed.surfaces_mut()[0].sections_mut()[1];
                match variable {
                    GeometryVariable::Chord => {
                        let chord = section.chord();
                        section.set_chord(chord + step);
                    }
                    GeometryVariable::Twist => {
                        let twist = section.twist_degrees();
                        section.set_twist_degrees(twist + step);
                    }
                    GeometryVariable::LeadingEdgeX => {
                        let p = *section.leading_edge();
                        section.set_leading_edge(Vec3::new(p.x + step, p.y, p.z));
                    }
                    _ => {
                        let p = *section.leading_edge();
                        section.set_leading_edge(Vec3::new(p.x, p.y, p.z + step));
                    }
                }
                value(&changed, mode)
            };
            let h = 1e-6;
            let fd = (changed(h) - changed(-h)) / (2.0 * h);
            assert!(
                (fd - analytic).abs() < 2e-8 + 2e-6 * fd.abs(),
                "{mode:?} {variable:?}: analytic {analytic}, fd {fd}"
            );
        }
    }
}
