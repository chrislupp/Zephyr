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

//! Prototype first-section-stall estimate on the actual finite-wing lattice,
//! with Kulfan (CST) sections analysed by Bora. Needs the `bora` feature:
//!
//! ```text
//! cargo run --release --features bora --example cst_stall -- input.json output.json
//! ```
//!
//! No two-dimensional CLmax is assumed for the aircraft. Each strip's section
//! CLmax is Bora's lift-curve peak at its own Reynolds number; the aircraft
//! stalls when the first strip reaches it, and the stall speed is iterated to a
//! fixed point with the Reynolds numbers it implies.
//!
//! The input JSON holds `mass_kg` and `area_m2`, optional `rho` (default
//! 1.225 kg/m³), `nu` (1.5e-5 m²/s), `span_m` (20 m, the reference span) and
//! `drag_speed_m_s` (50 m/s, the airspeed of the drag sweep), and a `surfaces`
//! array. Each surface has a `name`, a `mesh` of `[x, y, z]` nodes indexed
//! `[chordwise][spanwise]`, and optionally `weights`: one row of 16 Kulfan
//! weights (8 upper, then 8 lower) per spanwise strip. Surfaces without
//! weights are lifting but carry no profile drag and never stall.
use serde_json::{Value, json};
use zephyr_vlm::{
    aero::ForceCalculator,
    core::Vec3,
    geometry::{MeshInput, SurfaceMesh},
    solver::{FlightCondition, VortexLatticeSolver},
    viscous::{AeroInput, LiftMapping, ModelSize, NeuralFoil, ProfileDrag, ProfileInput},
};
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args().collect();
    let data: Value = serde_json::from_str(&std::fs::read_to_string(&args[1])?)?;
    let mass = data["mass_kg"].as_f64().ok_or("actual mass required")?;
    let rho = data["rho"].as_f64().unwrap_or(1.225);
    let nu = data["nu"].as_f64().unwrap_or(1.5e-5);
    let drag_speed = data["drag_speed_m_s"].as_f64().unwrap_or(50.);
    let model = NeuralFoil::new(ModelSize::XLarge)?;
    let mut input = MeshInput::default();
    let mut foils = Vec::new();
    for s in data["surfaces"].as_array().ok_or("surfaces required")? {
        let grid = s["mesh"].as_array().ok_or("mesh required")?;
        let nx = grid.len() - 1;
        let ny = grid[0].as_array().unwrap().len() - 1;
        let mut surface = SurfaceMesh::new(s["name"].as_str().unwrap(), nx, ny);
        for (i, row) in grid.iter().enumerate() {
            for (j, p) in row.as_array().unwrap().iter().enumerate() {
                surface.set_node(
                    i,
                    j,
                    Vec3::new(
                        p[0].as_f64().unwrap(),
                        p[1].as_f64().unwrap(),
                        p[2].as_f64().unwrap(),
                    ),
                )?;
            }
        }
        let weights = s["weights"].as_array().map(|rows| {
            rows.iter()
                .map(|r| {
                    let mut a = AeroInput::default();
                    for k in 0..8 {
                        a.kulfan.upper_weights[k] = r[k].as_f64().unwrap();
                        a.kulfan.lower_weights[k] = r[k + 8].as_f64().unwrap();
                    }
                    a.kulfan.leading_edge_weight = 0.;
                    a.kulfan.te_thickness = 0.;
                    a
                })
                .collect::<Vec<_>>()
        });
        foils.push(weights);
        input.surfaces.push(surface);
    }
    input.reference.area = data["area_m2"].as_f64().ok_or("area_m2 required")?;
    input.reference.chord = 1.;
    input.reference.span = data["span_m"].as_f64().unwrap_or(20.);
    let mut solver = VortexLatticeSolver::new();
    solver.set_mesh(&input)?;
    let analyze = |solver: &mut VortexLatticeSolver, alpha: f64| {
        let fc = FlightCondition {
            alpha,
            ..FlightCondition::default()
        };
        let solution = solver.solve(&fc).unwrap();
        ForceCalculator::new().compute_with_references(
            &input.reference,
            solver.mesh(),
            &solution,
            &fc,
        )
    };
    let mut converged = false;
    let mut speed = 25.;
    let mut records = Vec::new();
    let mut final_alpha: f64 = 0.;
    let mut final_limits = Vec::new();
    for _ in 0..30 {
        let mut limits = Vec::new();
        for (si, surface) in input.surfaces.iter().enumerate() {
            let Some(weights) = &foils[si] else { continue };
            for (j, foil) in weights.iter().enumerate() {
                let chord = 0.5
                    * ((*surface.node(surface.nx, j).unwrap() - *surface.node(0, j).unwrap())
                        .norm()
                        + (*surface.node(surface.nx, j + 1).unwrap()
                            - *surface.node(0, j + 1).unwrap())
                        .norm());
                let mut a = *foil;
                a.re = speed * chord / nu;
                let mut bracket = None;
                for k in 1..=50 {
                    a.alpha = 0.5 * k as f64;
                    let r = model.analyze_with_gradients(&a);
                    if r.gradient.cl[zephyr_vlm::viscous::input_index::ALPHA] <= 0. {
                        bracket = Some((a.alpha - 0.5, a.alpha));
                        break;
                    }
                }
                let (mut lo, mut hi) =
                    bracket.ok_or("No positive section-stall bracket below 25 degrees")?;
                for _ in 0..30 {
                    a.alpha = 0.5 * (lo + hi);
                    let r = model.analyze_with_gradients(&a);
                    if r.gradient.cl[zephyr_vlm::viscous::input_index::ALPHA] > 0. {
                        lo = a.alpha;
                    } else {
                        hi = a.alpha;
                    }
                }
                a.alpha = 0.5 * (lo + hi);
                let r = model.analyze_with_gradients(&a);
                if r.output.analysis_confidence < 0.5 {
                    return Err("Low confidence at section CLmax".into());
                }
                limits.push((
                    si,
                    j,
                    r.output.cl,
                    chord,
                    a.re,
                    r.output.analysis_confidence,
                ));
            }
        }
        let mut lo = -0.1;
        let mut hi = 0.45;
        let state = |solver: &mut VortexLatticeSolver, alpha: f64| {
            let loads = analyze(solver, alpha);
            let direction = Vec3::new(alpha.cos(), 0., alpha.sin());
            let normal = Vec3::new(-alpha.sin(), 0., alpha.cos());
            let mut ratio = f64::NEG_INFINITY;
            let mut critical = (0, 0);
            for &(si, j, clmax, _, _, _) in &limits {
                let s = &input.surfaces[si];
                let le = *s.node(0, j).unwrap();
                let lr = *s.node(0, j + 1).unwrap();
                let te = *s.node(s.nx, j).unwrap();
                let tr = *s.node(s.nx, j + 1).unwrap();
                let sign = if s.node(0, s.ny).unwrap().y >= s.node(0, 0).unwrap().y {
                    1.
                } else {
                    -1.
                };
                let axis = sign * direction.cross(&(lr - le)).normalize();
                let area = (0.5 * (te - le + tr - lr))
                    .cross(&(0.75 * (lr - le) + 0.25 * (tr - te)))
                    .norm();
                let strip = &loads.surface_loads[si].strip_loads[j];
                let cl = (strip.body_force * strip.area).dot(&axis) / area;
                if cl / clmax > ratio {
                    ratio = cl / clmax;
                    critical = (si, j);
                }
            }
            let force: Vec3 = loads
                .surface_loads
                .iter()
                .flat_map(|s| &s.strip_loads)
                .map(|l| l.area * l.body_force)
                .sum();
            (ratio, force.dot(&normal), critical)
        };
        if state(&mut solver, lo).0 >= 1. || state(&mut solver, hi).0 <= 1. {
            return Err("Finite-wing stall not bracketed".into());
        }
        for _ in 0..35 {
            let mid = 0.5 * (lo + hi);
            if state(&mut solver, mid).0 < 1. {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let alpha = 0.5 * (lo + hi);
        let (_, lift_over_q, critical) = state(&mut solver, alpha);
        let next = (2. * mass * 9.80665 / (rho * lift_over_q)).sqrt();
        records.push(json!({"speed_m_s":speed,"updated_speed_m_s":next,"alpha_deg":alpha.to_degrees(),"critical_surface":critical.0,"critical_strip":critical.1}));
        final_alpha = alpha;
        final_limits = limits;
        if (next - speed).abs() < 1e-5 {
            speed = next;
            converged = true;
            break;
        }
        speed = 0.5 * (speed + next);
    }
    if !converged {
        return Err("Stall/Reynolds fixed point did not converge".into());
    }
    // Characterize profile + induced drag. This excludes fuselage/tail viscous
    // drag and is not a substantiated whole-aircraft CDmin for VD sizing.
    let mut drag_samples = Vec::new();
    for k in 0..=16 {
        let alpha = (-2. + 0.5 * k as f64).to_radians();
        let loads = analyze(&mut solver, alpha);
        let direction = Vec3::new(alpha.cos(), 0., alpha.sin());
        let mut force = Vec3::zeros();
        for (si, surface) in input.surfaces.iter().enumerate() {
            for (j, strip) in loads.surface_loads[si].strip_loads.iter().enumerate() {
                force += strip.body_force * strip.area;
                if let Some(weights) = &foils[si] {
                    let nodes = [
                        *surface.node(0, j).unwrap(),
                        *surface.node(0, j + 1).unwrap(),
                        *surface.node(surface.nx, j).unwrap(),
                        *surface.node(surface.nx, j + 1).unwrap(),
                    ];
                    let sign = if surface.node(0, surface.ny).unwrap().y
                        >= surface.node(0, 0).unwrap().y
                    {
                        1.
                    } else {
                        -1.
                    };
                    let profile = ProfileInput {
                        airfoil: weights[j],
                        corners: nodes,
                        inviscid_force: strip.body_force * strip.area,
                        normal_sign: sign,
                        speed: drag_speed,
                        kinematic_viscosity: nu,
                        minimum_confidence: 0.5,
                        lift_mapping: LiftMapping::Matched,
                    };
                    let condition = FlightCondition {
                        alpha,
                        ..FlightCondition::default()
                    };
                    force += ProfileDrag::evaluate(&model, &profile, &condition)?.force;
                }
            }
        }
        drag_samples.push(json!({"alpha_deg":alpha.to_degrees(),"cd_partial":force.dot(&direction)/input.reference.area}));
    }
    // Independent VLM zero-lift pitching moment for the wing (not Bora CM
    // added on top of cambered VLM lift). Reference: area-weighted quarter chord.
    let wing_state = |solver: &mut VortexLatticeSolver, alpha: f64| {
        let loads = analyze(solver, alpha);
        let strips: Vec<_> = loads
            .surface_loads
            .iter()
            .enumerate()
            .filter(|(si, _)| foils[*si].is_some())
            .flat_map(|(_, s)| s.strip_loads.iter())
            .collect();
        let area: f64 = strips.iter().map(|s| s.area).sum();
        let chord = strips.iter().map(|s| s.area * s.chord).sum::<f64>() / area;
        let reference: Vec3 = strips
            .iter()
            .map(|s| s.area * s.quarter_chord_position)
            .sum::<Vec3>()
            / area;
        let force: Vec3 = strips.iter().map(|s| s.area * s.body_force).sum();
        let moment: Vec3 = strips
            .iter()
            .map(|s| {
                s.area * s.chord * Vec3::new(-s.body_moment.x, s.body_moment.y, -s.body_moment.z)
                    + (s.quarter_chord_position - reference).cross(&(s.area * s.body_force))
            })
            .sum();
        (
            force.dot(&Vec3::new(-alpha.sin(), 0., alpha.cos())),
            moment.y / (area * chord),
            area,
            chord,
        )
    };
    let (mut low, mut high) = (-0.2, 0.2);
    if wing_state(&mut solver, low).0 >= 0. || wing_state(&mut solver, high).0 <= 0. {
        return Err("Wing zero-lift incidence is not bracketed".into());
    }
    for _ in 0..35 {
        let mid = 0.5 * (low + high);
        if wing_state(&mut solver, mid).0 > 0. {
            high = mid;
        } else {
            low = mid;
        }
    }
    let (_, cm0, wing_area, wing_chord) = wing_state(&mut solver, 0.5 * (low + high));
    let result = json!({"status":"rigid first-section-stall estimate; balancing tail not yet solved", "mass_kg":mass,"stall_tas_m_s":speed,"stall_eas_m_s":speed*(rho/1.225).sqrt(),"alpha_deg":final_alpha.to_degrees(),"cl_max_aircraft_estimate":2.*mass*9.80665/(rho*speed*speed*input.reference.area),"iterations":records,"section_limits":final_limits,"drag_samples":drag_samples,"wing_cm0":cm0,"wing_area_m2":wing_area,"wing_reference_chord_m":wing_chord});
    std::fs::write(&args[2], serde_json::to_string_pretty(&result)?)?;
    Ok(())
}
