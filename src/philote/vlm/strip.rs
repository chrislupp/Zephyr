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

//! Per-strip loads as array outputs, with partials from the strip-load
//! adjoint.
//!
//! `strip_loads` adds, for every surface, the resultant force on each spanwise
//! strip and its moment about that strip's quarter-chord point: the
//! distributed loads a structural discipline consumes. Each strip's row of the
//! Jacobian is one functional of [`StripLoadAdjoint`], so all of them share a
//! single batched transpose solve and one sweep over vortex pairs.

use philote_mdo::{ArrayMap, PartialMap, Result};

use super::{VlmDiscipline, chained};
use crate::core::Vec3;
use crate::geometry::MeshInput;
use crate::gradients::{StripLoadAdjoint, StripLoadCotangent, StripLoadOperatingDerivatives};
use crate::philote::aero_evaluation::SolvedState;
use crate::philote::{flat, rejected};

/// The strips of one half of one surface, as the lattice orders them.
pub(super) struct StripBlock {
    /// Index of the surface in the discipline's configuration.
    pub(super) surface: usize,
    /// Whether this is the mirrored half of a `y_duplicated` surface.
    mirrored: bool,
    /// The half's first strip in the lattice.
    pub(super) first: usize,
    /// Number of strips, the surface's spanwise panel count.
    pub(super) count: usize,
    force: String,
    moment: String,
}

/// Weights of the four corner nodes that place a strip's quarter-chord point:
/// the two leading-edge nodes and the two trailing-edge nodes.
const LEADING: f64 = 0.375;
const TRAILING: f64 = 0.125;

impl VlmDiscipline {
    /// The strip blocks of the configured surfaces, in lattice order. Empty
    /// when `strip_loads` is off.
    pub(super) fn strip_blocks(&self) -> Vec<StripBlock> {
        let mut blocks = Vec::new();
        if !self.strip_loads {
            return blocks;
        }
        let mut first = 0;
        for (surface, option) in self.surfaces.iter().enumerate() {
            for mirrored in [false, true] {
                if mirrored && !option.y_duplicated {
                    continue;
                }
                let stem = if mirrored {
                    format!("{}_mirror", option.name)
                } else {
                    option.name.clone()
                };
                blocks.push(StripBlock {
                    surface,
                    mirrored,
                    first,
                    count: option.ny,
                    force: format!("{stem}_strip_force"),
                    moment: format!("{stem}_strip_moment"),
                });
                first += option.ny;
            }
        }
        blocks
    }

    /// The `strip_loads` output names with their lengths and units.
    pub(super) fn strip_fields(&self) -> Vec<(String, usize, &'static str)> {
        self.strip_blocks()
            .into_iter()
            .flat_map(|block| {
                [
                    (block.force, 3 * block.count, "N"),
                    (block.moment, 3 * block.count, "N*m"),
                ]
            })
            .chain(self.profile.is_some().then(|| ("CDp".to_owned(), 1, "")))
            .collect()
    }

    /// Each lattice strip's moment point: the quarter chord of its mean chord
    /// line, a fixed blend of the strip's four corner nodes, reflected for a
    /// mirrored half.
    fn strip_points(&self, mesh: &MeshInput, blocks: &[StripBlock]) -> Vec<Vec3> {
        let mut points = Vec::new();
        for block in blocks {
            let surface = &mesh.surfaces[block.surface];
            for strip in 0..block.count {
                let mut point = Vec3::zeros();
                for (node, weight) in strip_corners(surface.nx, surface.ny, strip) {
                    point += weight * surface.nodes[node];
                }
                if block.mirrored {
                    point.y = 2.0 * surface.y_duplicate_plane - point.y;
                }
                points.push(point);
            }
        }
        points
    }

    /// Add the strip forces and moments of a solved state to `outputs`.
    pub(super) fn insert_strip_loads(
        &self,
        state: &SolvedState,
        outputs: &mut ArrayMap,
    ) -> Result<()> {
        let blocks = self.strip_blocks();
        if blocks.is_empty() {
            return Ok(());
        }
        let points = self.strip_points(&state.mesh, &blocks);
        let adjoint = StripLoadAdjoint::new(state.solver(), &state.condition, &points)
            .map_err(|e| rejected("strip_loads", e.to_string()))?;
        let inviscid = self.profile.is_some().then(|| adjoint.strip_loads().0);
        let adjoint = self.attach_profiles(adjoint, state)?;
        let (forces, moments) = adjoint.strip_loads();
        if let Some(inviscid) = inviscid {
            let drag = drag_axis(state.condition.alpha);
            let total: f64 = forces
                .iter()
                .zip(&inviscid)
                .map(|(with, without)| (with - without).dot(&drag))
                .sum();
            outputs.insert("CDp".into(), flat(vec![total / state.mesh.reference.area]));
        }
        let q = state.condition.dynamic_pressure;
        for block in blocks {
            let strips = block.first..block.first + block.count;
            let flatten = |vectors: &[Vec3]| {
                flat(
                    vectors[strips.clone()]
                        .iter()
                        .flat_map(|v| [q * v.x, q * v.y, q * v.z])
                        .collect(),
                )
            };
            outputs.insert(block.force, flatten(&forces));
            outputs.insert(block.moment, flatten(&moments));
        }
        Ok(())
    }

    /// Add the partials of every strip force and moment.
    ///
    /// One functional per strip and component. With trim, each is the total
    /// through the converged operating condition, like every other output.
    pub(super) fn add_strip_partials(
        &self,
        state: &SolvedState,
        partials: &mut PartialMap,
    ) -> Result<()> {
        let blocks = self.strip_blocks();
        // Nothing to do without strips, or when `declared_partials` names no
        // strip array.
        let wanted = |block: &StripBlock| {
            self.declared_partials.as_ref().is_none_or(|pairs| {
                pairs.iter().any(|(output, _)| {
                    output == &block.force || output == &block.moment || output == "CDp"
                })
            })
        };
        if !blocks.iter().any(wanted) {
            return Ok(());
        }
        let refused = |e: crate::error::ZephyrError| rejected("strip_load_partials", e.to_string());
        let mesh = &state.mesh;
        let points = self.strip_points(mesh, &blocks);
        let strip_count = points.len();
        // Without the profile drag, for the part of `CDp` that is not its own.
        let plain =
            StripLoadAdjoint::new(state.solver(), &state.condition, &points).map_err(refused)?;
        let adjoint = self.attach_profiles(
            StripLoadAdjoint::new(state.solver(), &state.condition, &points).map_err(refused)?,
            state,
        )?;
        let (forces, moments) = adjoint.strip_loads();

        // Column `6 * strip + 3 * kind + axis`: kind 0 the force, 1 the moment.
        let mut columns = Vec::with_capacity(6 * strip_count);
        for strip in 0..strip_count {
            for kind in 0..2 {
                for axis in 0..3 {
                    let mut column = StripLoadCotangent::zeros(strip_count);
                    let seed = if kind == 0 {
                        &mut column.force
                    } else {
                        &mut column.moment
                    };
                    seed[strip][axis] = 1.0;
                    columns.push(column);
                }
            }
        }
        // With profile drag, one more: the drag-axis resultant per unit
        // reference area, whose profile part is `CDp`.
        let area = mesh.reference.area;
        let drag = drag_axis(state.condition.alpha);
        if self.profile.is_some() {
            let mut column = StripLoadCotangent::zeros(strip_count);
            column.force.fill(drag / area);
            columns.push(column);
        }

        let direct: Vec<String> = self
            .physical_inputs()
            .into_iter()
            .filter(|name| self.active(name))
            .collect();
        let solved = self.solved_names(state);
        let q = state.condition.dynamic_pressure;
        let operating = adjoint.operating_cotangents(&columns).map_err(refused)?;
        let nodes = if self.surfaces.iter().any(|s| self.active(&s.name)) {
            Some(
                adjoint
                    .mesh_node_cotangents(mesh, &columns)
                    .map_err(refused)?,
            )
        } else {
            None
        };
        let geometry = self.control_geometry();
        let controls = if geometry.iter().any(|input| self.active(&input.name)) {
            Some(
                adjoint
                    .mesh_control_cotangents(mesh, &columns)
                    .map_err(refused)?,
            )
        } else {
            None
        };

        // The derivative of one functional with respect to one scalar
        // operating input, per unit dynamic pressure.
        let by_scalar = |column: usize, name: &str| operating_value(&operating[column], name);
        let profile_scalars = self.profile_scalars(&adjoint, &columns)?;
        let profile_inputs: Vec<String> = profile_scalars
            .iter()
            .flat_map(|_| super::profile::PROFILE_INPUTS)
            .map(|(name, _)| name.to_owned())
            .filter(|name| self.active(name))
            .collect();

        for block in &blocks {
            for (kind, output) in [(0, &block.force), (1, &block.moment)] {
                let rows = 3 * block.count;
                let column = |row: usize| 6 * (block.first + row / 3) + 3 * kind + row % 3;
                let by_solved: Vec<Vec<f64>> = solved
                    .iter()
                    .map(|name| {
                        (0..rows)
                            .map(|row| q * by_scalar(column(row), name))
                            .collect()
                    })
                    .collect();
                for input in &direct {
                    let mut jacobian = Vec::new();
                    for row in 0..rows {
                        let functional = column(row);
                        let strip = block.first + row / 3;
                        if let Some(surface) = self.surfaces.iter().position(|s| &s.name == input) {
                            let mut cotangent = nodes.as_ref().expect("node cotangents")
                                [functional]
                                .surfaces[surface]
                                .clone();
                            // The moment is taken about a point that moves
                            // with the strip's corner nodes.
                            if kind == 1 && surface == block.surface {
                                let mut unit = Vec3::zeros();
                                unit[row % 3] = 1.0;
                                let mut by_point = unit.cross(&forces[strip]);
                                if block.mirrored {
                                    by_point.y = -by_point.y;
                                }
                                let option = &self.surfaces[surface];
                                for (node, weight) in strip_corners(option.nx, option.ny, row / 3) {
                                    cotangent[node] += weight * by_point;
                                }
                            }
                            jacobian.extend(
                                cotangent
                                    .iter()
                                    .flat_map(|node| [q * node.x, q * node.y, q * node.z]),
                            );
                        } else if let Some(position) =
                            geometry.iter().position(|known| &known.name == input)
                        {
                            let known = &geometry[position];
                            let entry = controls.as_ref().expect("control cotangents")[functional]
                                .iter()
                                .find(|entry| {
                                    entry.surface == known.surface && entry.control == known.control
                                })
                                .expect("every declared control");
                            if known.hinge {
                                jacobian.extend(entry.by_hinge.iter().map(|value| q * value));
                            } else {
                                jacobian.push(q * entry.by_gain);
                            }
                        } else if input == "dynamic_pressure" {
                            let value = if kind == 0 {
                                forces[strip]
                            } else {
                                moments[strip]
                            };
                            jacobian.push(value[row % 3]);
                        } else {
                            jacobian.push(q * by_scalar(functional, input));
                        }
                    }
                    let total = chained(partials, &solved, input, jacobian, &by_solved);
                    partials.insert((output.clone(), input.clone()), flat(total));
                }
                // The trimmed state does not depend on these, so the direct
                // partial is the total.
                for input in &profile_inputs {
                    let scalars = profile_scalars.as_ref().expect("profile inputs");
                    let slot = usize::from(input == "kinematic_viscosity");
                    let jacobian = (0..rows).map(|row| q * scalars[column(row)][slot]);
                    partials.insert((output.clone(), input.clone()), flat(jacobian.collect()));
                }
            }
        }

        let Some(profile_scalars) = profile_scalars else {
            return Ok(());
        };
        // `CDp`: the extra functional on the adjoint with the profile drag,
        // less the same functional without it.
        let functional = 6 * strip_count;
        let seed = &columns[functional..];
        let plain_operating = plain.operating_cotangents(seed).map_err(refused)?;
        let plain_nodes = match &nodes {
            Some(_) => Some(plain.mesh_node_cotangents(mesh, seed).map_err(refused)?),
            None => None,
        };
        let plain_controls = match &controls {
            Some(_) => Some(plain.mesh_control_cotangents(mesh, seed).map_err(refused)?),
            None => None,
        };
        let inviscid = plain.strip_loads().0;
        let profile_force: Vec3 = forces
            .iter()
            .zip(&inviscid)
            .map(|(with, without)| with - without)
            .sum();
        let coefficient = profile_force.dot(&drag) / area;
        let (sin, cos) = state.condition.alpha.sin_cos();
        let cdp_by = |name: &str| -> f64 {
            let implicit = by_scalar(functional, name) - operating_value(&plain_operating[0], name);
            match name {
                // The drag axis turns with the angle of attack.
                "alpha" => implicit + profile_force.dot(&Vec3::new(-sin, 0.0, cos)) / area,
                "reference_area" => -coefficient / area,
                _ => implicit,
            }
        };
        let by_solved: Vec<Vec<f64>> = solved.iter().map(|name| vec![cdp_by(name)]).collect();
        for input in &direct {
            let jacobian: Vec<f64> = if let Some(surface) =
                self.surfaces.iter().position(|s| &s.name == input)
            {
                let with = &nodes.as_ref().expect("node cotangents")[functional].surfaces[surface];
                let without = &plain_nodes.as_ref().expect("node cotangents")[0].surfaces[surface];
                with.iter()
                    .zip(without)
                    .flat_map(|(a, b)| [a.x - b.x, a.y - b.y, a.z - b.z])
                    .collect()
            } else if let Some(known) = geometry.iter().find(|known| &known.name == input) {
                let entry = |set: &[crate::gradients::MeshControlCotangent]| {
                    set.iter()
                        .find(|entry| {
                            entry.surface == known.surface && entry.control == known.control
                        })
                        .cloned()
                        .expect("every declared control")
                };
                let with = entry(&controls.as_ref().expect("control cotangents")[functional]);
                let without = entry(&plain_controls.as_ref().expect("control cotangents")[0]);
                if known.hinge {
                    with.by_hinge
                        .iter()
                        .zip(&without.by_hinge)
                        .map(|(a, b)| a - b)
                        .collect()
                } else {
                    vec![with.by_gain - without.by_gain]
                }
            } else {
                vec![cdp_by(input)]
            };
            let total = chained(partials, &solved, input, jacobian, &by_solved);
            partials.insert(("CDp".to_owned(), input.clone()), flat(total));
        }
        for input in &profile_inputs {
            let slot = usize::from(input == "kinematic_viscosity");
            partials.insert(
                ("CDp".to_owned(), input.clone()),
                flat(vec![profile_scalars[functional][slot]]),
            );
        }
        Ok(())
    }
}

/// The stability-axis drag direction in body axes.
fn drag_axis(alpha: f64) -> Vec3 {
    let (sin, cos) = alpha.sin_cos();
    Vec3::new(cos, 0.0, sin)
}

/// One functional's derivative with respect to a scalar operating input, by
/// the discipline's name for it; zero for an input it does not depend on.
fn operating_value(derivative: &StripLoadOperatingDerivatives, name: &str) -> f64 {
    match name {
        "alpha" => derivative.by_alpha,
        "beta" => derivative.by_beta,
        "mach" => derivative.by_mach,
        "roll_rate" => derivative.by_roll_rate,
        "pitch_rate" => derivative.by_pitch_rate,
        "yaw_rate" => derivative.by_yaw_rate,
        "moment_ref_x" => derivative.by_reference_point.x,
        "moment_ref_y" => derivative.by_reference_point.y,
        "moment_ref_z" => derivative.by_reference_point.z,
        _ => name
            .strip_prefix("control_")
            .and_then(|control| {
                derivative
                    .by_controls
                    .iter()
                    .find(|(known, _)| known == control)
            })
            .map_or(0.0, |(_, value)| *value),
    }
}

/// The four corner nodes of strip `strip` of an `nx` by `ny` surface, with
/// the weight each carries in the strip's quarter-chord point.
fn strip_corners(nx: usize, ny: usize, strip: usize) -> [(usize, f64); 4] {
    let node = |i: usize, j: usize| i * (ny + 1) + j;
    [
        (node(0, strip), LEADING),
        (node(0, strip + 1), LEADING),
        (node(nx, strip), TRAILING),
        (node(nx, strip + 1), TRAILING),
    ]
}
