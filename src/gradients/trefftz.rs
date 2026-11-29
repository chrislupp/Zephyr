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

//! Analytical circulation derivatives of Trefftz-plane outputs.

use crate::core::{EPSILON, PI, Scalar, Vec3, VecX};
use crate::error::{Result, ZephyrError};
use crate::solver::{SolutionState, VortexLattice};

const INV_2_PI: Scalar = 1.0 / (2.0 * PI);

/// Circulation derivatives of the far-field lift, side force, and induced
/// drag coefficients.
#[derive(Clone, Debug, Default)]
pub struct TrefftzCirculationGradients {
    /// `dCL_far/dGamma`.
    pub lift: VecX,
    /// `dCY_far/dGamma`.
    pub side: VecX,
    /// `dCDi/dGamma`.
    pub induced_drag: VecX,
}

/// Differentiate the same discrete Trefftz calculation used by
/// `ForceCalculator`.
#[must_use]
pub fn trefftz_circulation_gradients(
    mesh: &VortexLattice,
    solution: &SolutionState,
    reference_area: Scalar,
    core_chord_fraction: Scalar,
    core_width_fraction: Scalar,
) -> TrefftzCirculationGradients {
    let vortex_count = mesh.vortex_count();
    let strip_count = mesh.strip_count();
    let mut result = TrefftzCirculationGradients {
        lift: VecX::zeros(vortex_count),
        side: VecX::zeros(vortex_count),
        induced_drag: VecX::zeros(vortex_count),
    };
    if !solution.is_valid || strip_count == 0 || reference_area <= 0.0 {
        return result;
    }

    let mut strip_gamma = vec![0.0; strip_count];
    let mut left_yz = vec![(0.0, 0.0); strip_count];
    let mut right_yz = vec![(0.0, 0.0); strip_count];
    let mut center_yz = vec![(0.0, 0.0); strip_count];
    for (index, strip) in mesh.strips().iter().enumerate() {
        strip_gamma[index] = solution
            .circulation
            .rows(strip.first_vortex_index, strip.num_vortices)
            .sum();
        let vortex = &mesh.vortices()[strip.first_vortex_index + strip.num_vortices - 1];
        left_yz[index] = (vortex.bound_vortex_left.y, vortex.bound_vortex_left.z);
        right_yz[index] = (vortex.bound_vortex_right.y, vortex.bound_vortex_right.z);
        center_yz[index] = (
            0.5 * (left_yz[index].0 + right_yz[index].0),
            0.5 * (left_yz[index].1 + right_yz[index].1),
        );
    }

    // `kernel[target, source]` maps source strip circulation to the target
    // strip's unnormalized induced-drag velocity contraction.
    let mut kernel = vec![0.0; strip_count * strip_count];
    for target in 0..strip_count {
        let target_strip = &mesh.strips()[target];
        let dy = right_yz[target].0 - left_yz[target].0;
        let dz = right_yz[target].1 - left_yz[target].1;
        // `<` rather than `<=`, matching the primal far-field loop. The two
        // disagreed only at exactly `EPSILON`, where the primal summed a strip
        // whose circulation derivative this loop left at zero.
        if dy.hypot(dz) < EPSILON {
            continue;
        }
        for source in 0..strip_count {
            let source_strip = &mesh.strips()[source];
            let source_width = (right_yz[source].0 - left_yz[source].0)
                .hypot(right_yz[source].1 - left_yz[source].1);
            let core = if target_strip.surface_index == source_strip.surface_index {
                0.0
            } else {
                (core_chord_fraction * source_strip.chord_center)
                    .max(core_width_fraction * source_width)
            };
            let core_4 = core.powi(4);
            let dy1 = center_yz[target].0 - left_yz[source].0;
            let dy2 = center_yz[target].0 - right_yz[source].0;
            let dz1 = center_yz[target].1 - left_yz[source].1;
            let dz2 = center_yz[target].1 - right_yz[source].1;
            let radius1 = ((dy1 * dy1 + dz1 * dz1).powi(2) + core_4).sqrt();
            let radius2 = ((dy2 * dy2 + dz2 * dz2).powi(2) + core_4).sqrt();
            if radius1 <= EPSILON || radius2 <= EPSILON {
                continue;
            }
            let velocity_y = INV_2_PI * (dz1 / radius1 - dz2 / radius2);
            let velocity_z = INV_2_PI * (-dy1 / radius1 + dy2 / radius2);
            kernel[target * strip_count + source] = dz * velocity_y - dy * velocity_z;
        }
    }

    let mut strip_lift = vec![0.0; strip_count];
    let mut strip_side = vec![0.0; strip_count];
    let mut strip_drag = vec![0.0; strip_count];
    for target in 0..strip_count {
        let dy = right_yz[target].0 - left_yz[target].0;
        let dz = right_yz[target].1 - left_yz[target].1;
        strip_lift[target] = 2.0 * dy / reference_area;
        strip_side[target] = -2.0 * dz / reference_area;
        let direct: Scalar = (0..strip_count)
            .map(|source| kernel[target * strip_count + source] * strip_gamma[source])
            .sum();
        let transpose: Scalar = (0..strip_count)
            .map(|source| kernel[source * strip_count + target] * strip_gamma[source])
            .sum();
        strip_drag[target] = (direct + transpose) / reference_area;
    }

    for (strip_index, strip) in mesh.strips().iter().enumerate() {
        for vortex_index in strip.first_vortex_index..strip.first_vortex_index + strip.num_vortices
        {
            result.lift[vortex_index] = strip_lift[strip_index];
            result.side[vortex_index] = strip_side[strip_index];
            result.induced_drag[vortex_index] = strip_drag[strip_index];
        }
    }
    result
}

/// Fixed-circulation directional derivative of far-field lift, side force,
/// and induced drag with respect to lattice geometry.
#[allow(clippy::too_many_arguments)]
pub fn trefftz_geometry_jvp(
    mesh: &VortexLattice,
    solution: &SolutionState,
    reference_area: Scalar,
    core_chord_fraction: Scalar,
    core_width_fraction: Scalar,
    bound_left_direction: &[Vec3],
    bound_right_direction: &[Vec3],
    strip_chord_direction: &[Scalar],
) -> Result<[Scalar; 3]> {
    // Zero-filling a short slice returns a partial derivative that looks
    // exactly like a correct one. `strip_chord_direction` in particular was
    // never checked at all.
    if bound_left_direction.len() != mesh.vortex_count()
        || bound_right_direction.len() != mesh.vortex_count()
        || strip_chord_direction.len() != mesh.strip_count()
    {
        return Err(ZephyrError::InvalidGeometry(
            "geometry direction slices must match the lattice dimensions".into(),
        ));
    }
    if !solution.is_valid || mesh.strip_count() == 0 || reference_area <= 0.0 {
        return Ok([0.0; 3]);
    }
    let strip_count = mesh.strip_count();
    let mut gamma = vec![0.0; strip_count];
    // Trailing-edge station coordinates and their directional rates. `d_*` is
    // the derivative of the preceding quantity along the perturbation
    // direction; the circulation is held fixed, so its rate is identically zero
    // and never appears below.
    let mut y_left = vec![0.0; strip_count];
    let mut z_left = vec![0.0; strip_count];
    let mut y_right = vec![0.0; strip_count];
    let mut z_right = vec![0.0; strip_count];
    let mut d_y_left = vec![0.0; strip_count];
    let mut d_z_left = vec![0.0; strip_count];
    let mut d_y_right = vec![0.0; strip_count];
    let mut d_z_right = vec![0.0; strip_count];
    for (index, strip) in mesh.strips().iter().enumerate() {
        gamma[index] = solution
            .circulation
            .rows(strip.first_vortex_index, strip.num_vortices)
            .sum();
        let vortex_index = strip.first_vortex_index + strip.num_vortices - 1;
        let vortex = &mesh.vortices()[vortex_index];
        y_left[index] = vortex.bound_vortex_left.y;
        z_left[index] = vortex.bound_vortex_left.z;
        y_right[index] = vortex.bound_vortex_right.y;
        z_right[index] = vortex.bound_vortex_right.z;
        d_y_left[index] = bound_left_direction[vortex_index].y;
        d_z_left[index] = bound_left_direction[vortex_index].z;
        d_y_right[index] = bound_right_direction[vortex_index].y;
        d_z_right[index] = bound_right_direction[vortex_index].z;
    }
    let y_center = |i: usize| 0.5 * (y_left[i] + y_right[i]);
    let z_center = |i: usize| 0.5 * (z_left[i] + z_right[i]);
    let d_y_center = |i: usize| 0.5 * (d_y_left[i] + d_y_right[i]);
    let d_z_center = |i: usize| 0.5 * (d_z_left[i] + d_z_right[i]);

    let mut d_lift = 0.0;
    let mut d_side = 0.0;
    let mut d_drag = 0.0;
    for target in 0..strip_count {
        let target_strip = &mesh.strips()[target];
        let dy = y_right[target] - y_left[target];
        let dz = z_right[target] - z_left[target];
        // Same test as the primal far-field loop in `ForceCalculator`, so the
        // derivative includes exactly the strips the primal sums over.
        if dy.hypot(dz) < EPSILON {
            continue;
        }
        let d_dy = d_y_right[target] - d_y_left[target];
        let d_dz = d_z_right[target] - d_z_left[target];

        let (mut velocity_y, mut velocity_z) = (0.0, 0.0);
        let (mut d_velocity_y, mut d_velocity_z) = (0.0, 0.0);
        for source in 0..strip_count {
            let source_strip = &mesh.strips()[source];
            let source_dy = y_right[source] - y_left[source];
            let source_dz = z_right[source] - z_left[source];
            let d_source_dy = d_y_right[source] - d_y_left[source];
            let d_source_dz = d_z_right[source] - d_z_left[source];
            let source_width = source_dy.hypot(source_dz);
            // d|w|/dt = (w . dw/dt) / |w|, undefined only for a zero-width
            // strip, which contributes no core anyway.
            let d_source_width = if source_width > 0.0 {
                (source_dy * d_source_dy + source_dz * d_source_dz) / source_width
            } else {
                0.0
            };

            // `max` is differentiable away from the tie; the branch is taken on
            // the values so the rate follows whichever term is active, matching
            // the primal's selection exactly.
            let (core, d_core) = if target_strip.surface_index == source_strip.surface_index {
                (0.0, 0.0)
            } else {
                let chord = core_chord_fraction * source_strip.chord_center;
                let d_chord = core_chord_fraction * strip_chord_direction[source];
                let width = core_width_fraction * source_width;
                let d_width = core_width_fraction * d_source_width;
                if chord >= width {
                    (chord, d_chord)
                } else {
                    (width, d_width)
                }
            };
            let core_4 = core.powi(4);
            let d_core_4 = 4.0 * core.powi(3) * d_core;

            let dy1 = y_center(target) - y_left[source];
            let dy2 = y_center(target) - y_right[source];
            let dz1 = z_center(target) - z_left[source];
            let dz2 = z_center(target) - z_right[source];
            let d_dy1 = d_y_center(target) - d_y_left[source];
            let d_dy2 = d_y_center(target) - d_y_right[source];
            let d_dz1 = d_z_center(target) - d_z_left[source];
            let d_dz2 = d_z_center(target) - d_z_right[source];

            // r = sqrt(q^2 + c^4) with q = dy^2 + dz^2, so
            // dr/dt = (q dq/dt + c^3 dc/dt * 2) / r, written out through the
            // intermediates to keep each step readable.
            let q1 = dy1 * dy1 + dz1 * dz1;
            let q2 = dy2 * dy2 + dz2 * dz2;
            let d_q1 = 2.0 * (dy1 * d_dy1 + dz1 * d_dz1);
            let d_q2 = 2.0 * (dy2 * d_dy2 + dz2 * d_dz2);
            let radius1 = (q1 * q1 + core_4).sqrt();
            let radius2 = (q2 * q2 + core_4).sqrt();
            if radius1 > EPSILON && radius2 > EPSILON {
                let d_radius1 = 0.5 * (2.0 * q1 * d_q1 + d_core_4) / radius1;
                let d_radius2 = 0.5 * (2.0 * q2 * d_q2 + d_core_4) / radius2;
                let source_gamma = gamma[source];
                velocity_y += INV_2_PI * source_gamma * (dz1 / radius1 - dz2 / radius2);
                velocity_z += INV_2_PI * source_gamma * (-dy1 / radius1 + dy2 / radius2);
                // Quotient rule on each of the four dz/r and dy/r terms.
                d_velocity_y += INV_2_PI
                    * source_gamma
                    * ((d_dz1 * radius1 - dz1 * d_radius1) / (radius1 * radius1)
                        - (d_dz2 * radius2 - dz2 * d_radius2) / (radius2 * radius2));
                d_velocity_z += INV_2_PI
                    * source_gamma
                    * (-(d_dy1 * radius1 - dy1 * d_radius1) / (radius1 * radius1)
                        + (d_dy2 * radius2 - dy2 * d_radius2) / (radius2 * radius2));
            }
        }
        // The reference area is not a design variable here, so it scales the
        // rate the same way it scales the value.
        let target_gamma = gamma[target];
        d_lift += 2.0 * target_gamma * d_dy / reference_area;
        d_side -= 2.0 * target_gamma * d_dz / reference_area;
        d_drag += target_gamma
            * (d_dz * velocity_y + dz * d_velocity_y - d_dy * velocity_z - dy * d_velocity_z)
            / reference_area;
    }
    Ok([d_lift, d_side, d_drag])
}

/// Cotangents of the Trefftz-plane geometry with circulation held fixed,
/// returned by [`trefftz_geometry_vjp`].
///
/// These are cotangents of the lattice quantities [`trefftz_geometry_jvp`]
/// takes directions in, so `<cotangent, direction>` equals
/// `seed . trefftz_geometry_jvp(direction)`. The far-field sweep only reads
/// each strip's last chordwise vortex, so every other endpoint entry is zero,
/// and only the `y` and `z` components are ever nonzero.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct TrefftzGeometryCotangent {
    /// With respect to each vortex's left bound-vortex endpoint, in vortex
    /// order.
    pub bound_left: Vec<Vec3>,
    /// With respect to each vortex's right bound-vortex endpoint, in vortex
    /// order.
    pub bound_right: Vec<Vec3>,
    /// With respect to each strip's centre chord, in strip order. The chord
    /// enters only through the cross-surface core radius.
    pub strip_chord: Vec<Scalar>,
}

/// Transpose of [`trefftz_geometry_jvp`]: the geometry cotangents of a
/// weighted sum of far-field lift, side force, and induced drag, with
/// circulation held fixed.
///
/// `seed` is ordered `[CL_far, CY_far, CDi]`, the order
/// [`trefftz_geometry_jvp`] returns. One call gives the sensitivity to every
/// endpoint and strip chord at once, where the forward product needs one call
/// per direction. The reference area and core fractions are constants. The
/// cross-surface core radius takes whichever of its chord and width terms is
/// active in the primal, preferring the chord at a tie, so at that nonsmooth
/// point this is the derivative of the chosen branch.
///
/// # Errors
///
/// Returns an error if any seed component is not finite.
pub fn trefftz_geometry_vjp(
    mesh: &VortexLattice,
    solution: &SolutionState,
    reference_area: Scalar,
    core_chord_fraction: Scalar,
    core_width_fraction: Scalar,
    seed: [Scalar; 3],
) -> Result<TrefftzGeometryCotangent> {
    if seed.iter().any(|value| !value.is_finite()) {
        return Err(ZephyrError::InvalidGeometry(
            "Trefftz seed components must be finite".into(),
        ));
    }
    let mut cotangent = TrefftzGeometryCotangent {
        bound_left: vec![Vec3::zeros(); mesh.vortex_count()],
        bound_right: vec![Vec3::zeros(); mesh.vortex_count()],
        strip_chord: vec![0.0; mesh.strip_count()],
    };
    accumulate_trefftz_geometry_vjp(
        mesh,
        solution,
        reference_area,
        core_chord_fraction,
        core_width_fraction,
        seed,
        &mut cotangent.bound_left,
        &mut cotangent.bound_right,
        &mut cotangent.strip_chord,
    );
    Ok(cotangent)
}

/// Reverse of the fixed-circulation Trefftz-plane sweep, added into existing
/// cotangent arrays sized by vortex and strip count.
///
/// Mirrors `trefftz_geometry_jvp` term for term; the strip trailing-edge
/// coordinates and the strip chord (through the core radius) are the only
/// geometry it sees.
#[allow(clippy::too_many_arguments)]
pub(crate) fn accumulate_trefftz_geometry_vjp(
    mesh: &VortexLattice,
    solution: &SolutionState,
    reference_area: Scalar,
    core_chord_fraction: Scalar,
    core_width_fraction: Scalar,
    seed: [Scalar; 3],
    bound_left: &mut [Vec3],
    bound_right: &mut [Vec3],
    strip_chord: &mut [Scalar],
) {
    let strip_count = mesh.strip_count();
    if !solution.is_valid || strip_count == 0 || reference_area <= 0.0 {
        return;
    }
    let [lift_seed, side_seed, drag_seed] = seed;
    let mut gamma = vec![0.0; strip_count];
    let mut y_left = vec![0.0; strip_count];
    let mut z_left = vec![0.0; strip_count];
    let mut y_right = vec![0.0; strip_count];
    let mut z_right = vec![0.0; strip_count];
    for (index, strip) in mesh.strips().iter().enumerate() {
        gamma[index] = solution
            .circulation
            .rows(strip.first_vortex_index, strip.num_vortices)
            .sum();
        let vortex = &mesh.vortices()[strip.first_vortex_index + strip.num_vortices - 1];
        y_left[index] = vortex.bound_vortex_left.y;
        z_left[index] = vortex.bound_vortex_left.z;
        y_right[index] = vortex.bound_vortex_right.y;
        z_right[index] = vortex.bound_vortex_right.z;
    }
    let y_center = |i: usize| 0.5 * (y_left[i] + y_right[i]);
    let z_center = |i: usize| 0.5 * (z_left[i] + z_right[i]);
    let kernel = |target: usize, source: usize| {
        trefftz_kernel(
            mesh,
            target,
            source,
            [y_left[source], z_left[source]],
            [y_right[source], z_right[source]],
            [y_center(target), z_center(target)],
            core_chord_fraction,
            core_width_fraction,
        )
    };

    let mut c_y_left = vec![0.0; strip_count];
    let mut c_z_left = vec![0.0; strip_count];
    let mut c_y_right = vec![0.0; strip_count];
    let mut c_z_right = vec![0.0; strip_count];
    let mut c_chord = vec![0.0; strip_count];

    for target in 0..strip_count {
        let dy = y_right[target] - y_left[target];
        let dz = z_right[target] - z_left[target];
        // Same test as the primal and the forward product, so the cotangent
        // covers exactly the strips they sum over.
        if dy.hypot(dz) < EPSILON {
            continue;
        }
        let target_gamma = gamma[target];

        // Far-field lift and side force, 2 Gamma dy / S and -2 Gamma dz / S,
        // depend on the strip width alone.
        let by_lift = 2.0 * lift_seed * target_gamma / reference_area;
        let by_side = -2.0 * side_seed * target_gamma / reference_area;
        c_y_right[target] += by_lift;
        c_y_left[target] -= by_lift;
        c_z_right[target] += by_side;
        c_z_left[target] -= by_side;

        if drag_seed == 0.0 {
            continue;
        }

        // Primal induced velocity at this strip, needed by the width terms.
        let (mut velocity_y, mut velocity_z) = (0.0, 0.0);
        for (source, source_gamma) in gamma.iter().enumerate() {
            let Some(kernel) = kernel(target, source) else {
                continue;
            };
            velocity_y += INV_2_PI
                * source_gamma
                * (kernel.dz1 / kernel.radius1 - kernel.dz2 / kernel.radius2);
            velocity_z += INV_2_PI
                * source_gamma
                * (-kernel.dy1 / kernel.radius1 + kernel.dy2 / kernel.radius2);
        }

        // Explicit width terms of Gamma (dz v_y - dy v_z) / S.
        let by_dz = drag_seed * target_gamma * velocity_y / reference_area;
        let by_dy = -drag_seed * target_gamma * velocity_z / reference_area;
        c_z_right[target] += by_dz;
        c_z_left[target] -= by_dz;
        c_y_right[target] += by_dy;
        c_y_left[target] -= by_dy;

        // Reverse of the induced-velocity accumulation.
        let weight_y = drag_seed * target_gamma * dz / reference_area;
        let weight_z = -drag_seed * target_gamma * dy / reference_area;
        for source in 0..strip_count {
            let Some(kernel) = kernel(target, source) else {
                continue;
            };
            let scale = INV_2_PI * gamma[source];
            let (radius1, radius2) = (kernel.radius1, kernel.radius2);
            let mut c_dz1 = scale * weight_y / radius1;
            let mut c_dy1 = -scale * weight_z / radius1;
            let mut c_dz2 = -scale * weight_y / radius2;
            let mut c_dy2 = scale * weight_z / radius2;
            let c_radius1 =
                scale * (weight_z * kernel.dy1 - weight_y * kernel.dz1) / (radius1 * radius1);
            let c_radius2 =
                scale * (weight_y * kernel.dz2 - weight_z * kernel.dy2) / (radius2 * radius2);

            // radius = sqrt(q^2 + core^4), so dr = (q dq + 0.5 d(core^4)) / r
            // and dq = 2 (dy d_dy + dz d_dz).
            let c_q1 = c_radius1 * kernel.q1 / radius1;
            let c_q2 = c_radius2 * kernel.q2 / radius2;
            c_dy1 += 2.0 * kernel.dy1 * c_q1;
            c_dz1 += 2.0 * kernel.dz1 * c_q1;
            c_dy2 += 2.0 * kernel.dy2 * c_q2;
            c_dz2 += 2.0 * kernel.dz2 * c_q2;

            let c_core =
                4.0 * kernel.core.powi(3) * 0.5 * (c_radius1 / radius1 + c_radius2 / radius2);
            match kernel.core_source {
                CoreSource::None => {}
                CoreSource::Chord => c_chord[source] += core_chord_fraction * c_core,
                CoreSource::Width => {
                    let source_dy = y_right[source] - y_left[source];
                    let source_dz = z_right[source] - z_left[source];
                    let width = source_dy.hypot(source_dz);
                    if width > 0.0 {
                        let by_width = core_width_fraction * c_core / width;
                        c_y_right[source] += by_width * source_dy;
                        c_y_left[source] -= by_width * source_dy;
                        c_z_right[source] += by_width * source_dz;
                        c_z_left[source] -= by_width * source_dz;
                    }
                }
            }

            // The offsets are taken from the target centre to each source
            // endpoint, so the centre collects half of both.
            let center_y = 0.5 * (c_dy1 + c_dy2);
            let center_z = 0.5 * (c_dz1 + c_dz2);
            c_y_left[target] += center_y;
            c_y_right[target] += center_y;
            c_z_left[target] += center_z;
            c_z_right[target] += center_z;
            c_y_left[source] -= c_dy1;
            c_y_right[source] -= c_dy2;
            c_z_left[source] -= c_dz1;
            c_z_right[source] -= c_dz2;
        }
    }

    for (index, strip) in mesh.strips().iter().enumerate() {
        let vortex_index = strip.first_vortex_index + strip.num_vortices - 1;
        bound_left[vortex_index].y += c_y_left[index];
        bound_left[vortex_index].z += c_z_left[index];
        bound_right[vortex_index].y += c_y_right[index];
        bound_right[vortex_index].z += c_z_right[index];
        strip_chord[index] += c_chord[index];
    }
}

/// Which quantity set the source strip's core radius, so the reverse sweep
/// sends the sensitivity to the same place the forward one took it from.
#[derive(Clone, Copy, PartialEq, Eq)]
enum CoreSource {
    None,
    Chord,
    Width,
}

/// Primal Trefftz-plane geometry shared by the velocity and reverse loops.
struct TrefftzKernel {
    dy1: Scalar,
    dy2: Scalar,
    dz1: Scalar,
    dz2: Scalar,
    q1: Scalar,
    q2: Scalar,
    radius1: Scalar,
    radius2: Scalar,
    core: Scalar,
    core_source: CoreSource,
}

/// Offsets and regularized radii from a target strip centre to a source
/// strip's trailing-edge endpoints, all as `[y, z]`. `None` where the primal
/// skips the pair.
#[allow(clippy::too_many_arguments)]
fn trefftz_kernel(
    mesh: &VortexLattice,
    target: usize,
    source: usize,
    source_left: [Scalar; 2],
    source_right: [Scalar; 2],
    target_center: [Scalar; 2],
    core_chord_fraction: Scalar,
    core_width_fraction: Scalar,
) -> Option<TrefftzKernel> {
    let target_strip = &mesh.strips()[target];
    let source_strip = &mesh.strips()[source];
    let source_width = (source_right[0] - source_left[0]).hypot(source_right[1] - source_left[1]);
    let (core, core_source) = if target_strip.surface_index == source_strip.surface_index {
        (0.0, CoreSource::None)
    } else {
        let chord = core_chord_fraction * source_strip.chord_center;
        let width = core_width_fraction * source_width;
        if chord >= width {
            (chord, CoreSource::Chord)
        } else {
            (width, CoreSource::Width)
        }
    };
    let core_4 = core.powi(4);
    let dy1 = target_center[0] - source_left[0];
    let dy2 = target_center[0] - source_right[0];
    let dz1 = target_center[1] - source_left[1];
    let dz2 = target_center[1] - source_right[1];
    let q1 = dy1 * dy1 + dz1 * dz1;
    let q2 = dy2 * dy2 + dz2 * dz2;
    let radius1 = (q1 * q1 + core_4).sqrt();
    let radius2 = (q2 * q2 + core_4).sqrt();
    (radius1 > EPSILON && radius2 > EPSILON).then_some(TrefftzKernel {
        dy1,
        dy2,
        dz1,
        dz2,
        q1,
        q2,
        radius1,
        radius2,
        core,
        core_source,
    })
}
