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

//! The horseshoe kernel for one lane or four, and the packed column fill.
//!
//! [`horseshoe_velocity`] is the velocity a unit horseshoe vortex induces,
//! with the Leishman `R⁴` core and a Prandtl-Glauert stretch of `x`:
//!
//! ```text
//! V = (a x b) T / (4 pi)   +   trailing legs
//! T = [ (b.b - a.b) / (|b|^4 + c^4)^(1/4)
//!     + (a.a - a.b) / (|a|^4 + c^4)^(1/4) ] / sqrt(|a x b|^4 + L^4 c^4)
//! leg from p:  (0, p_z, -p_y) (1 - p_x/|p|) / sqrt((p_y^2 + p_z^2)^2 + c^4)
//! ```
//!
//! with `a`, `b` the vectors from the field point to the bound endpoints and
//! `L^2 = |a - b|^2`. It is written once against [`Lane`]. Instantiated for
//! `f64` it is the public
//! [`horseshoe_vortex_velocity`](super::horseshoe_vortex_velocity);
//! instantiated for `f64x4` it evaluates four field points per step, which is
//! how [`fill_column`] fills a column of the influence operators.
//!
//! # What is exact
//!
//! Three properties hold bit for bit, and the tests check each:
//!
//! - **Packed is scalar.** Every lane of a packed step is the scalar kernel's
//!   result for that lane alone. The lane operations round each lane on its
//!   own, and the two places a packed step decides something for all four
//!   lanes together choose between expressions that evaluate to the same bits.
//! - **Reflection.** Mirroring the field point and the horseshoe in `y`, with
//!   the bound endpoints swapped as a mirrored panel has them, negates the
//!   `y` velocity and changes nothing else. Reflection reuse in assembly rests
//!   on this. It holds because every sum the kernel forms is either unchanged
//!   by the swap or commuted by it, never re-associated: the two trailing legs
//!   are summed with each other before they join the bound segment, and each
//!   shared reciprocal is taken of a product the swap only commutes.
//! - **No operation for a result already known.** At Mach zero the
//!   Prandtl-Glauert factor is one and the stretch is skipped (`UNIT_PG`).
//!   Where a core term is lost to rounding, `fl(s·s + c) == fl(s·s)`, the
//!   regularized root `sqrt(s·s + c)` is `s` exactly: in binary floating point
//!   the square root of a rounded square returns the number squared, whenever
//!   the square neither underflows nor overflows (S. Boldo, "Stupid is as
//!   stupid does: taking the square root of the square of a floating-point
//!   number", 2015). [`core_term_is_lost`] tests exactly that condition.
//!
//! # Shared reciprocals, and their rounding error
//!
//! The kernel's cost is its divisions. The formula above has seven quotients,
//! plus three divisions by the Prandtl-Glauert factor.
//! Each quotient `x / d` is evaluated as `x * r`, with `r` a reciprocal of `d`,
//! and the reciprocals of several denominators are taken from one division of
//! their product:
//!
//! ```text
//! r = 1 / (d1 d2)        1/d1 = d2 r        1/d2 = d1 r
//! ```
//!
//! That leaves two divisions per kernel: one for the bound segment, whose two
//! quotients are first put over their common denominator, and one for the two
//! trailing legs. Every term is the formula's own and every sum adds the same
//! terms, up to a common positive factor; nothing is approximated, truncated
//! or reordered.
//!
//! What changes is rounding. A quotient rounded once becomes a product of
//! values rounded up to five times, so a result can differ from the divided
//! form in its last few bits: a few parts in 10¹⁶ of the terms it sums. That
//! is bounded, and both the bound and the actual error are checked rather
//! than assumed. The tests keep the divided form this kernel replaced, and
//!
//! - run both through an arithmetic that carries, with every value, a
//!   rigorous bound on its distance from the exactly evaluated formula, and
//!   assert on randomized and degenerate inputs that the two forms agree to
//!   within their bounds, and that this kernel's bound is at most
//!   `ROUNDING_UNITS` units of roundoff (one unit is `2⁻⁵³`, about
//!   `1.1e-16`) of the magnitude of the terms summed, the usual measure for
//!   a sum that can cancel, and never more than `ROUNDING_GROWTH` times the
//!   divided form's bound, which is itself 27 such units;
//! - evaluate the formula in twice the precision, and assert that each form's
//!   actual error lies within its bound;
//! - measure the actual error of every influence of a wing-and-tail lattice
//!   against that reference: it is the same for both forms, `1.8e-12` of a
//!   pair's largest velocity component at worst and `8.9e-14` in the root
//!   mean square. The worst cases belong to the formula, whose bound-segment
//!   quotients nearly cancel far from a panel, not to either way of
//!   evaluating it.
//!
//! The bounds hold for geometry whose lengths lie between `1e-30` and `1e30`
//! in whatever unit the model uses. Outside roughly `1e-38` to `1e38` the
//! eighth powers of length the formula forms leave the range of a double, as
//! they did in the divided form.

use wide::f64x4;

use crate::core::{EPSILON, PI, Scalar, Vec3};

use super::lanes::{LANES, Lane, load};

const INV_4_PI: Scalar = 1.0 / (4.0 * PI);

/// Certified rounding-error bound of the kernel, in units of roundoff
/// (`2⁻⁵³`, about `1.1e-16`) of the magnitude of the terms each result sums.
/// Asserted by the tests, which observe at most 35.7; the divided form's is
/// 27.3.
#[cfg(test)]
const ROUNDING_UNITS: Scalar = 40.0;

/// Largest factor by which sharing reciprocals may raise the certified bound
/// of any single component over the divided form's. Both bounds are a few
/// units of roundoff; this is their ratio, not an error in the result.
/// Asserted by the tests, which observe at most 2.13.
#[cfg(test)]
const ROUNDING_GROWTH: Scalar = 2.5;

/// Smallest rounded square [`core_term_is_lost`] accepts.
///
/// `sqrt(fl(s·s)) == s` needs the exact square to be at least the smallest
/// normal number, so that it is rounded at full precision. A rounded square of
/// at least twice that guarantees it: rounding moves a value by less than one
/// part in 2⁵³.
const EXACT_SQUARE_MIN: Scalar = 2.0 * Scalar::MIN_POSITIVE;

/// `core_radius⁴`.
#[inline(always)]
fn core_four(core_radius: Scalar) -> Scalar {
    let core_sq = core_radius * core_radius;
    core_sq * core_sq
}

/// Whether, in every lane, `sum` is `square` unchanged and `square` is the
/// correctly rounded square of a number its square root recovers exactly.
///
/// `sum` is `square` plus a non-negative regularization. The comparison fails
/// for a NaN and the range test for a zero, subnormal or infinite square, so
/// every such lane keeps the square root.
#[inline(always)]
fn core_term_is_lost<T: Lane>(square: T, sum: T) -> bool {
    T::exact_substitution()
        && T::all(
            sum.eq(square)
                & square.ge(T::splat(EXACT_SQUARE_MIN))
                & square.le(T::splat(Scalar::MAX)),
        )
}

/// `sqrt(sum)` for `sum = square + regularization` with `square = base·base`:
/// `base` itself where the regularization is lost to rounding.
#[inline(always)]
fn regularized_root<T: Lane>(base: T, square: T, sum: T) -> T {
    if core_term_is_lost(square, sum) {
        base
    } else {
        sum.sqrt()
    }
}

/// Velocity induced by a unit horseshoe, lane by lane.
///
/// `inv_pg` is the reciprocal of the Prandtl-Glauert factor; with `UNIT_PG`
/// the caller asserts the factor is exactly one and `inv_pg` is not read.
/// `core_4` is [`core_four`] of the core radius. `include_bound` holds in the
/// lanes whose bound segment is included.
#[inline(always)]
fn horseshoe_velocity<T: Lane, const UNIT_PG: bool>(
    field: [T; 3],
    left: [T; 3],
    right: [T; 3],
    inv_pg: T,
    core_4: T,
    include_bound: T::Mask,
) -> [T; 3] {
    let zero = T::splat(0.0);
    let one = T::splat(1.0);
    let (ax, bx) = if UNIT_PG {
        (left[0] - field[0], right[0] - field[0])
    } else {
        (
            (left[0] - field[0]) * inv_pg,
            (right[0] - field[0]) * inv_pg,
        )
    };
    let (ay, az) = (left[1] - field[1], left[2] - field[2]);
    let (by, bz) = (right[1] - field[1], right[2] - field[2]);
    let a_sq = ax * ax + ay * ay + az * az;
    let b_sq = bx * bx + by * by + bz * bz;
    // A trailing leg only has to avoid `0 / 0`: only an exactly coincident
    // endpoint is degenerate, at any scale.
    let a_on = a_sq.gt(zero);
    let b_on = b_sq.gt(zero);

    // The bound segment is kept where it is requested, neither endpoint is
    // the field point, and the two are not collinear with it. The last test is
    // `sin²θ > EPSILON`, a dimensionless ratio, so the kernel does not depend
    // on the unit the model is expressed in.
    let cx = ay * bz - az * by;
    let cy = az * bx - ax * bz;
    let cz = ax * by - ay * bx;
    let cross_sq = cx * cx + cy * cy + cz * cz;
    let bound = include_bound & a_on & b_on & cross_sq.gt(T::splat(EPSILON) * a_sq * b_sq);
    let dot = ax * bx + ay * by + az * bz;
    let length_sq = a_sq + b_sq - T::splat(2.0) * dot;

    // The denominators. Each is one wherever the term it divides is dropped,
    // so that a zero there cannot reach a reciprocal it shares with a term
    // that is kept.
    //
    // Endpoint distances `|p|`, and the regularized ones `(|p|⁴ + c⁴)^(1/4)`,
    // which are the distances themselves where the core term is lost.
    let a_mag = T::select(a_on, a_sq.sqrt(), one);
    let b_mag = T::select(b_on, b_sq.sqrt(), one);
    let a_4 = a_sq * a_sq;
    let b_4 = b_sq * b_sq;
    let (a_regularized, b_regularized) = (a_4 + core_4, b_4 + core_4);
    let (root_a, root_b) =
        if core_term_is_lost(a_4, a_regularized) && core_term_is_lost(b_4, b_regularized) {
            (a_mag, b_mag)
        } else {
            (
                T::select(a_on, a_regularized.sqrt().sqrt(), one),
                T::select(b_on, b_regularized.sqrt().sqrt(), one),
            )
        };
    // Bound segment: `sqrt(|a x b|⁴ + L⁴ c⁴)`.
    let cross_4 = cross_sq * cross_sq;
    let den = T::select(
        bound,
        regularized_root(cross_sq, cross_4, cross_4 + length_sq * length_sq * core_4),
        one,
    );
    // Trailing legs: `sqrt((p_y² + p_z²)² + c⁴)`.
    let axis_a = ay * ay + az * az;
    let axis_a_sq = axis_a * axis_a;
    let den_a = T::select(
        a_on,
        regularized_root(axis_a, axis_a_sq, axis_a_sq + core_4),
        one,
    );
    let axis_b = by * by + bz * bz;
    let axis_b_sq = axis_b * axis_b;
    let den_b = T::select(
        b_on,
        regularized_root(axis_b, axis_b_sq, axis_b_sq + core_4),
        one,
    );

    // Two divisions serve every quotient.
    //
    // The bound segment's two quotients share the denominator
    // `root_a root_b den`, so its factor
    //
    //     T = (n_b / root_b + n_a / root_a) / den
    //       = (n_b root_a + n_a root_b) / (root_a root_b den)
    //
    // needs one reciprocal. The sum is the same sum, scaled by the positive
    // `root_a root_b`, and it is formed before the reciprocal multiplies it,
    // so a cancellation in it sees no more rounding than it did.
    let factor = T::quotients_over(b_sq - dot, root_b, a_sq - dot, root_a, den);
    let u = T::select(bound, cx * factor, zero);
    let v = T::select(bound, cy * factor, zero);
    let w = T::select(bound, cz * factor, zero);

    // Each trailing leg carries `(1 - p_x/|p|) / den_p`. The legs' four
    // denominators share the other division. It is kept apart from the bound
    // segment's: with a zero core radius a leg's denominator vanishes on its
    // axis, and the infinity that makes of the legs must not reach the bound
    // segment.
    let [inv_a, inv_den_a, inv_b, inv_den_b] = T::reciprocals(a_mag, den_a, b_mag, den_b);

    // The two trailing legs are summed with each other first, then added to
    // the bound contribution. A mirrored panel is evaluated with its bound
    // endpoints swapped, which swaps the legs; summing them pairwise keeps the
    // three terms associated the same way either way round.
    //
    // `0.0 - x` rather than `-x` for the `w` legs: the two are identical for
    // every finite non-zero value, but unary negation maps `+0.0` to `-0.0`,
    // which would leave the reflected and directly evaluated forms differing
    // in the sign of zero.
    let factor_a = -(one - ax * inv_a) * inv_den_a;
    let leg_a_v = T::select(a_on, az * factor_a, zero);
    let leg_a_w = T::select(a_on, zero - ay * factor_a, zero);
    let factor_b = (one - bx * inv_b) * inv_den_b;
    let leg_b_v = T::select(b_on, bz * factor_b, zero);
    let leg_b_w = T::select(b_on, zero - by * factor_b, zero);
    let v = v + (leg_a_v + leg_b_v);
    let w = w + (leg_a_w + leg_b_w);

    let scale = T::splat(INV_4_PI);
    if UNIT_PG {
        [u * scale, v * scale, w * scale]
    } else {
        [u * scale * inv_pg, v * scale, w * scale]
    }
}

/// [`horseshoe_velocity`] for one field point and one horseshoe: the body of
/// the public [`horseshoe_vortex_velocity`](super::horseshoe_vortex_velocity),
/// and bit for bit what the packed column fill writes for the same pair.
#[inline]
pub(crate) fn horseshoe_velocity_at(
    field_point: &Vec3,
    bound_left: &Vec3,
    bound_right: &Vec3,
    prandtl_glauert_factor: Scalar,
    core_radius: Scalar,
    include_bound: bool,
) -> Vec3 {
    let array = |v: &Vec3| [v.x, v.y, v.z];
    let (field, left, right) = (array(field_point), array(bound_left), array(bound_right));
    let core_4 = core_four(core_radius);
    let velocity = if prandtl_glauert_factor == 1.0 {
        horseshoe_velocity::<Scalar, true>(field, left, right, 1.0, core_4, include_bound)
    } else {
        horseshoe_velocity::<Scalar, false>(
            field,
            left,
            right,
            1.0 / prandtl_glauert_factor,
            core_4,
            include_bound,
        )
    };
    Vec3::new(velocity[0], velocity[1], velocity[2])
}

/// One field point of an assembly pass.
pub(crate) struct Target {
    /// Row of the operators this target fills.
    pub row: usize,
    pub point: Vec3,
    /// Normal the velocity is contracted with for the normalwash entry.
    pub normal: Vec3,
    pub component: usize,
}

/// The field points of an assembly pass in structure-of-arrays form.
///
/// Every coordinate slice is padded to a multiple of [`LANES`] by repeating
/// the last target, so each packed step loads four valid points. `rows` is
/// not padded: it says which lanes of the last step are real.
pub(crate) struct Targets {
    rows: Vec<usize>,
    x: Vec<Scalar>,
    y: Vec<Scalar>,
    z: Vec<Scalar>,
    normal_x: Vec<Scalar>,
    normal_y: Vec<Scalar>,
    normal_z: Vec<Scalar>,
    /// Component index of each target, as a double so it compares packed.
    component: Vec<Scalar>,
    /// Row of each target as a double; `-1.0` in the padding, which no row
    /// equals.
    row_id: Vec<Scalar>,
}

impl Targets {
    pub(crate) fn new(targets: impl Iterator<Item = Target>) -> Self {
        let mut result = Self {
            rows: Vec::new(),
            x: Vec::new(),
            y: Vec::new(),
            z: Vec::new(),
            normal_x: Vec::new(),
            normal_y: Vec::new(),
            normal_z: Vec::new(),
            component: Vec::new(),
            row_id: Vec::new(),
        };
        for target in targets {
            result.rows.push(target.row);
            result.x.push(target.point.x);
            result.y.push(target.point.y);
            result.z.push(target.point.z);
            result.normal_x.push(target.normal.x);
            result.normal_y.push(target.normal.y);
            result.normal_z.push(target.normal.z);
            result.component.push(target.component as Scalar);
            result.row_id.push(target.row as Scalar);
        }
        let padded = result.rows.len().next_multiple_of(LANES);
        for values in [
            &mut result.x,
            &mut result.y,
            &mut result.z,
            &mut result.normal_x,
            &mut result.normal_y,
            &mut result.normal_z,
            &mut result.component,
        ] {
            let last = values.last().copied().unwrap_or(0.0);
            values.resize(padded, last);
        }
        result.row_id.resize(padded, -1.0);
        result
    }
}

/// A reflected copy of a source horseshoe, added to its column.
#[derive(Clone, Copy)]
pub(crate) struct Image {
    pub left: Vec3,
    pub right: Vec3,
    /// Whether the image's velocity is subtracted rather than added.
    pub negate: bool,
    /// Field point at which the image's bound segment is dropped: targets
    /// within `sqrt(EPSILON)` of it see only the trailing legs.
    pub skip_bound_at: Option<Vec3>,
}

/// One source horseshoe and everything a column of the operators reads.
pub(crate) struct Column<'a> {
    pub left: Vec3,
    pub right: Vec3,
    /// Core radius seen from a target on the source's own component.
    pub core_same: Scalar,
    /// Core radius seen from a target on any other component.
    pub core_other: Scalar,
    pub component: usize,
    pub prandtl_glauert_factor: Scalar,
    /// Row whose own bound segment is excluded, for a bound-centre pass.
    pub self_row: Option<usize>,
    /// Images added to the direct horseshoe, in order.
    pub images: &'a [Image],
}

/// Fills one source column of the velocity operator, and of the normalwash
/// matrix with `WITH_AIC`, at every target. Returns whether every normalwash
/// entry written is finite (trivially true without `WITH_AIC`).
///
/// Per entry this is the scalar kernel's operations in its order: the direct
/// horseshoe first, each image added to it in turn, then the contraction
/// `vx·nx + vy·ny + vz·nz`. Every entry is bit for bit what
/// [`horseshoe_velocity_at`] gives for the same pair.
pub(crate) fn fill_column<const WITH_AIC: bool>(
    targets: &Targets,
    column: &Column<'_>,
    velocity_column: &mut [Scalar],
    aic_column: &mut [Scalar],
) -> bool {
    if column.prandtl_glauert_factor == 1.0 {
        fill::<true, WITH_AIC>(targets, column, velocity_column, aic_column)
    } else {
        fill::<false, WITH_AIC>(targets, column, velocity_column, aic_column)
    }
}

fn fill<const UNIT_PG: bool, const WITH_AIC: bool>(
    targets: &Targets,
    column: &Column<'_>,
    velocity_column: &mut [Scalar],
    aic_column: &mut [Scalar],
) -> bool {
    let splat = f64x4::splat;
    let splat3 = |v: &Vec3| [splat(v.x), splat(v.y), splat(v.z)];
    let every_lane = <f64x4 as Lane>::mask_true();
    let core_4_same = splat(core_four(column.core_same));
    let core_4_other = splat(core_four(column.core_other));
    let component = splat(column.component as Scalar);
    let inv_pg = splat(1.0 / column.prandtl_glauert_factor);
    let left = splat3(&column.left);
    let right = splat3(&column.right);
    let self_row = column.self_row.map(|row| splat(row as Scalar));

    let mut all_finite = true;
    for (group, rows) in targets.rows.chunks(LANES).enumerate() {
        let base = group * LANES;
        let field = [
            load(&targets.x[base..]),
            load(&targets.y[base..]),
            load(&targets.z[base..]),
        ];
        let core_4 = load(&targets.component[base..])
            .simd_eq(component)
            .blend(core_4_same, core_4_other);
        let include_bound = match self_row {
            Some(row) => load(&targets.row_id[base..]).simd_ne(row),
            None => every_lane,
        };
        let mut velocity =
            horseshoe_velocity::<f64x4, UNIT_PG>(field, left, right, inv_pg, core_4, include_bound);
        for image in column.images {
            let include_bound = match &image.skip_bound_at {
                Some(point) => {
                    let dx = field[0] - splat(point.x);
                    let dy = field[1] - splat(point.y);
                    let dz = field[2] - splat(point.z);
                    let distance_sq = dx * dx + dy * dy + dz * dz;
                    <f64x4 as Lane>::mask_not(distance_sq.simd_lt(splat(EPSILON)))
                }
                None => every_lane,
            };
            let contribution = horseshoe_velocity::<f64x4, UNIT_PG>(
                field,
                splat3(&image.left),
                splat3(&image.right),
                inv_pg,
                core_4,
                include_bound,
            );
            for (total, part) in velocity.iter_mut().zip(contribution) {
                *total = if image.negate {
                    *total + (-part)
                } else {
                    *total + part
                };
            }
        }

        let u = velocity[0].to_array();
        let v = velocity[1].to_array();
        let w = velocity[2].to_array();
        if WITH_AIC {
            let entry = (velocity[0] * load(&targets.normal_x[base..])
                + velocity[1] * load(&targets.normal_y[base..])
                + velocity[2] * load(&targets.normal_z[base..]))
            .to_array();
            for (lane, &row) in rows.iter().enumerate() {
                aic_column[row] = entry[lane];
                all_finite &= entry[lane].is_finite();
            }
        }
        for (lane, &row) in rows.iter().enumerate() {
            velocity_column[3 * row] = u[lane];
            velocity_column[3 * row + 1] = v[lane];
            velocity_column[3 * row + 2] = w[lane];
        }
    }
    all_finite
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::ops::{Add, Div, Mul, Neg, Sub};

    // ---------------------------------------------------------------------
    // The kernel before its quotients shared reciprocals.
    // ---------------------------------------------------------------------

    /// `horseshoe_vortex_velocity` as it stood before the packed kernel and
    /// before shared reciprocals, verbatim: one division per quotient, on
    /// nalgebra vectors. The origin of the chain of equalities below.
    fn original_kernel(
        field_point: &Vec3,
        bound_left: &Vec3,
        bound_right: &Vec3,
        prandtl_glauert_factor: Scalar,
        core_radius: Scalar,
        include_bound: bool,
    ) -> Vec3 {
        let a = Vec3::new(
            (bound_left.x - field_point.x) / prandtl_glauert_factor,
            bound_left.y - field_point.y,
            bound_left.z - field_point.z,
        );
        let b = Vec3::new(
            (bound_right.x - field_point.x) / prandtl_glauert_factor,
            bound_right.y - field_point.y,
            bound_right.z - field_point.z,
        );
        let a_sq = a.norm_squared();
        let b_sq = b.norm_squared();
        let a_mag = a_sq.sqrt();
        let b_mag = b_sq.sqrt();
        let core_sq = core_radius * core_radius;
        let core_4 = core_sq * core_sq;

        // Degeneracy tests are dimensionless ratios, not comparisons against an
        // absolute length.
        //
        // `cross_sq` is a length⁴ quantity and `a_mag * b_mag` a length², so
        // testing either against a fixed `EPSILON` makes the kernel depend on the
        // unit the model is expressed in: at millimetre scale `|a×b|²` falls below
        // 1e-12 for ordinary panels and the bound leg is silently dropped, which
        // moved every AIC entry by several percent with no error reported.
        //
        // `cross_sq > EPSILON * a_sq * b_sq` is `sin²θ > EPSILON`, the collinearity
        // test that was intended. It is invariant under a uniform rescaling of the
        // geometry and agrees with the previous threshold at unit scale, where
        // `a_sq * b_sq ≈ 1`. `core_radius` is itself derived from panel size, so
        // the `core_4` terms already scale correctly and need no change.
        let (mut u, mut v, mut w) = (0.0, 0.0, 0.0);
        if include_bound && a_sq > 0.0 && b_sq > 0.0 {
            let cross = a.cross(&b);
            let cross_sq = cross.norm_squared();
            if cross_sq > EPSILON * a_sq * b_sq {
                let dot = a.dot(&b);
                let length_sq = a_sq + b_sq - 2.0 * dot;
                let factor = ((b_sq - dot) / (b_sq * b_sq + core_4).sqrt().sqrt()
                    + (a_sq - dot) / (a_sq * a_sq + core_4).sqrt().sqrt())
                    / (cross_sq * cross_sq + length_sq * length_sq * core_4).sqrt();
                u = cross.x * factor;
                v = cross.y * factor;
                w = cross.z * factor;
            }
        }
        // The two trailing legs are summed with each other first, then added to the
        // bound contribution, rather than accumulated into it one leg at a time.
        //
        // This makes the kernel equivariant under a y-reflection in floating point,
        // not merely in exact arithmetic. A mirrored panel is evaluated with its
        // bound endpoints swapped, so `(a, b)` become `(M·b, M·a)`; accumulating
        // leg-at-a-time then associates the same three terms as
        // `((bound + b_leg) + a_leg)` instead of `((bound + a_leg) + b_leg)`, and
        // addition is commutative but not associative. Summing the legs pairwise
        // removes the asymmetry, because `a_leg + b_leg` and `b_leg + a_leg` agree
        // exactly.
        //
        // `0.0 - x` rather than `-x` for the `w` legs: the two are identical for
        // every finite non-zero value, but unary negation maps `+0.0` to `-0.0`,
        // which would leave the reflected and directly evaluated forms differing in
        // the sign of zero.
        // A trailing leg only has to avoid `0 / 0`. `a.x / a_mag` is a direction
        // cosine bounded by 1 for any non-zero `a`, and the denominator is bounded
        // below by `core_sq`, so a merely small `a_mag` is well behaved and only an
        // exactly coincident endpoint is degenerate. Testing `a_sq > 0.0` rather
        // than a fixed length keeps the legs scale-invariant too.
        let (mut leg_a_v, mut leg_a_w) = (0.0, 0.0);
        if a_sq > 0.0 {
            let axis_sq = a.y * a.y + a.z * a.z;
            let factor = -(1.0 - a.x / a_mag) / (axis_sq * axis_sq + core_4).sqrt();
            leg_a_v = a.z * factor;
            leg_a_w = 0.0 - a.y * factor;
        }
        let (mut leg_b_v, mut leg_b_w) = (0.0, 0.0);
        if b_sq > 0.0 {
            let axis_sq = b.y * b.y + b.z * b.z;
            let factor = (1.0 - b.x / b_mag) / (axis_sq * axis_sq + core_4).sqrt();
            leg_b_v = b.z * factor;
            leg_b_w = 0.0 - b.y * factor;
        }
        v += leg_a_v + leg_b_v;
        w += leg_a_w + leg_b_w;
        Vec3::new(
            u * INV_4_PI / prandtl_glauert_factor,
            v * INV_4_PI,
            w * INV_4_PI,
        )
    }

    /// `sqrt(sqrt(sum))` for `sum = square + regularization`, with
    /// `root = sqrt(base)` and `square = base·base`: the divided kernel's
    /// fourth root, with the exact shortcut it took.
    #[inline(always)]
    fn regularized_fourth_root<T: Lane>(root: T, square: T, sum: T) -> T {
        if core_term_is_lost(square, sum) {
            root
        } else {
            sum.sqrt().sqrt()
        }
    }

    /// The divided kernel written against [`Lane`], as the packed assembly ran
    /// it before shared reciprocals. Bit for bit [`original_kernel`], which
    /// the first test below re-establishes, and the form the rounding-error
    /// bounds of the shared-reciprocal kernel are measured against.
    #[inline(always)]
    fn divided_kernel<T: Lane, const UNIT_PG: bool>(
        field: [T; 3],
        left: [T; 3],
        right: [T; 3],
        pg: T,
        core_4: T,
        include_bound: T::Mask,
    ) -> [T; 3] {
        let zero = T::splat(0.0);
        let one = T::splat(1.0);
        let (ax, bx) = if UNIT_PG {
            (left[0] - field[0], right[0] - field[0])
        } else {
            ((left[0] - field[0]) / pg, (right[0] - field[0]) / pg)
        };
        let (ay, az) = (left[1] - field[1], left[2] - field[2]);
        let (by, bz) = (right[1] - field[1], right[2] - field[2]);
        let a_sq = ax * ax + ay * ay + az * az;
        let b_sq = bx * bx + by * by + bz * bz;
        let a_mag = a_sq.sqrt();
        let b_mag = b_sq.sqrt();
        let a_on = a_sq.gt(zero);
        let b_on = b_sq.gt(zero);

        // Bound segment. Computed in every lane and kept where the reference
        // would have computed it; a discarded lane may hold an infinity or a NaN.
        let cx = ay * bz - az * by;
        let cy = az * bx - ax * bz;
        let cz = ax * by - ay * bx;
        let cross_sq = cx * cx + cy * cy + cz * cz;
        let bound = include_bound & a_on & b_on & cross_sq.gt(T::splat(EPSILON) * a_sq * b_sq);
        let dot = ax * bx + ay * by + az * bz;
        let length_sq = a_sq + b_sq - T::splat(2.0) * dot;
        let b_4 = b_sq * b_sq;
        let a_4 = a_sq * a_sq;
        let cross_4 = cross_sq * cross_sq;
        let factor = ((b_sq - dot) / regularized_fourth_root(b_mag, b_4, b_4 + core_4)
            + (a_sq - dot) / regularized_fourth_root(a_mag, a_4, a_4 + core_4))
            / regularized_root(cross_sq, cross_4, cross_4 + length_sq * length_sq * core_4);
        let u = T::select(bound, cx * factor, zero);
        let v = T::select(bound, cy * factor, zero);
        let w = T::select(bound, cz * factor, zero);

        // Trailing legs, summed with each other before joining the bound segment,
        // as the reference does to stay equivariant under a y-reflection.
        let axis_a = ay * ay + az * az;
        let axis_a_sq = axis_a * axis_a;
        let factor_a =
            -(one - ax / a_mag) / regularized_root(axis_a, axis_a_sq, axis_a_sq + core_4);
        let leg_a_v = T::select(a_on, az * factor_a, zero);
        let leg_a_w = T::select(a_on, zero - ay * factor_a, zero);
        let axis_b = by * by + bz * bz;
        let axis_b_sq = axis_b * axis_b;
        let factor_b = (one - bx / b_mag) / regularized_root(axis_b, axis_b_sq, axis_b_sq + core_4);
        let leg_b_v = T::select(b_on, bz * factor_b, zero);
        let leg_b_w = T::select(b_on, zero - by * factor_b, zero);
        let v = v + (leg_a_v + leg_b_v);
        let w = w + (leg_a_w + leg_b_w);

        let scale = T::splat(INV_4_PI);
        if UNIT_PG {
            [u * scale, v * scale, w * scale]
        } else {
            [u * scale / pg, v * scale, w * scale]
        }
    }

    // ---------------------------------------------------------------------
    // Randomized inputs.
    // ---------------------------------------------------------------------

    /// A small deterministic generator, so failures reproduce.
    struct Random(u64);

    impl Random {
        fn new(seed: u64) -> Self {
            Self(seed)
        }

        fn bits(&mut self) -> u64 {
            self.0 ^= self.0 << 13;
            self.0 ^= self.0 >> 7;
            self.0 ^= self.0 << 17;
            self.0
        }

        /// Uniform in `[0, 1)`.
        fn unit(&mut self) -> Scalar {
            (self.bits() >> 11) as Scalar / (1u64 << 53) as Scalar
        }

        /// Uniform in `[-1, 1)`.
        fn signed(&mut self) -> Scalar {
            2.0 * self.unit() - 1.0
        }
    }

    /// One kernel evaluation's inputs.
    #[derive(Clone, Copy, Debug)]
    struct Case {
        field: [Scalar; 3],
        left: [Scalar; 3],
        right: [Scalar; 3],
        pg: Scalar,
        core: Scalar,
        include_bound: bool,
    }

    /// Length scales a randomized case is drawn at.
    #[derive(Clone, Copy, PartialEq)]
    enum Scales {
        /// The range the rounding-error bounds are stated for: `1e-30` to
        /// `1e30`.
        Supported,
        /// Also scales at which squares and fourth powers underflow or
        /// overflow, where only bit-for-bit properties are meaningful.
        Extreme,
    }

    /// Randomized kernel inputs covering every branch: smooth geometry over
    /// many decades of length, field points on an endpoint, on the bound
    /// segment, on a trailing leg and a hair off each, far up and downstream,
    /// coincident endpoints, and core radii from zero to the panel scale.
    fn random_case(random: &mut Random, index: usize, scales: Scales) -> Case {
        let scale = match (index % 23, scales) {
            (0, Scales::Extreme) => 1.0e-160,
            (1, Scales::Extreme) => 1.0e-80,
            (2, Scales::Extreme) => 1.0e80,
            (3, Scales::Extreme) => 1.0e150,
            (0, Scales::Supported) => 1.0e-30,
            (1, Scales::Supported) => 1.0e-12,
            (2, Scales::Supported) => 1.0e12,
            (3, Scales::Supported) => 1.0e30,
            _ => 10.0_f64.powf(-6.0 + 9.0 * random.unit()),
        };
        let point = |random: &mut Random| {
            [
                scale * random.signed(),
                scale * random.signed(),
                scale * random.signed(),
            ]
        };
        let left = point(random);
        let mut right = point(random);
        let mut field = point(random);
        match index % 19 {
            0 => field = left,
            1 => field = right,
            2 => {
                field = [
                    0.5 * (left[0] + right[0]),
                    0.5 * (left[1] + right[1]),
                    0.5 * (left[2] + right[2]),
                ];
            }
            3 => field = [left[0] + 3.0 * scale, left[1], left[2]],
            4 => right = left,
            5 => field = [left[0] + 1.0e-7 * scale, left[1] + 1.0e-9 * scale, left[2]],
            6 => field = [field[0], left[1], left[2] + 1.0e-5 * scale],
            7 => field = [right[0] - 2.0 * scale, right[1], right[2]],
            // Far upstream and far downstream, where a leg's `1 - cos` and
            // the bound segment's two quotients cancel.
            8 => field[0] -= 300.0 * scale,
            9 => field[0] += 300.0 * scale,
            // A panel-like horseshoe: short, nearly spanwise.
            10 => {
                right = [
                    left[0] + 0.02 * scale * random.signed(),
                    left[1] + 0.1 * scale,
                    left[2] + 0.01 * scale * random.signed(),
                ];
            }
            _ => {}
        }
        let pg = match index % 5 {
            0 | 1 => 1.0,
            2 => 0.6,
            3 => (1.0 - 0.3_f64 * 0.3).sqrt(),
            _ => 0.05 + 0.95 * random.unit(),
        };
        let core = match index % 7 {
            0 => 0.0,
            1 => 1.0e-4 * scale * random.unit(),
            2 => 0.1 * scale * random.unit(),
            3 => scale,
            4 => 1.0e-9 * scale,
            _ => 1.0e-4 * scale,
        };
        Case {
            field,
            left,
            right,
            pg,
            core,
            include_bound: !index.is_multiple_of(11),
        }
    }

    /// Sample count for a randomized test: the full count in optimized
    /// builds, a tenth of it unoptimized, where each sample costs far more.
    fn samples(full: usize) -> usize {
        if cfg!(debug_assertions) {
            full / 10
        } else {
            full
        }
    }

    fn same_bits(a: Scalar, b: Scalar) -> bool {
        a.to_bits() == b.to_bits() || (a.is_nan() && b.is_nan())
    }

    fn vec3(p: [Scalar; 3]) -> Vec3 {
        Vec3::new(p[0], p[1], p[2])
    }

    /// The shared-reciprocal kernel for one pair, through the public entry.
    fn kernel(case: &Case) -> [Scalar; 3] {
        let velocity = horseshoe_velocity_at(
            &vec3(case.field),
            &vec3(case.left),
            &vec3(case.right),
            case.pg,
            case.core,
            case.include_bound,
        );
        [velocity.x, velocity.y, velocity.z]
    }

    fn divided(case: &Case) -> [Scalar; 3] {
        let core_4 = core_four(case.core);
        if case.pg == 1.0 {
            divided_kernel::<Scalar, true>(
                case.field,
                case.left,
                case.right,
                case.pg,
                core_4,
                case.include_bound,
            )
        } else {
            divided_kernel::<Scalar, false>(
                case.field,
                case.left,
                case.right,
                case.pg,
                core_4,
                case.include_bound,
            )
        }
    }

    /// Four cases as the lanes of one packed step.
    fn gather(cases: &[Case; LANES], get: &dyn Fn(&Case) -> Scalar) -> f64x4 {
        f64x4::new([
            get(&cases[0]),
            get(&cases[1]),
            get(&cases[2]),
            get(&cases[3]),
        ])
    }

    fn gather3(cases: &[Case; LANES], get: &dyn Fn(&Case) -> [Scalar; 3]) -> [f64x4; 3] {
        std::array::from_fn(|axis| gather(cases, &|case| get(case)[axis]))
    }

    fn lanes_of(result: [f64x4; 3]) -> [[Scalar; 3]; LANES] {
        let (u, v, w) = (
            result[0].to_array(),
            result[1].to_array(),
            result[2].to_array(),
        );
        std::array::from_fn(|lane| [u[lane], v[lane], w[lane]])
    }

    /// The shared-reciprocal kernel on four cases packed into one step. They
    /// share one Prandtl-Glauert factor, as a column of assembly does.
    fn packed(cases: &[Case; LANES]) -> [[Scalar; 3]; LANES] {
        let field = gather3(cases, &|case| case.field);
        let left = gather3(cases, &|case| case.left);
        let right = gather3(cases, &|case| case.right);
        let core_4 = gather(cases, &|case| core_four(case.core));
        let include = gather(cases, &|case| if case.include_bound { 1.0 } else { 0.0 })
            .simd_eq(f64x4::splat(1.0));
        let pg = cases[0].pg;
        lanes_of(if pg == 1.0 {
            horseshoe_velocity::<f64x4, true>(
                field,
                left,
                right,
                f64x4::splat(1.0),
                core_4,
                include,
            )
        } else {
            horseshoe_velocity::<f64x4, false>(
                field,
                left,
                right,
                f64x4::splat(1.0 / pg),
                core_4,
                include,
            )
        })
    }

    // ---------------------------------------------------------------------
    // Arithmetic that carries a rounding-error bound.
    // ---------------------------------------------------------------------

    /// Unit roundoff of a double: a correctly rounded result is within this
    /// relative distance of the exact one.
    const ROUNDOFF: Scalar = Scalar::EPSILON / 2.0;

    /// A computed value, a rigorous bound on its distance from the value
    /// exact arithmetic would have given, and the magnitude of what was
    /// summed to form it.
    ///
    /// `value` is computed exactly as a plain double would be, so a kernel
    /// run on this type performs the same floating-point operations as the
    /// kernel proper and returns the same bits. `error` follows the standard
    /// model of floating-point arithmetic operation by operation: each result
    /// inherits its operands' errors, propagated through the operation, plus
    /// one roundoff of its own. `magnitude` is the same expression with every
    /// subtraction made an addition and every operand its magnitude, the
    /// quantity a rounding error is naturally measured against where terms
    /// cancel.
    #[derive(Clone, Copy, Debug)]
    struct Bounded {
        value: Scalar,
        error: Scalar,
        magnitude: Scalar,
    }

    /// Rounds a bound upwards, so that the rounding of the bound arithmetic
    /// itself never makes a bound too small. The added constant covers a
    /// result in the subnormal range, whose rounding error is absolute.
    fn up(bound: Scalar) -> Scalar {
        bound * (1.0 + 64.0 * Scalar::EPSILON) + Scalar::from_bits(1)
    }

    impl Bounded {
        /// A value with no error: an input, or a constant of the formula.
        fn exact(value: Scalar) -> Self {
            Self {
                value,
                error: 0.0,
                magnitude: value.abs(),
            }
        }

        /// The correctly rounded reciprocal of an exact `value`.
        fn reciprocal_of(value: Scalar) -> Self {
            let reciprocal = 1.0 / value;
            Self {
                value: reciprocal,
                error: up(ROUNDOFF * reciprocal.abs()),
                magnitude: reciprocal.abs(),
            }
        }
    }

    impl Add for Bounded {
        type Output = Self;
        fn add(self, other: Self) -> Self {
            let value = self.value + other.value;
            Self {
                value,
                error: up(self.error + other.error + ROUNDOFF * value.abs()),
                magnitude: self.magnitude + other.magnitude,
            }
        }
    }

    impl Sub for Bounded {
        type Output = Self;
        fn sub(self, other: Self) -> Self {
            let value = self.value - other.value;
            Self {
                value,
                error: up(self.error + other.error + ROUNDOFF * value.abs()),
                magnitude: self.magnitude + other.magnitude,
            }
        }
    }

    impl Mul for Bounded {
        type Output = Self;
        fn mul(self, other: Self) -> Self {
            let value = self.value * other.value;
            Self {
                value,
                error: up(self.value.abs() * other.error
                    + other.value.abs() * self.error
                    + self.error * other.error
                    + ROUNDOFF * value.abs()),
                magnitude: self.magnitude * other.magnitude,
            }
        }
    }

    impl Div for Bounded {
        type Output = Self;
        fn div(self, other: Self) -> Self {
            let value = self.value / other.value;
            // The exact divisor is at least this far from zero.
            let floor = other.value.abs() - other.error;
            if floor.is_nan() || floor <= 0.0 {
                return Self {
                    value,
                    error: Scalar::INFINITY,
                    magnitude: Scalar::INFINITY,
                };
            }
            Self {
                value,
                error: up(
                    (self.error + up(value.abs()) * other.error) / floor + ROUNDOFF * value.abs()
                ),
                magnitude: self.magnitude * other.magnitude / (floor * floor),
            }
        }
    }

    impl Neg for Bounded {
        type Output = Self;
        fn neg(self) -> Self {
            Self {
                value: -self.value,
                ..self
            }
        }
    }

    impl Lane for Bounded {
        type Mask = bool;

        fn splat(value: f64) -> Self {
            Self::exact(value)
        }
        fn sqrt(self) -> Self {
            let value = self.value.sqrt();
            // `|sqrt(x) - sqrt(y)| = |x - y| / (sqrt(x) + sqrt(y))`, with the
            // exact radicand no smaller than `value - error` and no smaller
            // than zero: every radicand of the kernel is a sum of squares.
            let floor = (self.value - self.error).max(0.0).sqrt();
            let propagated = if floor + value > 0.0 {
                self.error / (floor + value)
            } else {
                self.error.sqrt()
            };
            Self {
                value,
                error: up(propagated + ROUNDOFF * value),
                magnitude: if value > 0.0 {
                    self.magnitude / value
                } else {
                    self.magnitude.sqrt()
                },
            }
        }
        fn gt(self, other: Self) -> bool {
            self.value > other.value
        }
        fn ge(self, other: Self) -> bool {
            self.value >= other.value
        }
        fn le(self, other: Self) -> bool {
            self.value <= other.value
        }
        fn eq(self, other: Self) -> bool {
            self.value == other.value
        }
        fn select(mask: bool, when_true: Self, when_false: Self) -> Self {
            if mask { when_true } else { when_false }
        }
        fn mask_true() -> bool {
            true
        }
        fn mask_not(mask: bool) -> bool {
            !mask
        }
        fn all(mask: bool) -> bool {
            mask
        }
        /// A regularized root may not stand in for its base here: they agree
        /// in value, but the root's bound must account for the core term.
        fn exact_substitution() -> bool {
            false
        }
        /// The values the shared division gives, with the bound its error
        /// analysis gives: each result is its operand's reciprocal within
        /// five roundings, however inexact the other operands are.
        fn reciprocals(w: Self, x: Self, y: Self, z: Self) -> [Self; 4] {
            let p = w.value * x.value;
            let q = y.value * z.value;
            let r = 1.0 / (p * q);
            let within_five_roundings = |operand: Self, value: Scalar| {
                // The reciprocal of the exact operand, to within the operand's
                // own error and one rounding.
                let direct = Self::exact(1.0) / operand;
                Self {
                    value,
                    error: up(direct.error + 5.0 * ROUNDOFF * value.abs()),
                    magnitude: direct.magnitude,
                }
            };
            [
                within_five_roundings(w, (x.value * q) * r),
                within_five_roundings(x, (w.value * q) * r),
                within_five_roundings(y, (z.value * p) * r),
                within_five_roundings(z, (y.value * p) * r),
            ]
        }
        /// The value the common denominator gives, with the bound its error
        /// analysis gives: the operands' errors propagate as through the
        /// divided form, each term of the sum is rounded once, and four
        /// roundings follow.
        fn quotients_over(p: Self, x: Self, q: Self, y: Self, z: Self) -> Self {
            let value =
                (p.value * y.value + q.value * x.value) * (1.0 / ((x.value * y.value) * z.value));
            let divided = (p / x + q / y) / z;
            let terms = ((p.value / x.value).abs() + (q.value / y.value).abs()) / z.value.abs();
            Self {
                value,
                error: up(divided.error + ROUNDOFF * terms + 5.0 * ROUNDOFF * value.abs()),
                magnitude: divided.magnitude,
            }
        }
    }

    fn exact3(p: [Scalar; 3]) -> [Bounded; 3] {
        p.map(Bounded::exact)
    }

    /// The shared-reciprocal kernel with its rounding-error bounds.
    fn kernel_bounded(case: &Case) -> [Bounded; 3] {
        let (field, left, right) = (exact3(case.field), exact3(case.left), exact3(case.right));
        let core_4 = Bounded::exact(core_four(case.core));
        if case.pg == 1.0 {
            horseshoe_velocity::<Bounded, true>(
                field,
                left,
                right,
                Bounded::exact(1.0),
                core_4,
                case.include_bound,
            )
        } else {
            horseshoe_velocity::<Bounded, false>(
                field,
                left,
                right,
                Bounded::reciprocal_of(case.pg),
                core_4,
                case.include_bound,
            )
        }
    }

    /// The divided kernel with its rounding-error bounds.
    fn divided_bounded(case: &Case) -> [Bounded; 3] {
        let (field, left, right) = (exact3(case.field), exact3(case.left), exact3(case.right));
        let core_4 = Bounded::exact(core_four(case.core));
        if case.pg == 1.0 {
            divided_kernel::<Bounded, true>(
                field,
                left,
                right,
                Bounded::exact(case.pg),
                core_4,
                case.include_bound,
            )
        } else {
            divided_kernel::<Bounded, false>(
                field,
                left,
                right,
                Bounded::exact(case.pg),
                core_4,
                case.include_bound,
            )
        }
    }

    // ---------------------------------------------------------------------
    // A reference in twice the precision.
    // ---------------------------------------------------------------------

    /// A number held as an unevaluated sum of two doubles, about 32
    /// significant digits: enough to serve as the exact value when measuring
    /// the rounding error of a kernel computed in doubles.
    #[derive(Clone, Copy, Debug)]
    struct Twice {
        hi: Scalar,
        lo: Scalar,
    }

    /// `a + b` exactly, as a rounded sum and its error.
    fn two_sum(a: Scalar, b: Scalar) -> (Scalar, Scalar) {
        let sum = a + b;
        let b_part = sum - a;
        (sum, (a - (sum - b_part)) + (b - b_part))
    }

    /// `a + b` exactly, for `|a| >= |b|`.
    fn quick_two_sum(a: Scalar, b: Scalar) -> (Scalar, Scalar) {
        let sum = a + b;
        (sum, b - (sum - a))
    }

    /// `a * b` exactly, as a rounded product and its error.
    fn two_product(a: Scalar, b: Scalar) -> (Scalar, Scalar) {
        let product = a * b;
        (product, a.mul_add(b, -product))
    }

    impl Twice {
        fn new(value: Scalar) -> Self {
            Self { hi: value, lo: 0.0 }
        }

        fn renormalized(hi: Scalar, lo: Scalar) -> Self {
            let (hi, lo) = quick_two_sum(hi, lo);
            Self { hi, lo }
        }

        /// The nearest double.
        fn rounded(self) -> Scalar {
            self.hi + self.lo
        }
    }

    impl Add for Twice {
        type Output = Self;
        fn add(self, other: Self) -> Self {
            let (sum, error) = two_sum(self.hi, other.hi);
            let (low, low_error) = two_sum(self.lo, other.lo);
            let (sum, error) = quick_two_sum(sum, error + low);
            Self::renormalized(sum, error + low_error)
        }
    }

    impl Neg for Twice {
        type Output = Self;
        fn neg(self) -> Self {
            Self {
                hi: -self.hi,
                lo: -self.lo,
            }
        }
    }

    impl Sub for Twice {
        type Output = Self;
        fn sub(self, other: Self) -> Self {
            self + (-other)
        }
    }

    impl Mul for Twice {
        type Output = Self;
        fn mul(self, other: Self) -> Self {
            let (product, error) = two_product(self.hi, other.hi);
            Self::renormalized(product, error + (self.hi * other.lo + self.lo * other.hi))
        }
    }

    impl Div for Twice {
        type Output = Self;
        fn div(self, other: Self) -> Self {
            // Three quotient digits, each a double, from successive remainders.
            let first = self.hi / other.hi;
            let remainder = self - other * Self::new(first);
            let second = remainder.hi / other.hi;
            let remainder = remainder - other * Self::new(second);
            let third = remainder.hi / other.hi;
            Self::renormalized(first, second) + Self::new(third)
        }
    }

    impl Lane for Twice {
        type Mask = bool;

        fn splat(value: f64) -> Self {
            Self::new(value)
        }
        fn sqrt(self) -> Self {
            if self.hi <= 0.0 {
                return Self::new(self.hi.sqrt());
            }
            // One Newton step on the double square root doubles its digits.
            let root = self.hi.sqrt();
            let (square, square_error) = two_product(root, root);
            let residual = self
                - Self {
                    hi: square,
                    lo: square_error,
                };
            Self::renormalized(root, residual.hi / (2.0 * root))
        }
        fn gt(self, other: Self) -> bool {
            self.hi > other.hi || (self.hi == other.hi && self.lo > other.lo)
        }
        fn ge(self, other: Self) -> bool {
            self.hi > other.hi || (self.hi == other.hi && self.lo >= other.lo)
        }
        fn le(self, other: Self) -> bool {
            other.ge(self)
        }
        fn eq(self, other: Self) -> bool {
            self.hi == other.hi && self.lo == other.lo
        }
        fn select(mask: bool, when_true: Self, when_false: Self) -> Self {
            if mask { when_true } else { when_false }
        }
        fn mask_true() -> bool {
            true
        }
        fn mask_not(mask: bool) -> bool {
            !mask
        }
        fn all(mask: bool) -> bool {
            mask
        }
        /// The reference evaluates every regularized root as written.
        fn exact_substitution() -> bool {
            false
        }
    }

    /// Whether the kernel keeps the bound segment, in arithmetic `T`: its
    /// collinearity test, which a razor-edge configuration can decide
    /// differently in doubles and in the reference.
    fn keeps_bound_segment<T: Lane>(case: &Case) -> bool {
        let lift = |p: [Scalar; 3]| p.map(T::splat);
        let (field, left, right) = (lift(case.field), lift(case.left), lift(case.right));
        let pg = T::splat(case.pg);
        let (ax, bx) = ((left[0] - field[0]) / pg, (right[0] - field[0]) / pg);
        let (ay, az) = (left[1] - field[1], left[2] - field[2]);
        let (by, bz) = (right[1] - field[1], right[2] - field[2]);
        let a_sq = ax * ax + ay * ay + az * az;
        let b_sq = bx * bx + by * by + bz * bz;
        let cx = ay * bz - az * by;
        let cy = az * bx - ax * bz;
        let cz = ax * by - ay * bx;
        let cross_sq = cx * cx + cy * cy + cz * cz;
        let zero = T::splat(0.0);
        case.include_bound
            && T::all(a_sq.gt(zero) & b_sq.gt(zero) & cross_sq.gt(T::splat(EPSILON) * a_sq * b_sq))
    }

    /// The kernel's formula evaluated in twice the precision and rounded: the
    /// exact value, for the purpose of measuring errors of a few units in the
    /// sixteenth digit. `None` where doubles and the reference decide the
    /// collinearity test differently, and so evaluate different formulas.
    fn reference(case: &Case) -> Option<[Scalar; 3]> {
        if keeps_bound_segment::<Scalar>(case) != keeps_bound_segment::<Twice>(case) {
            return None;
        }
        let lift = |p: [Scalar; 3]| p.map(Twice::new);
        Some(
            divided_kernel::<Twice, false>(
                lift(case.field),
                lift(case.left),
                lift(case.right),
                Twice::new(case.pg),
                // The kernels take `c⁴` as an input, already rounded; the
                // reference is exact from the same inputs.
                Twice::new(core_four(case.core)),
                case.include_bound,
            )
            .map(Twice::rounded),
        )
    }

    // ---------------------------------------------------------------------
    // Tests.
    // ---------------------------------------------------------------------

    /// The identity the core-term shortcut rests on, on random significands
    /// in every binade it is applied in and on the significands nearest a
    /// power of two, where a square's rounding error is largest.
    #[test]
    fn the_square_root_of_a_rounded_square_is_exact() {
        let mut random = Random::new(0x2545_F491_4F6C_DD1D);
        let check = |x: Scalar| {
            let square = x * x;
            if (EXACT_SQUARE_MIN..=Scalar::MAX).contains(&square) {
                assert_eq!(square.sqrt().to_bits(), x.to_bits(), "x = {x:e}");
            }
        };
        for _ in 0..samples(4_000_000) {
            let exponent = (random.bits() % 1022) as i32 - 511;
            let significand = 1.0 + random.unit();
            check(significand * 2.0_f64.powi(exponent));
        }
        for exponent in -511..=511 {
            let base = 2.0_f64.powi(exponent);
            for step in 0..samples(2_000) as u64 {
                check(Scalar::from_bits(base.to_bits() + step));
                check(Scalar::from_bits((2.0 * base).to_bits() - 1 - step));
                check(Scalar::from_bits(
                    (base * std::f64::consts::SQRT_2).to_bits() + step,
                ));
                check(Scalar::from_bits(
                    (base * std::f64::consts::SQRT_2).to_bits() - step,
                ));
            }
        }
    }

    /// The shortcut is really taken in the far field and really declined
    /// where the core term survives, so the tests below cover both.
    #[test]
    fn the_core_term_shortcut_follows_the_rounding() {
        let far: Scalar = 3.0;
        let square = far * far;
        assert!(core_term_is_lost(square, square + core_four(1.0e-4)));
        assert!(!core_term_is_lost(square, square + core_four(0.1)));
        // A zero, subnormal, infinite or NaN square always keeps the root.
        for square in [0.0, 1.0e-310, Scalar::INFINITY, Scalar::NAN] {
            assert!(!core_term_is_lost(square, square + 0.0));
        }
        let mixed = f64x4::new([square, square, square, 1.0e-310]);
        assert!(!core_term_is_lost(mixed, mixed));
    }

    /// The divided kernel kept here is the original one: written against
    /// [`Lane`] it returns, for one lane and for four, the bits of the
    /// original scalar kernel, shortcuts included. That is what makes it a
    /// faithful baseline for the bounds below.
    #[test]
    fn the_divided_kernel_is_the_original_kernel_bit_for_bit() {
        let mut random = Random::new(0x9E37_79B9_7F4A_7C15);
        for group in 0..samples(400_000) {
            let mut cases: [Case; LANES] = std::array::from_fn(|lane| {
                random_case(&mut random, 4 * group + lane, Scales::Extreme)
            });
            let pg = cases[0].pg;
            for case in &mut cases {
                case.pg = pg;
            }
            let field = gather3(&cases, &|case| case.field);
            let left = gather3(&cases, &|case| case.left);
            let right = gather3(&cases, &|case| case.right);
            let core_4 = gather(&cases, &|case| core_four(case.core));
            let include = gather(&cases, &|case| if case.include_bound { 1.0 } else { 0.0 })
                .simd_eq(f64x4::splat(1.0));
            let packed = lanes_of(if pg == 1.0 {
                divided_kernel::<f64x4, true>(field, left, right, f64x4::splat(pg), core_4, include)
            } else {
                divided_kernel::<f64x4, false>(
                    field,
                    left,
                    right,
                    f64x4::splat(pg),
                    core_4,
                    include,
                )
            });
            for (lane, case) in cases.iter().enumerate() {
                let original = original_kernel(
                    &vec3(case.field),
                    &vec3(case.left),
                    &vec3(case.right),
                    case.pg,
                    case.core,
                    case.include_bound,
                );
                let scalar = divided(case);
                for axis in 0..3 {
                    assert!(
                        same_bits(scalar[axis], original[axis])
                            && same_bits(packed[lane][axis], original[axis]),
                        "{case:?}\n original {original:?}\n scalar {scalar:?}\n packed {:?}",
                        packed[lane]
                    );
                }
            }
        }
    }

    /// Four unrelated evaluations packed into one step return, lane by lane,
    /// what the scalar kernel returns for each alone, at every scale: the
    /// lanes do not influence one another, including through the shortcuts a
    /// step takes only when every lane qualifies.
    #[test]
    fn the_packed_kernel_is_the_scalar_kernel_in_every_lane() {
        let mut random = Random::new(0xD1B5_4A32_D192_ED03);
        for group in 0..samples(1_000_000) {
            let mut cases: [Case; LANES] = std::array::from_fn(|lane| {
                random_case(&mut random, 4 * group + lane, Scales::Extreme)
            });
            if group.is_multiple_of(4) {
                // One smooth far-field configuration across the lanes, so the
                // all-lanes shortcuts are exercised, not only declined.
                let first = Case {
                    field: [5.0 + random.unit(), 3.0 * random.signed(), random.signed()],
                    left: [random.unit(), -0.5, 0.1 * random.signed()],
                    right: [random.unit(), 0.5, 0.1 * random.signed()],
                    pg: 0.8,
                    core: 1.0e-4,
                    include_bound: true,
                };
                for (lane, case) in cases.iter_mut().enumerate() {
                    *case = first;
                    case.field[1] += 0.37 * lane as Scalar;
                }
            }
            // A step shares one Prandtl-Glauert factor.
            let pg = if group.is_multiple_of(3) {
                1.0
            } else {
                cases[0].pg
            };
            for case in &mut cases {
                case.pg = pg;
            }
            let got = packed(&cases);
            for (lane, case) in cases.iter().enumerate() {
                let expected = kernel(case);
                for axis in 0..3 {
                    assert!(
                        same_bits(got[lane][axis], expected[axis]),
                        "lane {lane} of {cases:?}\n expected {expected:?}\n got {:?}",
                        got[lane]
                    );
                }
            }
        }
    }

    /// Mirroring a field point and a horseshoe in `y`, with the bound
    /// endpoints swapped as a mirrored panel has them, gives the mirrored
    /// velocity: `x` and `z` unchanged and `y` negated, exactly. Shared
    /// reciprocals keep this because each is taken of a product the swap only
    /// commutes.
    ///
    /// The sign of a component that is exactly zero is the one thing a
    /// reflection can change, and only for a field point lying exactly on a
    /// vortex line's axis. The original kernel has the same property, and the
    /// shared-reciprocal kernel is bit for bit equivariant, signs of zero
    /// included, on every input the original is. Reflection reuse writes a
    /// mirrored `y` as `0 - y`, which is what is compared here.
    #[test]
    fn the_kernel_is_equivariant_under_a_y_reflection() {
        let mut random = Random::new(0x5851_F42D_4C95_7F2D);
        let mirror = |p: [Scalar; 3]| [p[0], -p[1], p[2]];
        let same_value = |a: Scalar, b: Scalar| a == b || (a.is_nan() && b.is_nan());
        let mut bit_for_bit = 0usize;
        let total = samples(2_000_000);
        for index in 0..total {
            let case = random_case(&mut random, index, Scales::Extreme);
            let mirrored = Case {
                field: mirror(case.field),
                left: mirror(case.right),
                right: mirror(case.left),
                ..case
            };
            let bits = |direct: [Scalar; 3], reflected: [Scalar; 3]| {
                same_bits(reflected[0], direct[0])
                    && same_bits(reflected[1], 0.0 - direct[1])
                    && same_bits(reflected[2], direct[2])
            };
            let (direct, reflected) = (kernel(&case), kernel(&mirrored));
            assert!(
                same_value(reflected[0], direct[0])
                    && same_value(reflected[1], -direct[1])
                    && same_value(reflected[2], direct[2]),
                "{case:?}\n direct {direct:?}\n reflected {reflected:?}"
            );
            let original_bits = bits(divided(&case), divided(&mirrored));
            assert!(
                bits(direct, reflected) || !original_bits,
                "a sign of zero the original kernel reflects: {case:?}\n direct {direct:?}\n reflected {reflected:?}"
            );
            bit_for_bit += usize::from(bits(direct, reflected));
        }
        // Everything but the on-axis configurations is bit for bit.
        assert!(bit_for_bit > 9 * total / 10);
    }

    /// Sharing reciprocals changes rounding and nothing else, by a bounded
    /// amount. On every component of every result, over the supported range
    /// of scales and every degenerate configuration:
    ///
    /// - the bound arithmetic performs the kernels' own operations: its values
    ///   are their bits;
    /// - the two kernels are finite together, and agree to within the sum of
    ///   their certified error bounds, as two evaluations of one formula must;
    /// - the shared-reciprocal kernel's certified bound is at most
    ///   [`ROUNDING_UNITS`] units of roundoff of the magnitude of the terms
    ///   summed;
    /// - and at most [`ROUNDING_GROWTH`] times the divided kernel's bound.
    ///
    /// Observed over the full sample: agreement within 0.24 of the summed
    /// bounds; a bound of at most 35.7 units of roundoff against the divided
    /// kernel's 27.3; and a largest ratio between the two bounds, for any one
    /// component, of 2.13.
    #[test]
    fn sharing_reciprocals_changes_rounding_within_a_certified_bound() {
        let mut random = Random::new(0x1234_5678_9ABC_DEF1);
        let mut compared = 0usize;
        for index in 0..samples(4_000_000) {
            let case = random_case(&mut random, index, Scales::Supported);
            let shared = kernel_bounded(&case);
            let divided_bounds = divided_bounded(&case);
            let (shared_plain, divided_plain) = (kernel(&case), divided(&case));
            for axis in 0..3 {
                let (new, old) = (shared[axis], divided_bounds[axis]);
                assert!(
                    same_bits(new.value, shared_plain[axis])
                        && same_bits(old.value, divided_plain[axis]),
                    "the bound arithmetic left the kernel's path: {case:?}"
                );
                let new_finite = new.value.is_finite() && new.error.is_finite();
                let old_finite = old.value.is_finite() && old.error.is_finite();
                assert_eq!(
                    new.value.is_finite(),
                    old.value.is_finite(),
                    "finiteness differs: {case:?}\n shared {new:?}\n divided {old:?}"
                );
                if !(new_finite && old_finite) {
                    continue;
                }
                compared += 1;
                assert!(
                    (new.value - old.value).abs() <= new.error + old.error,
                    "the kernels disagree beyond their bounds: {case:?}\n shared {new:?}\n divided {old:?}"
                );
                assert!(
                    new.error <= ROUNDING_GROWTH * old.error,
                    "bound grew more than {ROUNDING_GROWTH}x: {case:?}\n shared {new:?}\n divided {old:?}"
                );
                // The floor admits the one subnormal step `up` adds to a
                // bound that is otherwise exactly zero.
                assert!(
                    new.error <= ROUNDING_UNITS * ROUNDOFF * new.magnitude + Scalar::MIN_POSITIVE,
                    "bound exceeds {ROUNDING_UNITS} units of roundoff: {case:?}\n shared {new:?}"
                );
            }
        }
        // Nearly every component is finite and was checked.
        assert!(compared > 2 * samples(4_000_000));
    }

    /// Largest and root-mean-square of a set of non-negative values.
    #[derive(Default)]
    struct Spread {
        largest: Scalar,
        sum_of_squares: Scalar,
        count: usize,
    }

    impl Spread {
        fn add(&mut self, value: Scalar) {
            self.largest = self.largest.max(value);
            self.sum_of_squares += value * value;
            self.count += 1;
        }

        fn rms(&self) -> Scalar {
            (self.sum_of_squares / self.count as Scalar).sqrt()
        }
    }

    /// The certified bounds against the truth. Measured against the formula
    /// evaluated in twice the precision, on randomized and degenerate inputs,
    /// each kernel's actual rounding error lies within its certified bound,
    /// for every component. That is what makes the bounds of the test above
    /// bounds on real error, not only on each other.
    #[test]
    fn the_certified_bounds_hold_against_a_reference_in_twice_the_precision() {
        let mut random = Random::new(0x0F1E_2D3C_4B5A_6978);
        let mut checked = 0usize;
        for index in 0..samples(1_000_000) {
            let case = random_case(&mut random, index, Scales::Supported);
            let Some(exact) = reference(&case) else {
                continue;
            };
            let (shared, old) = (kernel_bounded(&case), divided_bounded(&case));
            for axis in 0..3 {
                if !(exact[axis].is_finite() && shared[axis].error.is_finite()) {
                    continue;
                }
                checked += 1;
                // Twice the precision is exact to about one part in 10³⁰ of
                // the terms summed, far below a bound of interest.
                let slack = 1.0e-25 * shared[axis].magnitude;
                assert!(
                    (shared[axis].value - exact[axis]).abs() <= shared[axis].error + slack,
                    "shared reciprocals outside their bound: {case:?}\n {:?}\n exact {:e}",
                    shared[axis],
                    exact[axis]
                );
                if old[axis].error.is_finite() {
                    assert!(
                        (old[axis].value - exact[axis]).abs() <= old[axis].error + slack,
                        "divided kernel outside its bound: {case:?}\n {:?}\n exact {:e}",
                        old[axis],
                        exact[axis]
                    );
                }
            }
        }
        assert!(checked > 2 * samples(1_000_000));
    }

    /// On a lattice, where the configurations are the ones assembly meets:
    /// a wing and a tail on two components, control points and bound centres,
    /// incompressible and compressible. For every pair, measured against the
    /// formula in twice the precision and relative to the pair's largest
    /// velocity component:
    ///
    /// - the shared-reciprocal kernel's actual error is the divided kernel's,
    ///   taken over the lattice as its largest and as its root mean square,
    ///   within the margins asserted below;
    /// - the two kernels differ by less than the error either already had.
    ///
    /// Observed: largest error 1.82e-12 with shared reciprocals against
    /// 1.91e-12 with divisions, and a root mean square of 8.92e-14 against
    /// 8.91e-14. The kernels differ by 6.6e-13 at most and 8.2e-15 in the
    /// root mean square. The largest errors belong to the formula, not to
    /// either way of evaluating it: they sit in far-field pairs, where the
    /// bound segment's two quotients nearly cancel.
    #[test]
    fn lattice_influences_are_as_accurate_as_with_divisions() {
        use crate::geometry::{MeshInput, SurfaceMesh};
        use crate::solver::VortexLattice;

        let surface = |name: &str, nx: usize, ny: usize, component: usize, offset: Vec3| {
            let mut surface = SurfaceMesh::new(name, nx, ny);
            surface.component_index = component;
            surface.y_duplicated = true;
            for i in 0..=nx {
                for j in 0..=ny {
                    let chord = i as Scalar / nx as Scalar;
                    let eta = j as Scalar / ny as Scalar;
                    surface
                        .set_node(
                            i,
                            j,
                            offset
                                + Vec3::new(
                                    0.5 * eta + chord * (1.0 - 0.4 * eta),
                                    0.02 + 3.0 * eta,
                                    0.2 * eta - 0.03 * chord * (1.0 - chord),
                                ),
                        )
                        .unwrap();
                }
            }
            surface
        };
        let mut lattice = VortexLattice::default();
        lattice
            .generate_from_mesh(&MeshInput {
                surfaces: vec![
                    surface("wing", 4, 9, 0, Vec3::zeros()),
                    surface("tail", 2, 4, 1, Vec3::new(4.0, 0.0, 0.3)),
                ],
                ..MeshInput::default()
            })
            .unwrap();
        let vortices = lattice.vortices();
        let array = |v: Vec3| [v.x, v.y, v.z];
        let (mut shared_error, mut divided_error, mut difference) =
            (Spread::default(), Spread::default(), Spread::default());
        for pg in [1.0, 0.8] {
            for (i, target) in vortices.iter().enumerate() {
                for (j, source) in vortices.iter().enumerate() {
                    let width = (source.bound_vortex_right.y - source.bound_vortex_left.y)
                        .hypot(source.bound_vortex_right.z - source.bound_vortex_left.z);
                    let core = if target.component_index == source.component_index {
                        0.0001 * width
                    } else {
                        (0.0001 * source.local_chord).max(0.0001 * width)
                    };
                    for (field, include_bound) in [
                        (target.control_point, true),
                        (target.bound_vortex_center, i != j),
                    ] {
                        let case = Case {
                            field: array(field),
                            left: array(source.bound_vortex_left),
                            right: array(source.bound_vortex_right),
                            pg,
                            core,
                            include_bound,
                        };
                        let exact = reference(&case).expect("no razor-edge pair on this lattice");
                        let (shared, old) = (kernel(&case), divided(&case));
                        let size = exact.iter().fold(0.0, |size: Scalar, c| size.max(c.abs()));
                        assert!(size > 0.0 && size.is_finite());
                        for axis in 0..3 {
                            shared_error.add((shared[axis] - exact[axis]).abs() / size);
                            divided_error.add((old[axis] - exact[axis]).abs() / size);
                            difference.add((shared[axis] - old[axis]).abs() / size);
                        }
                    }
                }
            }
        }
        // Actual error: the same, at its largest and on average.
        assert!(
            shared_error.largest <= 1.25 * divided_error.largest,
            "largest error {:e} against {:e}",
            shared_error.largest,
            divided_error.largest
        );
        assert!(
            shared_error.rms() <= 1.25 * divided_error.rms(),
            "rms error {:e} against {:e}",
            shared_error.rms(),
            divided_error.rms()
        );
        // And small in absolute terms: eleven digits in the worst pair, more
        // than twelve in the root mean square.
        assert!(
            shared_error.largest <= 1.0e-11,
            "{:e}",
            shared_error.largest
        );
        assert!(shared_error.rms() <= 5.0e-13, "{:e}", shared_error.rms());
        // The kernels differ by no more than the errors they share.
        assert!(
            difference.largest <= 2.0 * divided_error.largest,
            "largest difference {:e}",
            difference.largest
        );
    }
}
