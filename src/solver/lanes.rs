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

//! One scalar or four packed doubles behind a single arithmetic interface.
//!
//! The influence kernels are written once against [`Lane`] and instantiated
//! for `f64` and for [`f64x4`]. Every operation the trait exposes is an IEEE
//! 754 operation that rounds each lane on its own, exactly as the scalar
//! instruction does: addition, subtraction, multiplication, division, square
//! root, sign flip, ordered comparison and selection. Nothing here fuses a
//! multiply with an add or reorders a sum. A kernel written against the trait
//! therefore returns the same bits in every lane as its scalar instantiation,
//! which the kernel tests check against the reference implementations.

use std::ops::{Add, BitAnd, Div, Mul, Neg, Sub};

use wide::f64x4;

/// Doubles per packed step.
pub(crate) const LANES: usize = 4;

/// Arithmetic on one lane or several, lane by lane.
pub(crate) trait Lane:
    Copy
    + Add<Output = Self>
    + Sub<Output = Self>
    + Mul<Output = Self>
    + Div<Output = Self>
    + Neg<Output = Self>
{
    /// Result of a comparison: one truth value per lane.
    type Mask: Copy + BitAnd<Output = Self::Mask>;

    /// `value` in every lane.
    fn splat(value: f64) -> Self;
    /// Correctly rounded square root of each lane.
    fn sqrt(self) -> Self;
    /// `self > other`, false where either lane is NaN.
    fn gt(self, other: Self) -> Self::Mask;
    /// `self >= other`, false where either lane is NaN.
    fn ge(self, other: Self) -> Self::Mask;
    /// `self <= other`, false where either lane is NaN.
    fn le(self, other: Self) -> Self::Mask;
    /// `self == other`, false where either lane is NaN.
    fn eq(self, other: Self) -> Self::Mask;
    /// `when_true` where the mask holds, `when_false` elsewhere.
    fn select(mask: Self::Mask, when_true: Self, when_false: Self) -> Self;
    /// The mask that holds in every lane.
    fn mask_true() -> Self::Mask;
    /// The lane-wise complement of a mask.
    fn mask_not(mask: Self::Mask) -> Self::Mask;
    /// Whether the mask holds in every lane.
    fn all(mask: Self::Mask) -> bool;
    /// `(1/w, 1/x, 1/y, 1/z)` from one division: with `p = w x`, `q = y z` and
    /// `r = 1/(p q)`, the four are `(x q) r`, `(w q) r`, `(z p) r`, `(y p) r`.
    ///
    /// Each result is its operand's reciprocal times five rounding factors.
    /// For the first, `(x q)(1 + d1) r (1 + d2)` with
    /// `r = (1 + d3) / (w x (1 + d4) q (1 + d5))`: the computed `x` and `q`
    /// cancel exactly, leaving `1/w` and the five factors. Swapping the pair
    /// `(w, x)` with `(y, z)` swaps the results pairwise and changes no bit.
    #[inline(always)]
    fn reciprocals(w: Self, x: Self, y: Self, z: Self) -> [Self; 4] {
        let p = w * x;
        let q = y * z;
        let r = Self::splat(1.0) / (p * q);
        [(x * q) * r, (w * q) * r, (z * p) * r, (y * p) * r]
    }
    /// `(p/x + q/y) / z` over the common denominator, with one division:
    /// `(p y + q x) / ((x y) z)`.
    ///
    /// The sum `p y + q x` is the sum `p/x + q/y` scaled by the positive
    /// `x y`, and it is formed before the reciprocal multiplies it, so where
    /// the two quotients cancel, the cancellation sees one rounding per term,
    /// as it does in the divided form. Four further roundings follow the sum.
    /// Swapping `(p, x)` with `(q, y)` commutes both products and changes no
    /// bit.
    #[inline(always)]
    fn quotients_over(p: Self, x: Self, q: Self, y: Self, z: Self) -> Self {
        (p * y + q * x) * (Self::splat(1.0) / ((x * y) * z))
    }
    /// Whether a value of this type is nothing but its bits, so that one
    /// expression may stand in for another that is known to evaluate to the
    /// same bits. True for plain doubles. The test arithmetic that carries an
    /// error bound alongside each value answers false: there the two
    /// expressions agree in value but not in what they bound.
    #[inline(always)]
    fn exact_substitution() -> bool {
        true
    }
}

impl Lane for f64 {
    type Mask = bool;

    #[inline(always)]
    fn splat(value: f64) -> Self {
        value
    }
    #[inline(always)]
    fn sqrt(self) -> Self {
        f64::sqrt(self)
    }
    #[inline(always)]
    fn gt(self, other: Self) -> bool {
        self > other
    }
    #[inline(always)]
    fn ge(self, other: Self) -> bool {
        self >= other
    }
    #[inline(always)]
    fn le(self, other: Self) -> bool {
        self <= other
    }
    #[inline(always)]
    fn eq(self, other: Self) -> bool {
        self == other
    }
    #[inline(always)]
    fn select(mask: bool, when_true: Self, when_false: Self) -> Self {
        if mask { when_true } else { when_false }
    }
    #[inline(always)]
    fn mask_true() -> bool {
        true
    }
    #[inline(always)]
    fn mask_not(mask: bool) -> bool {
        !mask
    }
    #[inline(always)]
    fn all(mask: bool) -> bool {
        mask
    }
}

impl Lane for f64x4 {
    /// All bits set in a lane where the comparison holds, none elsewhere.
    type Mask = f64x4;

    #[inline(always)]
    fn splat(value: f64) -> Self {
        f64x4::splat(value)
    }
    #[inline(always)]
    fn sqrt(self) -> Self {
        f64x4::sqrt(self)
    }
    #[inline(always)]
    fn gt(self, other: Self) -> f64x4 {
        self.simd_gt(other)
    }
    #[inline(always)]
    fn ge(self, other: Self) -> f64x4 {
        self.simd_ge(other)
    }
    #[inline(always)]
    fn le(self, other: Self) -> f64x4 {
        self.simd_le(other)
    }
    #[inline(always)]
    fn eq(self, other: Self) -> f64x4 {
        self.simd_eq(other)
    }
    #[inline(always)]
    fn select(mask: f64x4, when_true: Self, when_false: Self) -> Self {
        mask.blend(when_true, when_false)
    }
    #[inline(always)]
    fn mask_true() -> f64x4 {
        let zero = f64x4::splat(0.0);
        zero.simd_eq(zero)
    }
    #[inline(always)]
    fn mask_not(mask: f64x4) -> f64x4 {
        mask ^ Self::mask_true()
    }
    #[inline(always)]
    fn all(mask: f64x4) -> bool {
        mask.all()
    }
}

/// The four doubles starting at `values[0]`.
#[inline(always)]
pub(crate) fn load(values: &[f64]) -> f64x4 {
    f64x4::new([values[0], values[1], values[2], values[3]])
}
