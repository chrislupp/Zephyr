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

//! The vortex core radius as a function of the source panel's geometry.
//!
//! The influence builder regularizes every horseshoe with a Leishman core
//! radius taken from the *source* panel: `0.0001 * width` for a target on the
//! same component, `max(0.0001 * chord, 0.0001 * width)` for a target on any
//! other. `width` is the bound segment's extent in the y-z plane and `chord` the
//! strip's mean chord, so moving a mesh node moves the radius too. The reverse
//! sweeps contract the kernel's radius derivative with their seeds and carry it
//! onto the source's bound endpoints or its strip chord through the gradients
//! here, for whichever branch the target selects.

use crate::core::{Scalar, Vec3};
use crate::solver::HorseshoeVortex;

/// The influence builder's default chord and width fractions. The gradient
/// paths assume the defaults, as the coefficient Trefftz sweep already does.
const FRACTION: Scalar = 0.0001;

/// One source panel's two core radii and their geometry derivatives.
#[derive(Clone, Copy, Debug)]
pub(crate) struct SourceCore {
    /// Radius seen from a target on the source's own component.
    pub same: Scalar,
    /// Radius seen from a target on any other component.
    pub other: Scalar,
    /// Whether `other` is the chord term of the maximum. At a tie the chord
    /// branch is taken, matching the Trefftz sweep's choice.
    other_from_chord: bool,
    /// `d(width)/d(right endpoint)`; the left endpoint's is its negative.
    width_gradient: Vec3,
}

impl SourceCore {
    /// The radii exactly as the influence builder evaluates them.
    #[inline]
    pub(crate) fn new(source: &HorseshoeVortex) -> Self {
        let dy = source.bound_vortex_right.y - source.bound_vortex_left.y;
        let dz = source.bound_vortex_right.z - source.bound_vortex_left.z;
        let width = dy.hypot(dz);
        let by_width = FRACTION * width;
        let by_chord = FRACTION * source.local_chord;
        Self {
            same: by_width,
            other: by_chord.max(by_width),
            other_from_chord: by_chord >= by_width,
            width_gradient: if width > 0.0 {
                Vec3::new(0.0, dy / width, dz / width)
            } else {
                Vec3::zeros()
            },
        }
    }

    /// Radius seen from a target that does or does not share the component.
    #[inline]
    pub(crate) fn radius(&self, same_component: bool) -> Scalar {
        if same_component {
            self.same
        } else {
            self.other
        }
    }

    /// Whether the other-component radius follows the strip chord rather than
    /// the panel width.
    #[inline]
    pub(crate) fn other_from_chord(&self) -> bool {
        self.other_from_chord
    }

    /// `d(radius)/d(right endpoint)` for the branch a target selects. Zero for
    /// the chord branch, which does not depend on the endpoints.
    #[inline]
    pub(crate) fn endpoint_gradient(&self, same_component: bool) -> Vec3 {
        if same_component || !self.other_from_chord {
            FRACTION * self.width_gradient
        } else {
            Vec3::zeros()
        }
    }

    /// `d(radius)/d(local chord)` for the branch a target selects.
    #[inline]
    pub(crate) fn chord_gradient(&self, same_component: bool) -> Scalar {
        if !same_component && self.other_from_chord {
            FRACTION
        } else {
            0.0
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn vortex(left: Vec3, right: Vec3, chord: Scalar) -> HorseshoeVortex {
        HorseshoeVortex {
            bound_vortex_left: left,
            bound_vortex_right: right,
            local_chord: chord,
            ..HorseshoeVortex::default()
        }
    }

    /// Bit-identical to the rule the influence builder and the sweeps used
    /// before the radius was differentiated.
    #[test]
    fn the_radii_are_the_builders() {
        for (left, right, chord) in [
            (Vec3::new(0.1, -0.3, 0.02), Vec3::new(0.12, 0.2, 0.07), 0.8),
            (Vec3::new(0.1, -0.3, 0.02), Vec3::new(0.12, 0.2, 0.07), 0.1),
            (Vec3::new(0.0, 0.5, 0.0), Vec3::new(0.0, 0.5, 0.0), 1.0),
        ] {
            let core = SourceCore::new(&vortex(left, right, chord));
            let width = (right.y - left.y).hypot(right.z - left.z);
            assert_eq!(core.same.to_bits(), (0.0001 * width).to_bits());
            assert_eq!(
                core.other.to_bits(),
                (0.0001 * chord).max(0.0001 * width).to_bits()
            );
            assert_eq!(core.radius(true), core.same);
            assert_eq!(core.radius(false), core.other);
        }
    }

    /// Each branch's derivative against central differences of the radius.
    #[test]
    fn the_gradients_match_central_differences() {
        let step = 1.0e-7;
        let left = Vec3::new(0.1, -0.3, 0.02);
        let right = Vec3::new(0.12, 0.2, 0.07);
        for chord in [0.8, 0.1] {
            let core = SourceCore::new(&vortex(left, right, chord));
            assert_eq!(core.other_from_chord(), chord > 0.5);
            for same in [true, false] {
                let radius = |left: Vec3, right: Vec3, chord: Scalar| {
                    SourceCore::new(&vortex(left, right, chord)).radius(same)
                };
                for d in 0..3 {
                    let mut plus = right;
                    let mut minus = right;
                    plus[d] += step;
                    minus[d] -= step;
                    let by_right =
                        (radius(left, plus, chord) - radius(left, minus, chord)) / (2.0 * step);
                    let mut plus = left;
                    let mut minus = left;
                    plus[d] += step;
                    minus[d] -= step;
                    let by_left =
                        (radius(plus, right, chord) - radius(minus, right, chord)) / (2.0 * step);
                    let exact = core.endpoint_gradient(same)[d];
                    assert!((exact - by_right).abs() < 1.0e-12, "{exact} vs {by_right}");
                    assert!((exact + by_left).abs() < 1.0e-12, "{exact} vs {by_left}");
                }
                let by_chord = (radius(left, right, chord + step)
                    - radius(left, right, chord - step))
                    / (2.0 * step);
                assert!((core.chord_gradient(same) - by_chord).abs() < 1.0e-12);
            }
        }
    }

    #[test]
    fn a_collapsed_panel_has_no_width_gradient() {
        let point = Vec3::new(0.0, 0.5, 0.0);
        let core = SourceCore::new(&vortex(point, point, 1.0));
        assert_eq!(core.endpoint_gradient(true), Vec3::zeros());
    }
}
