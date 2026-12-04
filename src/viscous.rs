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

//! Lift-matched strip profile drag from Bora.
//!
//! Available with the `bora` feature. [Bora] is a Rust port of NeuralFoil with
//! analytic gradients; this module uses it to add a two-dimensional profile
//! drag to each strip of a solved lattice.
//!
//! The lattice already supplies the circulation, the lift and the induced drag.
//! Bora supplies only profile drag, read at the incidence that reproduces the
//! strip's own lift coefficient, so camber and lift are not counted twice. This
//! is an attached-flow correction: it does not model nonlinear lift or stall,
//! and it returns an error rather than clip a lift Bora cannot reach.
//!
//! Forces and moments are divided by dynamic pressure (m² and m³), the same
//! raw scale [`StripLoadCotangent`] seeds. Flight angles are radians, as
//! everywhere in the crate; the matched two-dimensional incidence Bora works in
//! is degrees. Speed is m/s and kinematic viscosity m²/s.
//!
//! Derivatives are analytic. The lift match uses Bora's own Jacobian and its
//! sensitivities follow from the implicit-function theorem; no finite
//! differences are used. [`StripLoadAdjoint::with_profiles`] carries them
//! through the coupled strip-load adjoint.
//!
//! [Bora]: https://docs.rs/bora-foil
//! [`StripLoadCotangent`]: crate::gradients::StripLoadCotangent
//! [`StripLoadAdjoint::with_profiles`]: crate::gradients::StripLoadAdjoint::with_profiles

use crate::core::{Scalar, Vec3};
use crate::error::{Result, ZephyrError};
use crate::geometry::MeshInput;
use crate::solver::{FlightCondition, VortexLatticeSolver};
use bora::input_index as ix;

pub use bora::{AeroInput, KulfanParameters, ModelSize, NUM_INPUTS, NeuralFoil, input_index};

/// Iteration cap of the lift-matching Newton solve.
const MATCH_ITERATIONS: usize = 35;
/// Lift-coefficient residual the match converges to.
const MATCH_TOLERANCE: Scalar = 1e-10;
/// Largest incidence step, degrees, of one Newton update.
const MATCH_STEP_DEG: Scalar = 2.0;
/// Incidence, degrees, beyond which the match is abandoned.
const MATCH_LIMIT_DEG: Scalar = 25.0;
/// Smallest lift slope, per degree, still taken as the attached branch.
const MINIMUM_SLOPE: Scalar = 0.005;

/// How a strip's lift coefficient selects the incidence Bora reads drag at.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum LiftMapping {
    /// Solve Bora's own lift curve for the strip lift, on the locally attached
    /// positive-slope branch starting from zero incidence.
    #[default]
    Matched,
    /// Invert a straight line through Bora's lift at ±1°. Lets a caller impose
    /// an aircraft lift limit independently of NeuralFoil; the drag is read at
    /// that linear incidence and makes no claim to nonlinear lift or stall
    /// consistency.
    Linear,
}

/// One strip's inputs to [`ProfileDrag::evaluate`].
#[derive(Clone, Debug)]
pub struct ProfileInput {
    /// Section shape and transition settings. Its `alpha` and `re` are
    /// overwritten by the lift match and by the strip chord.
    pub airfoil: AeroInput,
    /// Strip corners in lattice order: leading-edge left, leading-edge right,
    /// trailing-edge left, trailing-edge right. [`strip_corners`] returns them
    /// for every strip of a mesh, mirrored strips included.
    pub corners: [Vec3; 4],
    /// The strip's inviscid resultant force divided by dynamic pressure: the
    /// Kutta–Joukowski sum `StripLoadAdjoint::strip_forces` returns, equal to
    /// `StripLoads::body_force * StripLoads::area`.
    pub inviscid_force: Vec3,
    /// `+1` when the strip's left-to-right span and the freestream give an
    /// upward lift axis, `-1` on a port half meshed root to tip. This is fixed
    /// topology, not inferred from a deforming local tangent; [`strip_corners`]
    /// keeps it `+1` on both halves of a `y_duplicated` surface.
    pub normal_sign: Scalar,
    /// True airspeed, m/s.
    pub speed: Scalar,
    /// Kinematic viscosity, m²/s.
    pub kinematic_viscosity: Scalar,
    /// Smallest Bora analysis confidence accepted, in `[0, 1]`.
    pub minimum_confidence: Scalar,
    /// How the lift coefficient selects the incidence.
    pub lift_mapping: LiftMapping,
}

/// A strip's profile drag, cached with every partial its pullback needs.
#[derive(Clone, Debug)]
pub struct ProfileDrag {
    /// The physical strip quarter chord, including twist and dihedral, where
    /// the drag acts.
    pub point: Vec3,
    /// Profile drag force divided by dynamic pressure, along the freestream.
    pub force: Vec3,
    /// Matched two-dimensional incidence, degrees.
    pub effective_alpha_deg: Scalar,
    /// Bora's analysis confidence at the matched incidence.
    pub confidence: Scalar,
    /// Section profile drag coefficient.
    pub cd: Scalar,
    /// Section lift coefficient the drag was matched to.
    pub cl: Scalar,
    /// Chord Reynolds number.
    pub reynolds: Scalar,
    corners: [Vec3; 4],
    inviscid: Vec3,
    alpha: Scalar,
    beta: Scalar,
    direction: Vec3,
    lift_axis: Vec3,
    span: Vec3,
    normal_sign: Scalar,
    chord: Scalar,
    area: Scalar,
    speed: Scalar,
    viscosity: Scalar,
    cd_by_cl: Scalar,
    cd_by_input: [Scalar; NUM_INPUTS],
}

/// Reverse derivative of one functional of a profile drag force.
///
/// The functional is `force . F + moment . ((point - moment_point) x F)` with
/// `F` the drag and the moment point held fixed, matching
/// [`StripLoadAdjoint`](crate::gradients::StripLoadAdjoint).
#[derive(Clone, Debug, PartialEq)]
pub struct ProfilePullback {
    /// Cotangent of the strip's inviscid resultant force, which sets the lift
    /// coefficient the drag is matched to.
    pub inviscid_force: Vec3,
    /// Cotangents of the four corners, in [`ProfileInput::corners`] order.
    pub corners: [Vec3; 4],
    /// Per radian of angle of attack, through the drag direction and lift axis.
    pub alpha: Scalar,
    /// Per radian of sideslip, likewise.
    pub beta: Scalar,
    /// Per m/s of airspeed, through the Reynolds number.
    pub speed: Scalar,
    /// Per m²/s of kinematic viscosity, through the Reynolds number.
    pub kinematic_viscosity: Scalar,
    /// Cotangents of Bora's inputs, indexed by [`input_index`], at fixed lift.
    /// The incidence and Reynolds entries are zero: both are outputs of the
    /// strip here, and their paths are already in the fields above.
    pub airfoil: [Scalar; NUM_INPUTS],
}

impl ProfileDrag {
    /// Evaluates one strip's profile drag at `condition`.
    ///
    /// # Errors
    ///
    /// Returns [`ZephyrError::InvalidFlightCondition`] for a non-positive or
    /// non-finite speed or viscosity, a `normal_sign` other than ±1, a
    /// confidence threshold outside `[0, 1]`, nonzero angular rates (the
    /// strip's local velocity would then differ from the freestream), a lift
    /// the attached branch cannot reach, or a prediction below the confidence
    /// threshold; and [`ZephyrError::InvalidGeometry`] for a degenerate strip.
    pub fn evaluate(
        model: &NeuralFoil,
        input: &ProfileInput,
        condition: &FlightCondition,
    ) -> Result<Self> {
        let fail = |message: &str| ZephyrError::InvalidFlightCondition(message.into());
        let finite = |v: &Vec3| v.iter().all(|x| x.is_finite());
        if !input.speed.is_finite()
            || input.speed <= 0.0
            || !input.kinematic_viscosity.is_finite()
            || input.kinematic_viscosity <= 0.0
            || input.normal_sign.abs() != 1.0
            || !(0.0..=1.0).contains(&input.minimum_confidence)
        {
            return Err(fail(
                "invalid profile-drag speed, viscosity, orientation or confidence threshold",
            ));
        }
        if condition.roll_rate != 0.0 || condition.pitch_rate != 0.0 || condition.yaw_rate != 0.0 {
            return Err(fail("profile drag requires zero angular rates"));
        }
        if !condition.alpha.is_finite() || !condition.beta.is_finite() {
            return Err(fail("profile drag requires finite flight angles"));
        }
        let corners = input.corners;
        if !corners.iter().all(finite) || !finite(&input.inviscid_force) {
            return Err(ZephyrError::InvalidGeometry(
                "profile-drag strip corners and inviscid force must be finite".into(),
            ));
        }

        let chord = 0.5 * ((corners[2] - corners[0]).norm() + (corners[3] - corners[1]).norm());
        let (quarter_left, quarter_right, mean_chord) = quarter_chord(&corners);
        let area = mean_chord.cross(&(quarter_right - quarter_left)).norm();
        let direction = VortexLatticeSolver::freestream_direction(condition);
        let span = corners[1] - corners[0];
        let cross = direction.cross(&span);
        if !area.is_finite() || area <= 1e-14 || cross.norm() <= 1e-12 {
            return Err(ZephyrError::InvalidGeometry(
                "degenerate profile-drag strip geometry".into(),
            ));
        }
        let lift_axis = input.normal_sign * cross.normalize();
        let cl = input.inviscid_force.dot(&lift_axis) / area;

        let mut airfoil = input.airfoil;
        airfoil.re = input.speed * chord / input.kinematic_viscosity;
        let (evaluation, cd_by_cl, cd_by_input) = match input.lift_mapping {
            LiftMapping::Linear => linear_match(model, &mut airfoil, cl)?,
            LiftMapping::Matched => newton_match(model, &mut airfoil, cl)?,
        };
        let output = &evaluation.output;
        if output.analysis_confidence < input.minimum_confidence
            || !output.cd.is_finite()
            || output.cd <= 0.0
        {
            return Err(fail(
                "Bora profile drag has low analysis confidence or an invalid CD",
            ));
        }
        let cd = output.cd;
        Ok(Self {
            point: 0.5 * (quarter_left + quarter_right),
            force: area * cd * direction,
            effective_alpha_deg: airfoil.alpha,
            confidence: output.analysis_confidence,
            cd,
            cl,
            reynolds: airfoil.re,
            corners,
            inviscid: input.inviscid_force,
            alpha: condition.alpha,
            beta: condition.beta,
            direction,
            lift_axis,
            span,
            normal_sign: input.normal_sign,
            chord,
            area,
            speed: input.speed,
            viscosity: input.kinematic_viscosity,
            cd_by_cl,
            cd_by_input,
        })
    }

    /// The strip corners the drag was evaluated on, in
    /// [`ProfileInput::corners`] order.
    #[must_use]
    pub const fn corners(&self) -> &[Vec3; 4] {
        &self.corners
    }

    /// Analytic pullback of `force . F + moment . ((point - moment_point) x F)`.
    #[must_use]
    pub fn pullback(&self, force: Vec3, moment: Vec3, moment_point: Vec3) -> ProfilePullback {
        let bar_force = force + moment.cross(&(self.point - moment_point));
        let gain = bar_force.dot(&self.direction);
        let bar_cd = self.area * gain;
        let mut bar_area = self.cd * gain;
        let mut bar_direction = self.area * self.cd * bar_force;
        let bar_point = self.force.cross(&moment);

        // cl = inviscid . lift_axis / area, at fixed lift the drag moves only
        // through cl and the remaining Bora inputs.
        let bar_cl = bar_cd * self.cd_by_cl;
        let inviscid_force = bar_cl / self.area * self.lift_axis;
        let bar_lift = bar_cl / self.area * self.inviscid;
        bar_area -= bar_cl * self.cl / self.area;

        // lift_axis = sign * normalize(direction x span).
        let cross = self.direction.cross(&self.span);
        let unit = cross.normalize();
        let bar_cross = self.normal_sign * (bar_lift - unit * unit.dot(&bar_lift)) / cross.norm();
        bar_direction += self.span.cross(&bar_cross);
        let bar_span = bar_cross.cross(&self.direction);

        // Re = speed * chord / viscosity.
        let bar_re = bar_cd * self.cd_by_input[ix::RE];
        let bar_chord = bar_re * self.speed / self.viscosity;

        // area = |mean_chord x (qr - ql)|, point = (ql + qr) / 2.
        let c = &self.corners;
        let (quarter_left, quarter_right, mean_chord) = quarter_chord(c);
        let bar_area_cross = bar_area
            * mean_chord
                .cross(&(quarter_right - quarter_left))
                .normalize();
        let bar_quarter_span = bar_area_cross.cross(&mean_chord);
        let bar_mean_chord = (quarter_right - quarter_left).cross(&bar_area_cross);
        let bar_right = 0.5 * bar_point + bar_quarter_span;
        let bar_left = 0.5 * bar_point - bar_quarter_span;
        let left = 0.5 * (bar_chord * (c[2] - c[0]).normalize() + bar_mean_chord);
        let right = 0.5 * (bar_chord * (c[3] - c[1]).normalize() + bar_mean_chord);
        let corners = [
            0.75 * bar_left - left - bar_span,
            0.75 * bar_right - right + bar_span,
            0.25 * bar_left + left,
            0.25 * bar_right + right,
        ];

        let (sin_alpha, cos_alpha) = self.alpha.sin_cos();
        let (sin_beta, cos_beta) = self.beta.sin_cos();
        let by_alpha = Vec3::new(-sin_alpha * cos_beta, 0.0, cos_alpha * cos_beta);
        let by_beta = Vec3::new(-cos_alpha * sin_beta, cos_beta, -sin_alpha * sin_beta);

        let mut airfoil = self.cd_by_input.map(|v| bar_cd * v);
        airfoil[ix::ALPHA] = 0.0;
        airfoil[ix::RE] = 0.0;
        ProfilePullback {
            inviscid_force,
            corners,
            alpha: bar_direction.dot(&by_alpha),
            beta: bar_direction.dot(&by_beta),
            speed: bar_re * self.chord / self.viscosity,
            kinematic_viscosity: -bar_re * self.reynolds / self.viscosity,
            airfoil,
        }
    }
}

/// Left and right quarter-chord points and the mean chord vector of a strip.
fn quarter_chord(corners: &[Vec3; 4]) -> (Vec3, Vec3, Vec3) {
    let left = 0.75 * corners[0] + 0.25 * corners[2];
    let right = 0.75 * corners[1] + 0.25 * corners[3];
    let mean_chord = 0.5 * (corners[2] - corners[0] + corners[3] - corners[1]);
    (left, right, mean_chord)
}

type Matched = (bora::AeroResult, Scalar, [Scalar; NUM_INPUTS]);

/// Newton solve of Bora's lift curve for `cl`, and the fixed-lift drag partials.
fn newton_match(model: &NeuralFoil, airfoil: &mut AeroInput, cl: Scalar) -> Result<Matched> {
    let fail = |message: &str| Err(ZephyrError::InvalidFlightCondition(message.into()));
    airfoil.alpha = 0.0;
    for _ in 0..MATCH_ITERATIONS {
        let evaluation = model.analyze_with_gradients(airfoil);
        let residual = evaluation.output.cl - cl;
        let slope = evaluation.gradient.cl[ix::ALPHA];
        if !slope.is_finite() || slope <= MINIMUM_SLOPE {
            return fail("Bora lift match left the attached positive-slope branch");
        }
        if residual.abs() < MATCH_TOLERANCE {
            let cd_by_cl = evaluation.gradient.cd[ix::ALPHA] / slope;
            let cd_by_input = std::array::from_fn(|i| {
                evaluation.gradient.cd[i] - cd_by_cl * evaluation.gradient.cl[i]
            });
            return Ok((evaluation, cd_by_cl, cd_by_input));
        }
        airfoil.alpha -= (residual / slope).clamp(-MATCH_STEP_DEG, MATCH_STEP_DEG);
        if airfoil.alpha.abs() > MATCH_LIMIT_DEG {
            break;
        }
    }
    fail("Bora lift match did not converge on the attached branch")
}

/// Linear lift map through ±1°, and the drag partials along it.
fn linear_match(model: &NeuralFoil, airfoil: &mut AeroInput, cl: Scalar) -> Result<Matched> {
    airfoil.alpha = -1.0;
    let low = model.analyze_with_gradients(airfoil);
    airfoil.alpha = 1.0;
    let high = model.analyze_with_gradients(airfoil);
    let slope = 0.5 * (high.output.cl - low.output.cl);
    let intercept = 0.5 * (high.output.cl + low.output.cl);
    if !slope.is_finite() || slope <= MINIMUM_SLOPE {
        return Err(ZephyrError::InvalidFlightCondition(
            "invalid Bora linear lift slope".into(),
        ));
    }
    airfoil.alpha = (cl - intercept) / slope;
    let evaluation = model.analyze_with_gradients(airfoil);
    let cd_by_cl = evaluation.gradient.cd[ix::ALPHA] / slope;
    let alpha = airfoil.alpha;
    let cd_by_input = std::array::from_fn(|i| {
        let by_intercept = 0.5 * (high.gradient.cl[i] + low.gradient.cl[i]);
        let by_slope = 0.5 * (high.gradient.cl[i] - low.gradient.cl[i]);
        evaluation.gradient.cd[i] - cd_by_cl * (by_intercept + alpha * by_slope)
    });
    Ok((evaluation, cd_by_cl, cd_by_input))
}

/// Which input-mesh nodes form one lattice strip's corners.
pub(crate) struct StripNodes {
    /// Index into `MeshInput::surfaces`.
    pub surface: usize,
    /// Node indices in [`ProfileInput::corners`] order.
    pub nodes: [usize; 4],
    /// The strip belongs to the reflected half of a `y_duplicated` surface.
    pub mirrored: bool,
}

/// Every lattice strip's corner nodes, in lattice strip order.
///
/// A mesh surface's own strips run `j = 0..ny` with node `j` on the left; its
/// `y_duplicated` reflection follows with the endpoints swapped, as the
/// lattice builds it.
pub(crate) fn strip_nodes(input: &MeshInput) -> Vec<StripNodes> {
    let mut strips = Vec::new();
    for (surface_index, surface) in input.surfaces.iter().enumerate() {
        let trailing = surface.nx * (surface.ny + 1);
        let halves: &[bool] = if surface.y_duplicated {
            &[false, true]
        } else {
            &[false]
        };
        for &mirrored in halves {
            for j in 0..surface.ny {
                let (left, right) = if mirrored { (j + 1, j) } else { (j, j + 1) };
                strips.push(StripNodes {
                    surface: surface_index,
                    nodes: [left, right, trailing + left, trailing + right],
                    mirrored,
                });
            }
        }
    }
    strips
}

/// Every lattice strip's corners, in lattice strip order and
/// [`ProfileInput::corners`] order.
///
/// A `y_duplicated` surface contributes its own strips and then their
/// reflections, with left and right swapped as the lattice swaps them, so a
/// `normal_sign` of `+1` is correct on both halves.
#[must_use]
pub fn strip_corners(input: &MeshInput) -> Vec<[Vec3; 4]> {
    strip_nodes(input)
        .into_iter()
        .map(|strip| {
            let surface = &input.surfaces[strip.surface];
            strip.nodes.map(|node| {
                let point = surface.nodes[node];
                if strip.mirrored {
                    Vec3::new(point.x, 2.0 * surface.y_duplicate_plane - point.y, point.z)
                } else {
                    point
                }
            })
        })
        .collect()
}
