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

//! Bora profile drag on the strip loads.
//!
//! With the crate's `bora` feature, the `profile_drag` option attaches a
//! lift-matched two-dimensional profile drag to every strip. The strip arrays
//! of `strip_loads` then carry it, and `CDp` reports its total as a drag
//! coefficient. The correction is one-way: the circulation, the six
//! coefficients and an internal trim do not see it.

/// The inputs `profile_drag` adds, with their units.
pub(super) const PROFILE_INPUTS: [(&str, &str); 2] =
    [("airspeed", "m/s"), ("kinematic_viscosity", "m**2/s")];

#[cfg(feature = "bora")]
pub(super) use enabled::Settings;

/// Without the `bora` feature the option cannot be turned on, so its
/// settings have no value.
#[cfg(not(feature = "bora"))]
#[derive(Clone, Debug)]
pub(super) enum Settings {}

#[cfg(not(feature = "bora"))]
use {
    super::VlmDiscipline,
    crate::gradients::{StripLoadAdjoint, StripLoadCotangent},
    crate::philote::aero_evaluation::SolvedState,
    philote_mdo::Result,
};

/// Parse the `profile_drag` option: `None` when it is disabled.
#[cfg(not(feature = "bora"))]
pub(super) fn parse(value: &serde_json::Value) -> Result<Option<Settings>> {
    let enabled = match value {
        serde_json::Value::Null => false,
        serde_json::Value::Object(map) => map
            .get("enabled")
            .is_none_or(|enabled| enabled.as_bool() != Some(false)),
        _ => true,
    };
    if enabled {
        return Err(crate::philote::invalid(
            "profile_drag requires zephyr-vlm built with the `bora` feature",
        ));
    }
    Ok(None)
}

#[cfg(not(feature = "bora"))]
impl VlmDiscipline {
    /// Nothing to check without the feature.
    pub(super) fn check_profile_surfaces(&self, _settings: &Settings) -> Result<()> {
        Ok(())
    }

    /// Attach the configured profile drag; a no-op without the feature.
    pub(super) fn attach_profiles<'a>(
        &self,
        adjoint: StripLoadAdjoint<'a>,
        _state: &SolvedState,
    ) -> Result<StripLoadAdjoint<'a>> {
        Ok(adjoint)
    }

    /// Each functional's derivative with respect to the airspeed and the
    /// kinematic viscosity; none without the feature.
    pub(super) fn profile_scalars(
        &self,
        _adjoint: &StripLoadAdjoint<'_>,
        _columns: &[StripLoadCotangent],
    ) -> Result<Option<Vec<[f64; 2]>>> {
        Ok(None)
    }
}

#[cfg(feature = "bora")]
pub(super) use enabled::parse;

#[cfg(feature = "bora")]
mod enabled {
    use std::collections::BTreeMap;
    use std::sync::Arc;

    use philote_mdo::Result;

    use super::super::VlmDiscipline;
    use crate::gradients::{StripLoadAdjoint, StripLoadCotangent};
    use crate::philote::aero_evaluation::SolvedState;
    use crate::philote::{invalid, rejected, sized_input};
    use crate::viscous::{
        AeroInput, LiftMapping, ModelSize, NeuralFoil, ProfileDrag, ProfileInput, strip_corners,
    };

    /// The parsed `profile_drag` option.
    #[derive(Clone)]
    pub(in super::super) struct Settings {
        model: Arc<NeuralFoil>,
        size: ModelSize,
        /// The section of every surface not named in `airfoils`.
        airfoil: AeroInput,
        /// Sections by surface name.
        airfoils: BTreeMap<String, AeroInput>,
        lift_mapping: LiftMapping,
        minimum_confidence: f64,
    }

    impl std::fmt::Debug for Settings {
        fn fmt(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
            formatter
                .debug_struct("Settings")
                .field("size", &self.size.as_str())
                .field("airfoil", &self.airfoil)
                .field("airfoils", &self.airfoils)
                .field("lift_mapping", &self.lift_mapping)
                .field("minimum_confidence", &self.minimum_confidence)
                .finish_non_exhaustive()
        }
    }

    fn number(value: &serde_json::Value, name: &str) -> Result<f64> {
        value
            .as_f64()
            .filter(|number| number.is_finite())
            .ok_or_else(|| invalid(format!("profile_drag: `{name}` must be a finite number")))
    }

    /// One section: Bora's Kulfan parameters and transition settings, each
    /// optional and defaulting to Bora's own.
    fn airfoil(value: &serde_json::Value, name: &str) -> Result<AeroInput> {
        let map = value
            .as_object()
            .ok_or_else(|| invalid(format!("profile_drag: `{name}` must be an object")))?;
        let mut input = AeroInput::default();
        for (key, value) in map {
            let weights = |target: &mut [f64]| -> Result<()> {
                let values = value.as_array().filter(|v| v.len() == target.len());
                let values = values.ok_or_else(|| {
                    invalid(format!(
                        "profile_drag: `{key}` must list {} weights",
                        target.len()
                    ))
                })?;
                for (slot, value) in target.iter_mut().zip(values) {
                    *slot = number(value, key)?;
                }
                Ok(())
            };
            match key.as_str() {
                "upper_weights" => weights(&mut input.kulfan.upper_weights)?,
                "lower_weights" => weights(&mut input.kulfan.lower_weights)?,
                "leading_edge_weight" => input.kulfan.leading_edge_weight = number(value, key)?,
                "te_thickness" => input.kulfan.te_thickness = number(value, key)?,
                "n_crit" => input.n_crit = number(value, key)?,
                "xtr_upper" => input.xtr_upper = number(value, key)?,
                "xtr_lower" => input.xtr_lower = number(value, key)?,
                _ => {
                    return Err(invalid(format!(
                        "profile_drag: unknown airfoil field `{key}`"
                    )));
                }
            }
        }
        Ok(input)
    }

    /// Parse the `profile_drag` option: `None` when it is disabled.
    pub(in super::super) fn parse(value: &serde_json::Value) -> Result<Option<Settings>> {
        let map = match value {
            serde_json::Value::Null => return Ok(None),
            serde_json::Value::Object(map) => map,
            _ => return Err(invalid("profile_drag must be an object or null")),
        };
        let mut enabled = true;
        let mut size = ModelSize::default();
        let mut default = AeroInput::default();
        let mut airfoils = BTreeMap::new();
        let mut lift_mapping = LiftMapping::default();
        let mut minimum_confidence = 0.0;
        for (key, value) in map {
            match key.as_str() {
                "enabled" => {
                    enabled = value
                        .as_bool()
                        .ok_or_else(|| invalid("profile_drag: `enabled` must be a boolean"))?;
                }
                "model_size" => {
                    size = value
                        .as_str()
                        .and_then(|name| name.parse().ok())
                        .ok_or_else(|| invalid("profile_drag: unknown `model_size`"))?;
                }
                "lift_mapping" => {
                    lift_mapping = match value.as_str() {
                        Some("matched") => LiftMapping::Matched,
                        Some("linear") => LiftMapping::Linear,
                        _ => {
                            return Err(invalid(
                                "profile_drag: `lift_mapping` must be 'matched' or 'linear'",
                            ));
                        }
                    };
                }
                "minimum_confidence" => {
                    minimum_confidence = number(value, key)?;
                    if !(0.0..=1.0).contains(&minimum_confidence) {
                        return Err(invalid(
                            "profile_drag: `minimum_confidence` must lie in [0, 1]",
                        ));
                    }
                }
                "airfoil" => default = airfoil(value, key)?,
                "airfoils" => {
                    let entries = value.as_object().ok_or_else(|| {
                        invalid("profile_drag: `airfoils` must map surface names to airfoils")
                    })?;
                    for (surface, value) in entries {
                        airfoils.insert(surface.clone(), airfoil(value, surface)?);
                    }
                }
                _ => return Err(invalid(format!("profile_drag: unknown field `{key}`"))),
            }
        }
        if !enabled {
            return Ok(None);
        }
        let model =
            NeuralFoil::new(size).map_err(|error| invalid(format!("profile_drag: {error}")))?;
        Ok(Some(Settings {
            model: Arc::new(model),
            size,
            airfoil: default,
            airfoils,
            lift_mapping,
            minimum_confidence,
        }))
    }

    impl VlmDiscipline {
        /// Every surface an airfoil is given for must be configured.
        pub(in super::super) fn check_profile_surfaces(&self, settings: &Settings) -> Result<()> {
            match settings
                .airfoils
                .keys()
                .find(|name| !self.surfaces.iter().any(|surface| &surface.name == *name))
            {
                Some(name) => Err(invalid(format!(
                    "profile_drag: airfoil given for unknown surface '{name}'"
                ))),
                None => Ok(()),
            }
        }

        /// Match a profile to every strip of the solved state and attach them
        /// to `adjoint`, which is returned unchanged when the option is off.
        pub(in super::super) fn attach_profiles<'a>(
            &self,
            adjoint: StripLoadAdjoint<'a>,
            state: &SolvedState,
        ) -> Result<StripLoadAdjoint<'a>> {
            let Some(settings) = &self.profile else {
                return Ok(adjoint);
            };
            let refused = |e: crate::error::ZephyrError| rejected("profile_drag", e.to_string());
            let value = |name: &str| sized_input(&state.inputs, name, 1).map(|values| values[0]);
            let (speed, kinematic_viscosity) = (value("airspeed")?, value("kinematic_viscosity")?);
            let forces = adjoint.strip_forces();
            let corners = strip_corners(&state.mesh);
            let mut profiles = Vec::with_capacity(forces.len());
            for block in self.strip_blocks() {
                let name = &self.surfaces[block.surface].name;
                let airfoil = settings.airfoils.get(name).unwrap_or(&settings.airfoil);
                for strip in block.first..block.first + block.count {
                    let input = ProfileInput {
                        airfoil: *airfoil,
                        corners: corners[strip],
                        inviscid_force: forces[strip],
                        normal_sign: 1.0,
                        speed,
                        kinematic_viscosity,
                        minimum_confidence: settings.minimum_confidence,
                        lift_mapping: settings.lift_mapping,
                    };
                    let profile = ProfileDrag::evaluate(&settings.model, &input, &state.condition)
                        .map_err(refused)?;
                    profiles.push(Some(profile));
                }
            }
            adjoint.with_profiles(profiles).map_err(refused)
        }

        /// Each functional's derivative with respect to the airspeed and the
        /// kinematic viscosity, per unit dynamic pressure; `None` when no
        /// profile drag is configured.
        pub(in super::super) fn profile_scalars(
            &self,
            adjoint: &StripLoadAdjoint<'_>,
            columns: &[StripLoadCotangent],
        ) -> Result<Option<Vec<[f64; 2]>>> {
            if self.profile.is_none() {
                return Ok(None);
            }
            let pullbacks = adjoint
                .profile_cotangents(columns)
                .map_err(|e| rejected("profile_drag", e.to_string()))?;
            Ok(Some(
                pullbacks
                    .iter()
                    .map(|strips| {
                        strips.iter().flatten().fold([0.0; 2], |sum, pullback| {
                            [
                                sum[0] + pullback.speed,
                                sum[1] + pullback.kinematic_viscosity,
                            ]
                        })
                    })
                    .collect(),
            ))
        }
    }
}
