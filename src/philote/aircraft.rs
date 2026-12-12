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

//! A discipline over a section-based aircraft.
//!
//! [`VlmDiscipline`](super::VlmDiscipline) takes node meshes. This discipline
//! takes the other geometry the library reads: an [`Aircraft`] built from
//! sections, as an AVL file describes one. Its design inputs are each
//! section's chord, twist and leading edge, and every partial comes from the
//! selective analysis: one adjoint solve per output, with the section
//! derivatives read off the same reverse sweep.

use std::collections::HashMap;
use std::sync::Mutex;

use async_trait::async_trait;
use philote_mdo::registry::VariableRegistry;
use philote_mdo::traits::{Discipline, ExplicitDiscipline};
use philote_mdo::{ArrayMap, PartialMap, Result, impl_registry};

use super::vlm::{analysis_output, output_name};
use super::{flat, invalid, option_flag, option_tokens, rejected, scalar, sized_input};
use crate::analysis::{
    Analysis, AnalysisRequest, AnalysisResult, GradientRequest, GradientValue, Input, Output,
    SolverMode,
};
use crate::core::{SymmetryType, Vec3};
use crate::geometry::Aircraft;
use crate::gradients::GeometryVariable;
use crate::io::AvlReader;
use crate::solver::FlightCondition;

const OPTIONS: [(&str, &str); 7] = [
    ("avl_file", "str"),
    ("avl_geometry", "str"),
    ("outputs", "str"),
    ("fixed_inputs", "str"),
    ("analysis_mode", "str"),
    ("mirror_reuse", "bool"),
    ("symmetric_factorization", "bool"),
];

const DEFAULT_OUTPUTS: [&str; 6] = ["CL", "CD", "CY", "Cl", "Cm", "Cn"];

/// The scalar inputs every aircraft has, with their units.
const SCALARS: [(&str, &str); 12] = [
    ("alpha", "rad"),
    ("beta", "rad"),
    ("mach", ""),
    ("roll_rate", ""),
    ("pitch_rate", ""),
    ("yaw_rate", ""),
    ("reference_area", "m**2"),
    ("reference_chord", "m"),
    ("reference_span", "m"),
    ("moment_ref_x", "m"),
    ("moment_ref_y", "m"),
    ("moment_ref_z", "m"),
];

/// The per-section array inputs of each surface: suffix, units and the
/// library's design variable. Twist is in degrees, as geometry incidence is
/// everywhere in the crate.
const SECTION_INPUTS: [(&str, &str, GeometryVariable); 5] = [
    ("chord", "m", GeometryVariable::Chord),
    ("twist", "deg", GeometryVariable::Twist),
    ("x_le", "m", GeometryVariable::LeadingEdgeX),
    ("y_le", "m", GeometryVariable::LeadingEdgeY),
    ("z_le", "m", GeometryVariable::LeadingEdgeZ),
];

fn scalar_kind(name: &str) -> Option<Input> {
    Some(match name {
        "alpha" => Input::Alpha,
        "beta" => Input::Beta,
        "mach" => Input::Mach,
        "roll_rate" => Input::RollRate,
        "pitch_rate" => Input::PitchRate,
        "yaw_rate" => Input::YawRate,
        "reference_area" => Input::ReferenceArea,
        "reference_chord" => Input::ReferenceChord,
        "reference_span" => Input::ReferenceSpan,
        "moment_ref_x" => Input::MomentReference(0),
        "moment_ref_y" => Input::MomentReference(1),
        "moment_ref_z" => Input::MomentReference(2),
        _ => return None,
    })
}

/// A surface name as a variable-name stem: anything but a letter, a digit or
/// an underscore becomes an underscore.
fn stem(name: &str) -> String {
    name.chars()
        .map(|c| {
            if c.is_ascii_alphanumeric() || c == '_' {
                c
            } else {
                '_'
            }
        })
        .collect()
}

/// One input of the discipline and the entries of the engine it stands for.
struct Variable {
    name: String,
    units: &'static str,
    /// One engine input per element of the array.
    entries: Vec<Input>,
}

/// Explicit Philote discipline over a section-based [`Aircraft`].
///
/// The aircraft comes from the `avl_file` option (a path the server reads),
/// the `avl_geometry` option (the AVL text itself, for a client on another
/// machine; airfoil files it references are not resolved) or
/// [`AircraftDiscipline::new`]. Its paneling, controls, airfoils and
/// mirroring are the aircraft's own.
///
/// # Inputs
///
/// - For each surface, with `<surface>` its name (characters other than
///   letters, digits and underscores replaced by underscores), one value per
///   section: `<surface>_chord` (m), `<surface>_twist` (degrees),
///   `<surface>_x_le`, `<surface>_y_le` and `<surface>_z_le` (m). The values
///   replace the aircraft's, so a client starts from the file's.
/// - `alpha` and `beta` (radians), `mach`, the normalized `roll_rate`,
///   `pitch_rate` and `yaw_rate`, the reference quantities `reference_area`,
///   `reference_chord`, `reference_span` and `moment_ref_x`/`_y`/`_z`, and a
///   `control_<name>` deflection (radians) per control of the aircraft.
///
/// # Outputs
///
/// The `outputs` option selects from `CL`, `CD`, `CY`, `Cl`, `Cm`, `Cn`,
/// `CDi_near`, `CDv`, `CL_far`, `CY_far`, `CDi`, `e` and a hinge-moment
/// coefficient `Ch_<control>` per control; the default is the first six.
/// Every output has an analytical partial with respect to every input not
/// listed in `fixed_inputs`.
///
/// `analysis_mode` is `"full"` or `"half_wing"`, the latter for an aircraft
/// whose every surface is mirrored about `y = 0` at a symmetric condition.
/// An aircraft with an image plane (AVL's `iYsym` or `iZsym`) is refused:
/// mirror its surfaces with `YDUPLICATE` instead.
pub struct AircraftDiscipline {
    registry: VariableRegistry,
    aircraft: Option<Aircraft>,
    outputs: Vec<String>,
    fixed_inputs: Vec<String>,
    mode: SolverMode,
    mirror_reuse: bool,
    symmetric_factorization: bool,
    /// The analysis of the last geometry, keyed by the values that shape it.
    cache: Mutex<Option<(Vec<f64>, Analysis)>>,
}

impl Default for AircraftDiscipline {
    fn default() -> Self {
        Self {
            registry: VariableRegistry::new(false),
            aircraft: None,
            outputs: DEFAULT_OUTPUTS.map(String::from).to_vec(),
            fixed_inputs: Vec::new(),
            mode: SolverMode::Full,
            mirror_reuse: false,
            symmetric_factorization: false,
            cache: Mutex::new(None),
        }
    }
}

impl AircraftDiscipline {
    /// A discipline over `aircraft`, which the `avl_file` and `avl_geometry`
    /// options may still replace.
    #[must_use]
    pub fn new(aircraft: Aircraft) -> Self {
        Self {
            aircraft: Some(aircraft),
            ..Self::default()
        }
    }

    /// The aircraft the discipline evaluates, before any input is applied.
    #[must_use]
    pub fn aircraft(&self) -> Option<&Aircraft> {
        self.aircraft.as_ref()
    }

    fn configured(&self) -> Result<&Aircraft> {
        self.aircraft.as_ref().ok_or_else(|| {
            invalid("no aircraft: set the avl_file or avl_geometry option before setup")
        })
    }

    /// The names of the aircraft's controls, in the order the analysis
    /// indexes hinge moments.
    fn control_names(&self) -> Vec<String> {
        self.aircraft
            .as_ref()
            .map(|aircraft| Analysis::from_aircraft(aircraft).control_names())
            .unwrap_or_default()
    }

    /// Every input, in registration order.
    fn variables(&self) -> Result<Vec<Variable>> {
        let aircraft = self.configured()?;
        let mut variables = Vec::new();
        for (surface, definition) in aircraft.surfaces().iter().enumerate() {
            for (suffix, units, variable) in SECTION_INPUTS {
                variables.push(Variable {
                    name: format!("{}_{suffix}", stem(definition.name())),
                    units,
                    entries: (0..definition.sections().len())
                        .map(|section| Input::Section {
                            surface,
                            section,
                            variable,
                        })
                        .collect(),
                });
            }
        }
        for (name, units) in SCALARS {
            variables.push(Variable {
                name: name.to_owned(),
                units,
                entries: vec![scalar_kind(name).expect("a known scalar")],
            });
        }
        for control in self.control_names() {
            variables.push(Variable {
                name: format!("control_{control}"),
                units: "rad",
                entries: vec![Input::Control(control)],
            });
        }
        Ok(variables)
    }

    fn output(&self, name: &str) -> Result<Output> {
        match name.strip_prefix("Ch_") {
            Some(control) => self
                .control_names()
                .iter()
                .position(|known| known == control)
                .map(Output::HingeMoment)
                .ok_or_else(|| invalid(format!("output '{name}' names an unknown control"))),
            None => analysis_output(name),
        }
    }

    fn active(&self, input: &str) -> bool {
        !self.fixed_inputs.iter().any(|name| name == input)
    }

    /// The aircraft with the section and reference inputs applied, the flight
    /// condition, and the values that shape the geometry.
    fn state(&self, inputs: &ArrayMap) -> Result<(Aircraft, FlightCondition, Vec<f64>)> {
        let mut aircraft = self.configured()?.clone();
        let mut key = Vec::new();
        let count = aircraft.surfaces().len();
        for surface in 0..count {
            let (name, sections) = {
                let definition = &aircraft.surfaces()[surface];
                (stem(definition.name()), definition.sections().len())
            };
            let read = |suffix: &str| sized_input(inputs, &format!("{name}_{suffix}"), sections);
            let (chord, twist) = (read("chord")?, read("twist")?);
            let (x, y, z) = (read("x_le")?, read("y_le")?, read("z_le")?);
            for (index, section) in aircraft.surfaces_mut()[surface]
                .sections_mut()
                .iter_mut()
                .enumerate()
            {
                section.set_chord(chord[index]);
                section.set_twist_degrees(twist[index]);
                section.set_leading_edge(Vec3::new(x[index], y[index], z[index]));
            }
            for values in [chord, twist, x, y, z] {
                key.extend(values);
            }
        }
        let value = |name: &str| sized_input(inputs, name, 1).map(|values| values[0]);
        aircraft.set_reference_area(value("reference_area")?);
        aircraft.set_reference_chord(value("reference_chord")?);
        aircraft.set_reference_span(value("reference_span")?);
        aircraft.set_moment_reference_point(Vec3::new(
            value("moment_ref_x")?,
            value("moment_ref_y")?,
            value("moment_ref_z")?,
        ));
        key.extend([
            aircraft.reference_area(),
            aircraft.reference_chord(),
            aircraft.reference_span(),
        ]);
        key.extend(aircraft.moment_reference_point().iter());
        let condition = FlightCondition {
            alpha: value("alpha")?,
            beta: value("beta")?,
            mach: value("mach")?,
            roll_rate: value("roll_rate")?,
            pitch_rate: value("pitch_rate")?,
            yaw_rate: value("yaw_rate")?,
            control_deflections: self
                .control_names()
                .into_iter()
                .map(|control| {
                    let deflection = value(&format!("control_{control}"))?;
                    Ok((control, deflection))
                })
                .collect::<Result<_>>()?,
            ..FlightCondition::default()
        };
        Ok((aircraft, condition, key))
    }

    fn evaluate(&self, inputs: &ArrayMap, request: &AnalysisRequest) -> Result<AnalysisResult> {
        let (aircraft, condition, key) = self.state(inputs)?;
        let mut cache = self
            .cache
            .lock()
            .map_err(|_| invalid("analysis cache is poisoned"))?;
        if cache.as_ref().is_none_or(|(previous, _)| previous != &key) {
            let mut analysis = Analysis::from_aircraft(&aircraft);
            analysis.set_mirror_reuse(self.mirror_reuse);
            analysis.set_symmetric_factorization(self.symmetric_factorization);
            *cache = Some((key, analysis));
        }
        let (_, analysis) = cache.as_mut().expect("cached analysis");
        analysis
            .evaluate(&condition, request)
            .map_err(|e| rejected("aircraft analysis", e.to_string()))
    }

    fn requested(&self) -> Result<Vec<(String, Output)>> {
        self.outputs
            .iter()
            .map(|name| Ok((name.clone(), self.output(name)?)))
            .collect()
    }
}

impl Discipline for AircraftDiscipline {
    impl_registry!(registry);

    fn name(&self) -> &str {
        "ZephyrAircraft"
    }

    fn is_differentiable(&self) -> bool {
        true
    }

    fn provides_gradients(&self) -> bool {
        true
    }

    fn initialize(&mut self) -> Result<()> {
        for (name, kind) in OPTIONS {
            self.add_option(name, kind)?;
        }
        Ok(())
    }

    fn set_options(&mut self, options: &HashMap<String, serde_json::Value>) -> Result<()> {
        if let Some(name) = options
            .keys()
            .find(|name| !OPTIONS.iter().any(|(known, _)| known == name))
        {
            return Err(invalid(format!("unknown option `{name}`")));
        }
        // Parsed before anything is stored, so a rejected request leaves the
        // configuration as it was. Absent options keep their value.
        let text = |name: &str| -> Result<Option<&str>> {
            options.get(name).map_or(Ok(None), |value| {
                value
                    .as_str()
                    .map(Some)
                    .ok_or_else(|| invalid(format!("option `{name}` must be a string")))
            })
        };
        let refused = |e: crate::error::ZephyrError| invalid(format!("AVL geometry: {e}"));
        let mut aircraft = None;
        if let Some(path) = text("avl_file")? {
            aircraft = Some(AvlReader::default().read_path(path).map_err(refused)?);
        }
        if let Some(content) = text("avl_geometry")? {
            aircraft = Some(AvlReader::default().read_str(content).map_err(refused)?);
        }
        let outputs = options
            .get("outputs")
            .map(|value| option_tokens(value, "outputs"))
            .transpose()?;
        if let Some(outputs) = &outputs {
            for name in outputs {
                if name.strip_prefix("Ch_").is_none_or(str::is_empty) {
                    analysis_output(name)?;
                }
            }
            let mut unique = std::collections::BTreeSet::new();
            if outputs.is_empty() || !outputs.iter().all(|name| unique.insert(name)) {
                return Err(invalid("outputs must name at least one output, each once"));
            }
        }
        let fixed_inputs = options
            .get("fixed_inputs")
            .map(|value| option_tokens(value, "fixed_inputs"))
            .transpose()?;
        let mode = match text("analysis_mode")? {
            None => self.mode,
            Some("full") => SolverMode::Full,
            Some("half_wing") => SolverMode::HalfWing,
            Some(_) => return Err(invalid("analysis_mode must be 'full' or 'half_wing'")),
        };
        let flag = |name: &str, current: bool| -> Result<bool> {
            options
                .get(name)
                .map_or(Ok(current), |value| option_flag(value, name))
        };
        let mirror_reuse = flag("mirror_reuse", self.mirror_reuse)?;
        let symmetric_factorization =
            flag("symmetric_factorization", self.symmetric_factorization)?;

        if let Some(aircraft) = aircraft {
            self.aircraft = Some(aircraft);
        }
        if let Some(outputs) = outputs {
            self.outputs = outputs;
        }
        if let Some(fixed_inputs) = fixed_inputs {
            self.fixed_inputs = fixed_inputs;
        }
        self.mode = mode;
        self.mirror_reuse = mirror_reuse;
        self.symmetric_factorization = symmetric_factorization;
        if let Ok(mut cache) = self.cache.lock() {
            *cache = None;
        }
        Ok(())
    }

    fn setup(&mut self) -> Result<()> {
        let aircraft = self.configured()?;
        if aircraft.surfaces().is_empty() {
            return Err(invalid("the aircraft has no surfaces"));
        }
        let variables = self.variables()?;
        let outputs = self.requested()?;
        let mut unique = std::collections::BTreeSet::new();
        for name in variables
            .iter()
            .map(|variable| &variable.name)
            .chain(outputs.iter().map(|(name, _)| name))
        {
            if !unique.insert(name) {
                return Err(invalid(format!("input/output name collision '{name}'")));
            }
        }
        for input in &self.fixed_inputs {
            if !variables.iter().any(|variable| &variable.name == input) {
                return Err(invalid(format!("unknown fixed input {input}")));
            }
        }
        // The selective analysis holds the lattice and its mirrored copies,
        // not an image system.
        if aircraft.y_symmetry() != SymmetryType::None
            || aircraft.z_symmetry() != SymmetryType::None
        {
            return Err(invalid(
                "an aircraft with an image plane (iYsym or iZsym) is not supported; mirror its \
                 surfaces with YDUPLICATE instead",
            ));
        }
        for variable in variables {
            self.add_input(&variable.name, &[variable.entries.len()], variable.units)?;
        }
        for (name, _) in outputs {
            self.add_output(&name, &[1], "")?;
        }
        Ok(())
    }

    fn setup_partials(&mut self) -> Result<()> {
        let variables = self.variables()?;
        for output in self.outputs.clone() {
            for variable in &variables {
                if self.active(&variable.name) {
                    self.declare_partials(&output, &variable.name)?;
                }
            }
        }
        Ok(())
    }
}

#[async_trait]
impl ExplicitDiscipline for AircraftDiscipline {
    async fn compute(&self, inputs: &ArrayMap) -> Result<ArrayMap> {
        let outputs = self.requested()?;
        let request = AnalysisRequest {
            mode: self.mode,
            outputs: outputs.iter().map(|(_, output)| *output).collect(),
            ..AnalysisRequest::default()
        };
        let result = self.evaluate(inputs, &request)?;
        Ok(outputs
            .into_iter()
            .map(|(name, output)| (name, scalar(result.outputs[&output])))
            .collect())
    }

    async fn compute_partials(&self, inputs: &ArrayMap) -> Result<PartialMap> {
        let outputs = self.requested()?;
        let variables: Vec<Variable> = self
            .variables()?
            .into_iter()
            .filter(|variable| self.active(&variable.name))
            .collect();
        let mut gradients = Vec::new();
        for (_, output) in &outputs {
            for variable in &variables {
                for input in &variable.entries {
                    gradients.push(GradientRequest {
                        output: *output,
                        input: input.clone(),
                    });
                }
            }
        }
        let request = AnalysisRequest {
            mode: self.mode,
            gradients,
            ..AnalysisRequest::default()
        };
        let result = self.evaluate(inputs, &request)?;
        let mut partials = PartialMap::new();
        for (name, output) in &outputs {
            for variable in &variables {
                let values = variable
                    .entries
                    .iter()
                    .map(|input| {
                        result
                            .gradients
                            .iter()
                            .find(|gradient| {
                                gradient.request.output == *output
                                    && gradient.request.input == *input
                            })
                            .and_then(|gradient| match &gradient.value {
                                GradientValue::Scalar(value) => Some(*value),
                                _ => None,
                            })
                            .ok_or_else(|| {
                                rejected(
                                    "aircraft analysis",
                                    format!(
                                        "no scalar derivative of {} by {}",
                                        output_name(*output),
                                        variable.name
                                    ),
                                )
                            })
                    })
                    .collect::<Result<Vec<f64>>>()?;
                partials.insert((name.clone(), variable.name.clone()), flat(values));
            }
        }
        Ok(partials)
    }
}
