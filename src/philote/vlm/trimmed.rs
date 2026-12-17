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
//! Internal trim on the selective analysis: `trim` with the `analysis_*`
//! options.
//!
//! The trim's Newton iteration, and every output and partial at the trimmed
//! condition, run through one [`Analysis`](crate::analysis::Analysis) in the
//! selected mode, so `analysis_mode: "half_wing"` trims a symmetric aircraft
//! on one semispan. The outputs are the selected coefficients at the trimmed
//! condition and the solved states; the partials are the pairs
//! `analysis_gradients` names, as totals through the trim.

use std::sync::MutexGuard;

use philote_mdo::{ArrayMap, PartialMap, Result};

use super::{Selection, VlmDiscipline, gradient_values};
use crate::analysis::{AnalysisRequest, Details, GradientRequest, Input, Output, SolverMode};
use crate::philote::{flat, invalid, rejected, scalar};
use crate::trim::{MeshTrimProblem, MeshTrimSolver, SelectiveTrimSolution};

/// What a trimmed selective discipline reports, resolved at setup.
#[derive(Clone, Debug)]
pub(super) struct Plan {
    mode: SolverMode,
    /// The analysis outputs reported, by public name: the selected ones and
    /// those a gradient names.
    outputs: Vec<(String, Output)>,
    /// The solved outputs: the trim variables and the surfaces a mixer drives.
    states: Vec<String>,
    /// The declared partials, output then input.
    pairs: Vec<(String, String)>,
}

impl Plan {
    /// Every output name, analysis outputs first.
    pub(super) fn output_names(&self) -> Vec<String> {
        self.outputs
            .iter()
            .map(|(name, _)| name.clone())
            .chain(self.states.iter().cloned())
            .collect()
    }

    /// Whether `name` is a solved state rather than an analysis output.
    pub(super) fn is_state(&self, name: &str) -> bool {
        self.states.iter().any(|state| state == name)
    }

    pub(super) fn pairs(&self) -> &[(String, String)] {
        &self.pairs
    }

    fn output(&self, name: &str) -> Option<Output> {
        self.outputs
            .iter()
            .find(|(known, _)| known == name)
            .map(|(_, output)| *output)
    }
}

/// A converged trim and what was derived from it, for one set of inputs.
#[derive(Debug)]
pub(super) struct State {
    inputs: ArrayMap,
    pub(super) solution: SelectiveTrimSolution,
    partials: Option<PartialMap>,
}

impl VlmDiscipline {
    /// Resolve the `analysis_*` selection against the trim problem.
    pub(super) fn trimmed_plan(
        &self,
        selection: &Selection,
        problem: &MeshTrimProblem,
    ) -> Result<Plan> {
        let mut states: Vec<String> = problem.variables.iter().map(|v| v.name.clone()).collect();
        if let Some(mixer) = &problem.mixer {
            states.extend(mixer.surfaces.iter().map(|s| format!("control_{s}")));
        }
        let mut outputs = selection
            .outputs
            .iter()
            .map(|name| self.selective_output(name))
            .collect::<Result<Vec<_>>>()?;
        let inputs = self.physical_inputs();
        let mut pairs: Vec<(String, String)> = Vec::new();
        for (output, input) in &selection.gradients {
            if !states.contains(output) {
                outputs.push(self.selective_output(output)?);
            }
            if !inputs.contains(input) {
                return Err(invalid(if self.owned(input) {
                    format!(
                        "analysis_gradients names '{input}', which the trim solves for; it is \
                         an output"
                    )
                } else {
                    format!("unknown analysis input '{input}'")
                }));
            }
            if selection.mode == SolverMode::HalfWing && self.antisymmetric_input(input) {
                return Err(invalid(format!(
                    "analysis_gradients names '{input}': half-wing mode holds no antisymmetric \
                     response to differentiate; use analysis_mode 'full'"
                )));
            }
            if !pairs.contains(&(output.clone(), input.clone())) {
                pairs.push((output.clone(), input.clone()));
            }
        }
        outputs.sort();
        outputs.dedup();
        Ok(Plan {
            mode: selection.mode,
            outputs: outputs
                .into_iter()
                .map(|output| (self.selective_output_name(output), output))
                .collect(),
            states,
            pairs,
        })
    }

    /// Whether `input` is a lateral state or an antisymmetric control.
    fn antisymmetric_input(&self, input: &str) -> bool {
        matches!(input, "beta" | "roll_rate" | "yaw_rate")
            || input.strip_prefix("control_").is_some_and(|name| {
                self.surfaces.iter().any(|surface| {
                    surface
                        .controls
                        .iter()
                        .any(|control| control.name == name && control.duplicate_sign != 1.0)
                })
            })
    }

    /// The trim converged for `inputs`, solving it unless it is cached.
    pub(super) fn trimmed_state(
        &self,
        plan: &Plan,
        inputs: &ArrayMap,
    ) -> Result<MutexGuard<'_, Option<State>>> {
        let mut cache = self
            .trimmed_cache
            .lock()
            .map_err(|_| rejected("cache", "poisoned solution cache"))?;
        if cache.as_ref().is_none_or(|state| state.inputs != *inputs) {
            *cache = None;
            self.require_finite_trim_inputs(inputs)?;
            let mesh = self.build_mesh(inputs)?;
            let condition = self.build_condition(inputs)?;
            let problem = self
                .trim
                .as_ref()
                .expect("a trimmed plan has a trim problem");
            let solution = MeshTrimSolver
                .solve_selective(
                    self.settings.analysis(&mesh),
                    plan.mode,
                    &condition,
                    problem,
                    &crate::philote::trim::targets(inputs, problem)?,
                    &crate::philote::trim::external(inputs, problem)?,
                )
                .map_err(|e| rejected("trim", e.to_string()))?;
            *cache = Some(State {
                inputs: inputs.clone(),
                solution,
                partials: None,
            });
        }
        Ok(cache)
    }

    /// The selected outputs at the trimmed condition, and the solved states.
    pub(super) fn compute_trimmed(&self, plan: &Plan, inputs: &ArrayMap) -> Result<ArrayMap> {
        let mut cache = self.trimmed_state(plan, inputs)?;
        let solution = &mut cache.as_mut().expect("solved state").solution;
        let mut request = AnalysisRequest {
            mode: plan.mode,
            outputs: plan.outputs.iter().map(|(_, output)| *output).collect(),
            ..AnalysisRequest::default()
        };
        if self.panel_outputs {
            request.details = Details {
                circulation: true,
                induced_velocity: true,
                surface_loads: true,
            };
        }
        let condition = solution.condition.clone();
        let result = solution
            .analysis
            .evaluate(&condition, &request)
            .map_err(|e| rejected("selective analysis", e.to_string()))?;
        let mut outputs: ArrayMap = plan
            .outputs
            .iter()
            .map(|(name, output)| (name.clone(), scalar(result.outputs[output])))
            .collect();
        for (variable, value) in solution
            .problem
            .variables
            .iter()
            .zip(solution.states.iter())
        {
            outputs.insert(variable.name.clone(), scalar(*value));
        }
        if let Some(mixer) = &solution.problem.mixer {
            for surface in &mixer.surfaces {
                let value = condition
                    .control_deflections
                    .iter()
                    .find(|(name, _)| name == surface)
                    .expect("realized control")
                    .1;
                outputs.insert(format!("control_{surface}"), scalar(value));
            }
        }
        if let (Some(circulation), Some(induced), Some(loads)) = (
            &result.circulation,
            &result.induced_velocity,
            &result.surface_loads,
        ) {
            self.insert_panel_fields(circulation, induced, loads, &mut outputs);
        }
        Ok(outputs)
    }

    /// The declared pairs as totals through the trim: an output's direct
    /// partial plus, for every solved operating variable, its sensitivity to
    /// that variable times the variable's trim response.
    pub(super) fn trimmed_partials(&self, plan: &Plan, inputs: &ArrayMap) -> Result<PartialMap> {
        let mut cache = self.trimmed_state(plan, inputs)?;
        let state = cache.as_mut().expect("solved state");
        if let Some(partials) = &state.partials {
            return Ok(partials.clone());
        }
        let solution = &mut state.solution;
        let nodes = plan
            .pairs
            .iter()
            .any(|(_, input)| self.surfaces.iter().any(|s| &s.name == input));
        let geometry = self.control_geometry();
        let mut extra: Vec<(String, Input)> = Vec::new();
        for (_, input) in &plan.pairs {
            if geometry.iter().any(|known| &known.name == input)
                && !extra.iter().any(|(name, _)| name == input)
            {
                extra.push((input.clone(), self.analysis_input(input)?));
            }
        }
        let responses = solution
            .compute_partials_with(&[], nodes, &extra)
            .map_err(|e| rejected("trim_partials", e.to_string()))?;

        // The operating variables the trim solved that the analysis takes as
        // inputs. A mixer command is not one; it acts through its surfaces.
        let mut solved: Vec<(String, Input)> = solution
            .problem
            .variables
            .iter()
            .filter_map(|v| Some((v.name.clone(), self.analysis_input(&v.name).ok()?)))
            .collect();
        if let Some(mixer) = &solution.problem.mixer {
            for surface in &mixer.surfaces {
                solved.push((
                    format!("control_{surface}"),
                    Input::Control(surface.clone()),
                ));
            }
        }
        let mut request = AnalysisRequest {
            mode: plan.mode,
            ..AnalysisRequest::default()
        };
        for (output, input) in &plan.pairs {
            let Some(output) = plan.output(output) else {
                continue;
            };
            // Balance targets and external loads have no direct effect.
            let direct = self.analysis_input(input).ok();
            for input in direct
                .into_iter()
                .chain(solved.iter().map(|(_, i)| i.clone()))
            {
                let gradient = GradientRequest { output, input };
                if !request.gradients.contains(&gradient) {
                    request.gradients.push(gradient);
                }
            }
        }
        let condition = solution.condition.clone();
        let result = solution
            .analysis
            .evaluate(&condition, &request)
            .map_err(|e| rejected("selective analysis", e.to_string()))?;
        let gradient = |output: Output, input: &Input| {
            result
                .gradients
                .iter()
                .find(|g| g.request.output == output && g.request.input == *input)
                .map(|g| gradient_values(g.value.clone()))
                .expect("every requested gradient is returned")
        };
        let mut partials = PartialMap::new();
        for (name, input) in &plan.pairs {
            let key = (name.clone(), input.clone());
            let values = match plan.output(name) {
                Some(output) => {
                    let mut total = self
                        .analysis_input(input)
                        .map_or_else(|_| vec![0.0], |direct| gradient(output, &direct));
                    for (state, state_input) in &solved {
                        let sensitivity = gradient(output, state_input)[0];
                        let response = &responses[&(state.clone(), input.clone())];
                        for (total, response) in total.iter_mut().zip(response) {
                            *total += sensitivity * response;
                        }
                    }
                    total
                }
                None => responses[&key].clone(),
            };
            partials.insert(key, flat(values));
        }
        state.partials = Some(partials.clone());
        Ok(partials)
    }
}
