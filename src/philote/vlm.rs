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

//! Node mesh and flight condition to force and moment coefficients, with
//! adjoint partials.
//!
//! Ports the v0.2.0 C++ `VlmDiscipline`. Node partials come from
//! [`GradientCalculator::compute_mesh_node_gradients`], so the cost is one
//! transposed solve per output rather than one primal solve per node
//! coordinate — the reason to run this through an adjoint at all.

mod profile;
mod stability;
mod strip;
mod trimmed;

use crate::analysis::{
    Analysis, AnalysisRequest, Details, GradientRequest, GradientValue, Input, Output, SolverMode,
    evaluate_at_solution,
};
use std::collections::{BTreeMap, HashMap};
use std::sync::{Mutex, MutexGuard};

use async_trait::async_trait;
use philote_mdo::{
    ArrayMap, PartialMap, Result, impl_registry,
    registry::VariableRegistry,
    traits::{Discipline, ExplicitDiscipline},
};

use super::aero_evaluation::SolvedState;
use super::{
    flat, invalid, option_flag, option_tokens, option_usize, rejected, scalar, scalar_input,
    sized_input, token_flag, token_usize,
};
use crate::aero::ForceCalculator;
use crate::aero::SurfaceLoads;
use crate::core::{MatX, SymmetryType, Vec3, VecX};
use crate::geometry::{MeshControlSurface, MeshInput, SurfaceMesh};
use crate::gradients::GradientCalculator;
use crate::solver::{FlightCondition, SymmetryConfig, VortexLatticeSolver};
use crate::trim::{
    AeroQuantity, MeshTrimProblem, MeshTrimSolver, aerodynamic_values, dimensional_rows,
    linearize_aerodynamics,
};

/// Per-surface configuration supplied through discipline options.
#[derive(Clone, Debug)]
pub struct SurfaceOption {
    /// Controls attached to material locations in this surface mesh.
    pub controls: Vec<MeshControlSurface>,
    /// Variable name carrying this surface's nodes.
    pub name: String,
    /// Chordwise panel count.
    pub nx: usize,
    /// Spanwise panel count.
    pub ny: usize,
    /// Whether the surface trails a wake.
    pub has_wake: bool,
    /// Whether the surface is mirrored about a spanwise plane.
    pub y_duplicated: bool,
    /// The mirror plane, when duplicated.
    pub y_duplicate_plane: f64,
    /// Component index, which selects the inter-panel core radius.
    pub component_index: usize,
    /// Whether the freestream acts on this surface.
    pub affected_by_freestream: bool,
}

impl Default for SurfaceOption {
    fn default() -> Self {
        Self {
            controls: Vec::new(),
            name: "Wing".into(),
            nx: 1,
            ny: 1,
            has_wake: true,
            y_duplicated: false,
            y_duplicate_plane: 0.0,
            component_index: 0,
            affected_by_freestream: true,
        }
    }
}

impl SurfaceOption {
    /// Number of node coordinates this surface contributes.
    fn node_values(&self) -> usize {
        (self.nx + 1) * (self.ny + 1) * 3
    }
}

/// The six coefficient outputs, in the order the C++ discipline used.
const OUTPUTS: [&str; 6] = ["CL", "CD", "CY", "Cl", "Cm", "Cn"];

/// Every option the discipline declares, with its Philote type.
///
/// philote-mdo's option types are bool/int/float/str/dict; the per-surface
/// lists, `controls` and `trim` are declared `str` even when written as JSON
/// arrays or objects, since those forms are decoded from the same field.
const OPTIONS: [(&str, &str); 30] = [
    ("num_surfaces", "int"),
    ("analysis_outputs", "str"),
    ("analysis_gradients", "dict"),
    ("analysis_mode", "str"),
    ("consistent_forces", "bool"),
    ("mirror_reuse", "bool"),
    ("symmetric_factorization", "bool"),
    ("outputs", "str"),
    ("fixed_inputs", "str"),
    ("declared_partials", "dict"),
    ("panel_outputs", "bool"),
    ("strip_loads", "bool"),
    ("profile_drag", "dict"),
    ("stability_outputs", "bool"),
    ("dynamic_modes", "bool"),
    ("y_symmetry", "str"),
    ("y_symmetry_plane", "float"),
    ("z_symmetry", "str"),
    ("z_symmetry_plane", "float"),
    ("controls", "str"),
    ("control_geometry_inputs", "bool"),
    ("trim", "str"),
    ("surface_names", "str"),
    ("surface_nx", "str"),
    ("surface_ny", "str"),
    ("surface_has_wake", "str"),
    ("surface_y_duplicated", "str"),
    ("surface_y_duplicate_plane", "str"),
    ("surface_component_index", "str"),
    ("surface_affected_by_freestream", "str"),
];

/// The scalar inputs every configuration has, before trim takes any of them
/// over as a solved output.
const SCALAR_INPUTS: [&str; 13] = [
    "reference_area",
    "reference_chord",
    "reference_span",
    "moment_ref_x",
    "moment_ref_y",
    "moment_ref_z",
    "dynamic_pressure",
    "alpha",
    "beta",
    "mach",
    "roll_rate",
    "pitch_rate",
    "yaw_rate",
];

/// Options that change neither the registry nor the trim configuration, so
/// they may still be set after setup when trim is configured.
const RUNTIME_OPTIONS: [&str; 3] = [
    "consistent_forces",
    "mirror_reuse",
    "symmetric_factorization",
];

/// The opt-in solver accelerations, applied to every solver and [`Analysis`]
/// the discipline builds.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
struct SolverSettings {
    mirror_reuse: bool,
    symmetric_factorization: bool,
}

impl SolverSettings {
    /// These settings with any present in `options` replacing them. Absent
    /// options keep their current value, as `outputs` and `fixed_inputs` do.
    fn updated(self, options: &HashMap<String, serde_json::Value>) -> Result<Self> {
        let mut settings = self;
        if let Some(value) = options.get("mirror_reuse") {
            settings.mirror_reuse = option_flag(value, "mirror_reuse")?;
        }
        if let Some(value) = options.get("symmetric_factorization") {
            settings.symmetric_factorization = option_flag(value, "symmetric_factorization")?;
        }
        Ok(settings)
    }

    /// An empty solver carrying these settings.
    fn solver(self) -> VortexLatticeSolver {
        let mut solver = VortexLatticeSolver::new();
        solver.set_mirror_reuse(self.mirror_reuse);
        solver.set_symmetric_factorization(self.symmetric_factorization);
        solver
    }

    /// A selective analysis of `mesh` carrying these settings.
    fn analysis(self, mesh: &MeshInput) -> Analysis {
        let mut analysis = Analysis::from_mesh(mesh);
        analysis.set_mirror_reuse(self.mirror_reuse);
        analysis.set_symmetric_factorization(self.symmetric_factorization);
        analysis
    }
}

/// The selective `analysis_*` request, by the names the client used.
#[derive(Clone, Debug, PartialEq)]
struct Selection {
    mode: SolverMode,
    outputs: Vec<String>,
    gradients: Vec<(String, String)>,
}

impl Default for Selection {
    fn default() -> Self {
        Self {
            mode: SolverMode::Full,
            outputs: OUTPUTS.iter().map(|s| (*s).into()).collect(),
            gradients: Vec::new(),
        }
    }
}

/// One declared control's own definition as an input: its gain or its hinge
/// line.
#[derive(Clone, Debug)]
struct ControlGeometryInput {
    name: String,
    surface: usize,
    control: usize,
    hinge: bool,
}

/// Explicit discipline mapping a node mesh and flight condition to loads.
///
/// Options are incremental: one omitted from a request keeps the value it
/// had, so a later request can change a single setting. A request is applied
/// whole or not at all, and an unknown option name is rejected. Changing the
/// number of surfaces (`num_surfaces`, or a `surface_names` list of another
/// length) starts the surface configuration over: per-surface options return
/// to their defaults and declared controls are dropped. `controls`, when
/// given, replaces every declared control.
///
/// `outputs` selects output names (comma-separated, default the six
/// coefficients): the coefficients `CL,CD,CY,Cl,Cm,Cn`, the dimensional
/// resultants `Fx,Fy,Fz,Mx,My,Mz`, the induced and far-field quantities
/// `CDi_near,CDv,CL_far,CY_far,CDi,e`, and per declared control the hinge
/// moment as a coefficient `Ch_<control>` (of `q S c`) or a moment
/// `hinge_moment_<control>` (N m): the generalized force conjugate to the
/// control's command, summed over every surface that carries the name. Every
/// one is a scalar with analytical partials with respect to every input,
/// control commands included, and each combines with trim, `fixed_inputs` and
/// `panel_outputs`.
/// `fixed_inputs` names inputs held constant by the caller's differentiation
/// problem (default none). Their partials are not declared or returned; remove
/// a name before using that input as a design variable. Forward evaluations
/// still honor every supplied value, including fixed inputs.
/// `declared_partials` goes further and maps output names to the only inputs
/// whose partials are declared and returned, as `analysis_gradients` does on
/// the selective path; an input no pair names is treated as fixed, and an
/// empty map restores every pair. With trim the pairs kept are still totals
/// through the trimmed state.
///
/// One solved state is cached using exact equality of all input arrays. Option
/// changes clear the cache. Function and derivative requests share that state;
/// no approximate matching or numerical differentiation is used.
///
/// `controls` declares control surfaces; each distinct name becomes a scalar
/// `control_<name>` input in radians, on this ordinary path and on the
/// selective `analysis_*` path alike. Mesh-node partials are exact with the
/// controls deflected, and include the hinge axes that move with the nodes.
/// `control_geometry_inputs` (boolean, default `false`, set before setup)
/// additionally makes each declared control's own definition an input:
/// `<surface>_<control>_hinge`, its hinge line as `ny + 1` chordwise node
/// positions, and `<surface>_<control>_gain`. Both have analytical partials
/// on every path; where a hinge sits exactly on a node row the hinge
/// derivative is one-sided, for the hinge moving aft on a trailing-edge
/// control and forward on a leading-edge one.
///
/// `trim` optionally configures an internal square root solve. Selected operating
/// variables (`alpha`, `beta`, the normalized `roll_rate`, `pitch_rate` and
/// `yaw_rate`, and control commands) become outputs; every output's partials
/// include their converged trim response. Configure trim before setup.
/// `Fx,Fy,Fz` are dimensional mesh-axis forces; `Mx,My,Mz` are right-hand
/// mesh-axis moments.
///
/// `mirror_reuse` and `symmetric_factorization` (booleans, both default
/// `false`) switch on [`VortexLatticeSolver::set_mirror_reuse`] and
/// [`VortexLatticeSolver::set_symmetric_factorization`] for every solve the
/// discipline makes: the ordinary solved state, the internal trim iteration,
/// and the selective `analysis_*` [`Analysis`]. Mirror reuse leaves results
/// bit-identical; the symmetric factorization agrees with the full LU to
/// rounding where it applies and is bit-identical where it falls back. They
/// combine with every other option and, unlike the trim and registry options,
/// may still be changed after setup when trim is configured. Changing either
/// clears the cached state; [`Self::symmetric_factorization_applies`] reports
/// whether the last solve used the half-size factorization.
///
/// `panel_outputs` (boolean, default `false`) adds four array outputs per
/// surface, for plotting and post-processing rather than optimization:
/// `<surface>_circulation`, the solver's panel circulation in the node order
/// (`nx * ny` values, panel `(i, j)` at `i * ny + j`);
/// `<surface>_induced_velocity`, the induced velocity at each panel's bound
/// vortex per unit freestream speed (three values per panel in the same
/// order); `<surface>_span_loading`, the strip normal loading `c c_n` in
/// metres (`ny` values, one per strip); and `<surface>_coefficients`, the
/// surface's own `CL, CD, CY, Cl, Cm, Cn`. A `y_duplicated` surface reports
/// the panel arrays of the half its nodes describe and the coefficients of
/// both halves together. They declare no partials, and like the registry
/// options they must be set before setup. They are available on the selective
/// `analysis_*` path too, half-wing mode included.
///
/// `strip_loads` (boolean, default `false`, set before setup) adds the
/// distributed loads a structural discipline consumes, with analytical
/// partials: `<surface>_strip_force` (N) and `<surface>_strip_moment` (N m),
/// three components per spanwise strip in mesh axes, the moment taken about
/// the quarter-chord point of the strip's mean chord line. A `y_duplicated`
/// surface also reports its mirrored half as `<surface>_mirror_strip_force`
/// and `<surface>_mirror_strip_moment`. Their partials cover every input,
/// through trim as well, from one batched adjoint solve.
///
/// `profile_drag` (an object, set before setup; needs `strip_loads` and the
/// crate's `bora` feature) attaches a lift-matched two-dimensional profile
/// drag from Bora to every strip. The strip arrays then include it, `CDp`
/// reports its total as a drag coefficient, and the inputs `airspeed` (m/s)
/// and `kinematic_viscosity` (m²/s) are added, all with analytical partials.
/// Its fields are `model_size` (Bora's network, default `"xlarge"`),
/// `lift_mapping` (`"matched"` or `"linear"`), `minimum_confidence`, `airfoil`
/// (the section of every surface: any of `upper_weights` and `lower_weights`
/// with eight Kulfan weights each, `leading_edge_weight`, `te_thickness`,
/// `n_crit`, `xtr_upper` and `xtr_lower`) and `airfoils`, the same per surface
/// name. The correction is one-way: the circulation, the other outputs and an
/// internal trim do not see it, and it is defined at zero angular rates only.
///
/// `y_symmetry` and `z_symmetry` (`"none"`, `"symmetric"` or
/// `"antisymmetric"`, set before setup) add image planes at
/// `y_symmetry_plane` and `z_symmetry_plane`: a same-sign image is a solid
/// wall, which in `y` stands in for a mirrored half and in `z` is the ground;
/// an opposite-sign image is a free surface. The loads are those of the
/// modelled lattice only. The geometry adjoints do not represent an image, so
/// every node array (and control-geometry input) must then be listed in
/// `fixed_inputs`; the remaining partials are exact, through trim as well.
/// `CDi`, `e`, `strip_loads` and the `analysis_*` options are not available
/// with an image plane.
///
/// `stability_outputs` (boolean, default `false`, set before setup) adds the
/// library's stability derivatives at the evaluated condition, each as the six
/// values `d(CL, CD, CY, Cl, Cm, Cn)`: `stability_alpha` and `stability_beta`
/// per radian, `stability_roll_rate`, `stability_pitch_rate` and
/// `stability_yaw_rate` per unit normalized rate, and
/// `stability_control_<name>` per radian of each control, with
/// `neutral_point_x` (m) and `static_margin`. `dynamic_modes` (likewise) adds
/// the eigenvalues of the longitudinal and lateral small-disturbance systems
/// as `longitudinal_eigenvalues_real`/`_imag` and
/// `lateral_eigenvalues_real`/`_imag` (four each, 1/s, most damped first,
/// conjugates adjacent), from the added inputs `mass`, `inertia_xx`,
/// `inertia_yy`, `inertia_zz`, `air_density`, `gravity` and `pitch_attitude`;
/// the moment reference point is taken as the centre of gravity and the speed
/// follows from the dynamic pressure and density. Both follow the trimmed
/// state and declare no partials: for exact first derivatives of the
/// coefficients use the discipline's own partials.
///
/// `analysis_outputs`, `analysis_gradients` and `analysis_mode` select the
/// lean path instead: only the named outputs are computed and only the named
/// output/input pairs are declared and differentiated, optionally on the
/// half-wing system. `analysis_outputs` takes the coefficients, the induced
/// and far-field quantities and `Ch_<control>`; `analysis_gradients` accepts
/// every input name, node arrays, `control_<name>` commands and
/// control-geometry inputs included. These options choose their own outputs
/// and partials, so they cannot be combined with `outputs`, `fixed_inputs`,
/// `declared_partials`, `strip_loads`, `stability_outputs`, `dynamic_modes`
/// or image planes.
///
/// They do combine with `trim`. The trim then iterates on the selective
/// analysis in the selected mode, so `analysis_mode: "half_wing"` trims a
/// symmetric aircraft on one semispan. The solved states are outputs beside
/// the selected ones, `analysis_gradients` may name a solved state as an
/// output and a balance target or external load as an input, and every
/// declared partial is a total through the trim. A half-wing trim solves
/// only for `alpha`, `pitch_rate` and symmetric controls and balances only
/// `CL`, `CD`, `Cm`, `Fx`, `Fz` and `My`; setup refuses anything else.
#[derive(Debug)]
pub struct VlmDiscipline {
    registry: VariableRegistry,
    surfaces: Vec<SurfaceOption>,
    settings: SolverSettings,
    /// The `analysis_*` selection as named by the client. It is resolved
    /// against the surfaces and controls at setup, so the options may arrive
    /// in any order.
    analysis: Option<Selection>,
    /// The selection resolved at setup.
    analysis_request: Option<AnalysisRequest>,
    analysis_cache: Mutex<Option<(MeshInput, Analysis)>>,
    /// What `trim` with the `analysis_*` options reports, resolved at setup.
    trimmed: Option<trimmed::Plan>,
    trimmed_cache: Mutex<Option<trimmed::State>>,
    outputs: Vec<String>,
    fixed_inputs: Vec<String>,
    /// The only partial pairs to declare, output then input; `None` for every
    /// pair of an output with an active input.
    declared_partials: Option<Vec<(String, String)>>,
    panel_outputs: bool,
    control_geometry_inputs: bool,
    strip_loads: bool,
    /// Bora profile drag on the strips; never set without the `bora` feature.
    profile: Option<profile::Settings>,
    stability_outputs: bool,
    dynamic_modes: bool,
    symmetry: SymmetryConfig,
    trim: Option<MeshTrimProblem>,
    setup_complete: bool,
    cache: Mutex<Option<SolvedState>>,
}

impl Default for VlmDiscipline {
    fn default() -> Self {
        Self {
            registry: VariableRegistry::new(false),
            surfaces: vec![SurfaceOption::default()],
            settings: SolverSettings::default(),
            analysis: None,
            analysis_request: None,
            analysis_cache: Mutex::new(None),
            trimmed: None,
            trimmed_cache: Mutex::new(None),
            outputs: OUTPUTS.iter().map(|s| (*s).into()).collect(),
            fixed_inputs: Vec::new(),
            declared_partials: None,
            panel_outputs: false,
            control_geometry_inputs: false,
            strip_loads: false,
            profile: None,
            stability_outputs: false,
            dynamic_modes: false,
            symmetry: SymmetryConfig::default(),
            trim: None,
            setup_complete: false,
            cache: Mutex::new(None),
        }
    }
}

impl VlmDiscipline {
    /// A discipline configured for the given surfaces.
    #[must_use]
    pub fn new(surfaces: Vec<SurfaceOption>) -> Self {
        Self {
            registry: VariableRegistry::new(false),
            surfaces,
            settings: SolverSettings::default(),
            analysis: None,
            analysis_request: None,
            analysis_cache: Mutex::new(None),
            trimmed: None,
            trimmed_cache: Mutex::new(None),
            outputs: OUTPUTS.iter().map(|s| (*s).into()).collect(),
            fixed_inputs: Vec::new(),
            declared_partials: None,
            panel_outputs: false,
            control_geometry_inputs: false,
            strip_loads: false,
            profile: None,
            stability_outputs: false,
            dynamic_modes: false,
            symmetry: SymmetryConfig::default(),
            trim: None,
            setup_complete: false,
            cache: Mutex::new(None),
        }
    }

    fn solved(&self, inputs: &ArrayMap) -> Result<MutexGuard<'_, Option<SolvedState>>> {
        let mut cache = self
            .cache
            .lock()
            .map_err(|_| rejected("cache", "poisoned solution cache"))?;
        if cache.as_ref().is_none_or(|state| state.inputs != *inputs) {
            *cache = None;
            if self.trim.is_some() {
                self.require_finite_trim_inputs(inputs)?;
            }
            let mesh = self.build_mesh(inputs)?;
            let condition = self.build_condition(inputs)?;
            let mut solver = self.new_solver();
            let trim = if let Some(problem) = &self.trim {
                Some(
                    MeshTrimSolver
                        .solve_with_solver(
                            self.new_solver(),
                            &mesh,
                            &condition,
                            problem,
                            &super::trim::targets(inputs, problem)?,
                            &super::trim::external(inputs, problem)?,
                        )
                        .map_err(|e| rejected("trim", e.to_string()))?,
                )
            } else {
                solver
                    .set_mesh(&mesh)
                    .map_err(|e| rejected("set_mesh", e.to_string()))?;
                solver
                    .solve(&condition)
                    .map_err(|e| rejected("solve", e.to_string()))?;
                None
            };
            let condition = trim.as_ref().map_or(condition, |t| t.condition.clone());
            *cache = Some(SolvedState {
                inputs: inputs.clone(),
                mesh,
                condition,
                solver,
                trim,
                partials: None,
            });
        }
        Ok(cache)
    }

    /// Refuse a nonfinite scalar input before a trim iterates on it.
    fn require_finite_trim_inputs(&self, inputs: &ArrayMap) -> Result<()> {
        let hinges = self.control_geometry();
        for name in self.physical_inputs() {
            if self.surfaces.iter().any(|s| s.name == name)
                || hinges.iter().any(|input| input.hinge && input.name == name)
            {
                // Array inputs: the mesh validates their values.
                continue;
            }
            let value = sized_input(inputs, &name, 1)?[0];
            if !value.is_finite() {
                return Err(rejected("trim_input", format!("{name} must be finite")));
            }
        }
        Ok(())
    }

    /// An empty solver carrying the acceleration settings and image planes.
    fn new_solver(&self) -> VortexLatticeSolver {
        let mut solver = self.settings.solver();
        solver.set_symmetry(self.symmetry);
        solver
    }

    /// The inputs `profile_drag` adds; empty when the option is off.
    fn profile_inputs(&self) -> &'static [(&'static str, &'static str)] {
        if self.profile.is_some() {
            &profile::PROFILE_INPUTS
        } else {
            &[]
        }
    }

    /// Whether an image plane is configured.
    fn has_image_plane(&self) -> bool {
        self.symmetry.y_symmetry != SymmetryType::None
            || self.symmetry.z_symmetry != SymmetryType::None
    }

    /// Whether partials with respect to `input` are computed: it is not
    /// listed in `fixed_inputs`, and `declared_partials`, when given, names it.
    fn active(&self, input: &str) -> bool {
        !self.fixed_inputs.iter().any(|name| name == input)
            && self
                .declared_partials
                .as_ref()
                .is_none_or(|pairs| pairs.iter().any(|(_, named)| named == input))
    }

    /// Whether the partial of `output` with respect to `input` is declared.
    fn declares(&self, output: &str, input: &str) -> bool {
        self.declared_partials
            .as_ref()
            .is_none_or(|pairs| pairs.iter().any(|(o, i)| o == output && i == input))
    }

    fn owned(&self, name: &str) -> bool {
        self.trim.as_ref().is_some_and(|p| p.owns(name))
    }

    fn output_names(&self) -> Vec<String> {
        let mut names = self.outputs.clone();
        if let Some(problem) = &self.trim {
            names.extend(problem.variables.iter().map(|v| v.name.clone()));
            if let Some(mixer) = &problem.mixer {
                names.extend(mixer.surfaces.iter().map(|s| format!("control_{s}")));
            }
        }
        names.sort();
        names.dedup();
        names
    }

    fn physical_inputs(&self) -> Vec<String> {
        let mut names: Vec<_> = self.surfaces.iter().map(|s| s.name.clone()).collect();
        names.extend(SCALAR_INPUTS.map(String::from));
        names.extend(
            self.control_names()
                .into_iter()
                .map(|n| format!("control_{n}")),
        );
        names.retain(|n| !self.owned(n));
        names.extend(self.control_geometry().into_iter().map(|input| input.name));
        if let Some(problem) = &self.trim {
            names.extend(problem.balances.iter().map(|b| b.target_input.clone()));
            if problem.balances.iter().any(|b| b.quantity as usize >= 6) {
                names.extend(
                    AeroQuantity::ALL[6..]
                        .iter()
                        .map(|q| format!("external_{}", q.name())),
                );
            }
        }
        names
    }

    /// Diagnostics from the cached successful trim, if trim is enabled and solved.
    pub fn trim_diagnostics(&self) -> Result<Option<crate::trim::TrimDiagnostics>> {
        if self.trimmed.is_some() {
            let cache = self
                .trimmed_cache
                .lock()
                .map_err(|_| rejected("cache", "poisoned solution cache"))?;
            return Ok(cache
                .as_ref()
                .map(|state| state.solution.diagnostics.clone()));
        }
        let cache = self
            .cache
            .lock()
            .map_err(|_| rejected("cache", "poisoned solution cache"))?;
        Ok(cache
            .as_ref()
            .and_then(|s| s.trim.as_ref())
            .map(|t| t.diagnostics.clone()))
    }

    /// Whether the cached solve factorized its system in the half-size block
    /// form of the `symmetric_factorization` option.
    ///
    /// `None` when nothing is cached: before the first evaluation, after an
    /// option change, or after a failed solve. `Some(false)` when the option is
    /// off or the system fell back to the full LU (an antisymmetric control
    /// deflection, a surface that is not y-duplicated, half-wing analysis
    /// mode). With trim, this describes the converged trim solve; with the
    /// `analysis_*` options, the cached selective analysis's last solve.
    pub fn symmetric_factorization_applies(&self) -> Result<Option<bool>> {
        if self.trimmed.is_some() {
            let cache = self
                .trimmed_cache
                .lock()
                .map_err(|_| rejected("cache", "poisoned solution cache"))?;
            return Ok(cache
                .as_ref()
                .map(|state| state.solution.analysis.symmetric_factorization_applies()));
        }
        if self.analysis.is_some() {
            let cache = self
                .analysis_cache
                .lock()
                .map_err(|_| invalid("analysis cache is poisoned"))?;
            return Ok(cache
                .as_ref()
                .map(|(_, analysis)| analysis.symmetric_factorization_applies()));
        }
        let cache = self
            .cache
            .lock()
            .map_err(|_| rejected("cache", "poisoned solution cache"))?;
        Ok(cache
            .as_ref()
            .map(|state| state.solver().symmetric_factorization_applies()))
    }

    /// The configured surfaces.
    #[must_use]
    pub fn surfaces(&self) -> &[SurfaceOption] {
        &self.surfaces
    }

    fn control_names(&self) -> Vec<String> {
        self.surfaces
            .iter()
            .flat_map(|s| s.controls.iter().map(|c| c.name.clone()))
            .collect::<std::collections::BTreeSet<_>>()
            .into_iter()
            .collect()
    }

    /// The `control_geometry_inputs` inputs: a hinge line and a gain for
    /// every declared control, named `<surface>_<control>_hinge` and
    /// `<surface>_<control>_gain`. Empty when the option is off.
    fn control_geometry(&self) -> Vec<ControlGeometryInput> {
        if !self.control_geometry_inputs {
            return Vec::new();
        }
        let mut inputs = Vec::new();
        for (surface, option) in self.surfaces.iter().enumerate() {
            for (control, definition) in option.controls.iter().enumerate() {
                for (suffix, hinge) in [("hinge", true), ("gain", false)] {
                    inputs.push(ControlGeometryInput {
                        name: format!("{}_{}_{suffix}", option.name, definition.name),
                        surface,
                        control,
                        hinge,
                    });
                }
            }
        }
        inputs
    }

    /// The selective output a public name selects: one of the twelve
    /// coefficients, or `Ch_<control>`.
    fn selective_output(&self, name: &str) -> Result<Output> {
        if let Some(control) = name.strip_prefix("Ch_") {
            return self
                .control_names()
                .iter()
                .position(|known| known == control)
                .map(Output::HingeMoment)
                .ok_or_else(|| invalid(format!("output '{name}' names an unknown control")));
        }
        analysis_output(name)
    }

    /// The public name of a selective output.
    fn selective_output_name(&self, output: Output) -> String {
        match output {
            Output::HingeMoment(control) => format!("Ch_{}", self.control_names()[control]),
            other => output_name(other).to_owned(),
        }
    }

    /// The selected induced, far-field and hinge-moment coefficients, by
    /// their public names.
    fn extras(&self) -> Vec<(String, Output)> {
        self.outputs
            .iter()
            .filter(|name| AeroQuantity::from_name(name).is_none())
            .filter_map(|name| {
                self.selective_output(name)
                    .ok()
                    .map(|output| (name.clone(), output))
            })
            .collect()
    }

    /// The selected dimensional hinge moments: the output name and the
    /// coefficient it redimensionalizes.
    fn hinge_loads(&self) -> Vec<(String, Output)> {
        self.outputs
            .iter()
            .filter_map(|name| {
                let control = name.strip_prefix("hinge_moment_")?;
                let output = self.selective_output(&format!("Ch_{control}")).ok()?;
                Some((name.clone(), output))
            })
            .collect()
    }

    /// Every selective output the ordinary path evaluates: the selected
    /// coefficients, and the hinge coefficient behind each dimensional hinge
    /// moment whether or not it was selected itself.
    fn selective_outputs(&self) -> Vec<(String, Output)> {
        let mut outputs = self.extras();
        for (_, output) in self.hinge_loads() {
            if !outputs.iter().any(|(_, known)| *known == output) {
                outputs.push((self.selective_output_name(output), output));
            }
        }
        outputs
    }

    /// The selected coefficients and dimensional resultants.
    fn quantities(&self) -> Vec<AeroQuantity> {
        self.outputs
            .iter()
            .filter_map(|name| AeroQuantity::from_name(name))
            .collect()
    }

    /// Units of one ordinary-path output: a load, a dimensionless coefficient
    /// or solved normalized rate, or a solved angle or control command.
    fn output_units(&self, name: &str) -> &'static str {
        if let Some(quantity) = AeroQuantity::from_name(name) {
            quantity.units()
        } else if name.starts_with("hinge_moment_") {
            "N*m"
        } else if extra_output(name).is_some()
            || name.starts_with("Ch_")
            || matches!(name, "roll_rate" | "pitch_rate" | "yaw_rate")
        {
            ""
        } else {
            "rad"
        }
    }

    /// The `panel_outputs` array names with their lengths and units, empty
    /// when the option is off.
    fn panel_fields(&self) -> Vec<(String, usize, &'static str)> {
        if !self.panel_outputs {
            return Vec::new();
        }
        self.surfaces
            .iter()
            .flat_map(|surface| {
                let panels = surface.nx * surface.ny;
                [
                    (format!("{}_circulation", surface.name), panels, "m"),
                    (format!("{}_span_loading", surface.name), surface.ny, "m"),
                    (format!("{}_induced_velocity", surface.name), 3 * panels, ""),
                    (format!("{}_coefficients", surface.name), 6, ""),
                ]
            })
            .collect()
    }

    /// Add the `panel_outputs` arrays to `outputs`.
    ///
    /// `circulation`, `induced` and `loads` cover the full lattice, mirrored
    /// halves included, as the solver and the selective analysis both lay it
    /// out: surface by surface, each followed by its mirror when duplicated,
    /// panel `(i, j)` at `j * nx + i`. The panel arrays are reordered to the
    /// node order the caller supplied and report the half the nodes describe;
    /// the coefficients are the whole surface's, mirror included.
    fn insert_panel_fields(
        &self,
        circulation: &VecX,
        induced: &MatX,
        loads: &[SurfaceLoads],
        outputs: &mut ArrayMap,
    ) {
        let (mut first, mut slot) = (0, 0);
        for surface in &self.surfaces {
            let panels = surface.nx * surface.ny;
            let mut values = vec![0.0; panels];
            let mut velocity = vec![0.0; 3 * panels];
            for j in 0..surface.ny {
                for i in 0..surface.nx {
                    let (panel, source) = (i * surface.ny + j, first + j * surface.nx + i);
                    values[panel] = circulation[source];
                    for axis in 0..3 {
                        velocity[3 * panel + axis] = induced[(source, axis)];
                    }
                }
            }
            outputs.insert(format!("{}_circulation", surface.name), flat(values));
            outputs.insert(format!("{}_induced_velocity", surface.name), flat(velocity));
            let loading = loads[slot]
                .strip_loads
                .iter()
                .map(|strip| strip.normal_span_loading)
                .collect();
            outputs.insert(format!("{}_span_loading", surface.name), flat(loading));
            let halves = 1 + usize::from(surface.y_duplicated);
            let mut total = [0.0; 6];
            for half in &loads[slot..slot + halves] {
                let c = &half.coefficients;
                for (sum, value) in total
                    .iter_mut()
                    .zip([c.lift, c.drag, c.side, c.roll, c.pitch, c.yaw])
                {
                    *sum += value;
                }
            }
            outputs.insert(
                format!("{}_coefficients", surface.name),
                flat(total.to_vec()),
            );
            first += halves * panels;
            slot += halves;
        }
    }

    /// Assemble a [`MeshInput`] from the incoming node arrays.
    fn build_mesh(&self, inputs: &ArrayMap) -> Result<MeshInput> {
        let mut mesh = MeshInput::default();
        for surface in &self.surfaces {
            let nodes = sized_input(inputs, &surface.name, surface.node_values())?;
            let mut generated = SurfaceMesh::new(&surface.name, surface.nx, surface.ny);
            generated.controls = surface.controls.clone();
            if self.control_geometry_inputs {
                for control in &mut generated.controls {
                    let stem = format!("{}_{}", surface.name, control.name);
                    control.hinge = sized_input(inputs, &format!("{stem}_hinge"), surface.ny + 1)?;
                    control.gain = scalar_input(inputs, &format!("{stem}_gain"))?;
                }
            }
            generated.component_index = surface.component_index;
            generated.affected_by_freestream = surface.affected_by_freestream;
            generated.has_wake = surface.has_wake;
            generated.y_duplicated = surface.y_duplicated;
            generated.y_duplicate_plane = surface.y_duplicate_plane;
            for (index, chunk) in nodes.chunks_exact(3).enumerate() {
                generated.nodes[index] = Vec3::new(chunk[0], chunk[1], chunk[2]);
            }
            mesh.surfaces.push(generated);
        }
        mesh.reference.area = scalar_input(inputs, "reference_area")?;
        mesh.reference.chord = scalar_input(inputs, "reference_chord")?;
        mesh.reference.span = scalar_input(inputs, "reference_span")?;
        mesh.reference.moment_reference_point = Vec3::new(
            scalar_input(inputs, "moment_ref_x")?,
            scalar_input(inputs, "moment_ref_y")?,
            scalar_input(inputs, "moment_ref_z")?,
        );
        Ok(mesh)
    }

    /// Assemble a [`FlightCondition`] from the incoming scalars.
    fn build_condition(&self, inputs: &ArrayMap) -> Result<FlightCondition> {
        let value = |name: &str| -> Result<f64> {
            if self.owned(name) {
                Ok(0.0)
            } else {
                scalar_input(inputs, name)
            }
        };
        Ok(FlightCondition {
            alpha: value("alpha")?,
            beta: value("beta")?,
            mach: scalar_input(inputs, "mach")?,
            dynamic_pressure: scalar_input(inputs, "dynamic_pressure")?,
            roll_rate: value("roll_rate")?,
            pitch_rate: value("pitch_rate")?,
            yaw_rate: value("yaw_rate")?,
            control_deflections: self
                .control_names()
                .into_iter()
                .map(|name| {
                    let command = value(&format!("control_{name}"))?;
                    Ok((name, command))
                })
                .collect::<Result<_>>()?,
        })
    }
}

/// Whether `name` is an output the ordinary path can report. A hinge moment
/// names a control, which is checked against the declared ones at setup.
fn known_output(name: &str) -> bool {
    AeroQuantity::from_name(name).is_some()
        || extra_output(name).is_some()
        || ["Ch_", "hinge_moment_"].iter().any(|prefix| {
            name.strip_prefix(prefix)
                .is_some_and(|rest| !rest.is_empty())
        })
}

/// The induced and far-field outputs the ordinary path evaluates through the
/// selective analysis, on its own solved state. The six coefficients are not
/// among them: the ordinary path has always reported those itself.
fn extra_output(name: &str) -> Option<Output> {
    analysis_output(name).ok().filter(|output| {
        !matches!(
            output,
            Output::Lift | Output::Drag | Output::Side | Output::Roll | Output::Pitch | Output::Yaw
        )
    })
}

/// The image planes after applying the symmetry options present in `options`.
fn updated_symmetry(
    current: SymmetryConfig,
    options: &HashMap<String, serde_json::Value>,
) -> Result<SymmetryConfig> {
    let kind = |name: &str, current: SymmetryType| -> Result<SymmetryType> {
        let Some(value) = options.get(name) else {
            return Ok(current);
        };
        match value.as_str().map(|text| text.trim().to_ascii_lowercase()) {
            Some(text) if text == "none" => Ok(SymmetryType::None),
            Some(text) if text == "symmetric" => Ok(SymmetryType::Symmetric),
            Some(text) if text == "antisymmetric" => Ok(SymmetryType::Antisymmetric),
            _ => Err(invalid(format!(
                "option `{name}` must be 'none', 'symmetric' or 'antisymmetric', got {value}"
            ))),
        }
    };
    let plane = |name: &str, current: f64| -> Result<f64> {
        let Some(value) = options.get(name) else {
            return Ok(current);
        };
        let parsed = match value {
            serde_json::Value::Number(number) => number.as_f64(),
            serde_json::Value::String(text) => text.trim().parse::<f64>().ok(),
            _ => None,
        };
        parsed.filter(|plane| plane.is_finite()).ok_or_else(|| {
            invalid(format!(
                "option `{name}` must be a finite number, got {value}"
            ))
        })
    };
    Ok(SymmetryConfig {
        y_symmetry: kind("y_symmetry", current.y_symmetry)?,
        y_symmetry_plane: plane("y_symmetry_plane", current.y_symmetry_plane)?,
        z_symmetry: kind("z_symmetry", current.z_symmetry)?,
        z_symmetry_plane: plane("z_symmetry_plane", current.z_symmetry_plane)?,
    })
}

/// Read one per-surface option list. A list shorter than the surface count
/// leaves the remaining surfaces as they are; a longer one is rejected.
fn surface_list<T>(
    options: &HashMap<String, serde_json::Value>,
    key: &str,
    count: usize,
    parse: impl Fn(&str) -> Option<T>,
) -> Result<Vec<T>> {
    let Some(value) = options.get(key) else {
        return Ok(Vec::new());
    };
    let tokens = option_tokens(value, key)?;
    if tokens.len() > count {
        return Err(invalid(format!(
            "option `{key}` has {} entries for {count} surfaces",
            tokens.len()
        )));
    }
    tokens
        .iter()
        .map(|token| {
            parse(token).ok_or_else(|| invalid(format!("option `{key}` has a bad value `{token}`")))
        })
        .collect()
}

/// The surface configuration after applying the surface options present in
/// `options` to `current`. Absent options keep their value.
fn updated_surfaces(
    current: &[SurfaceOption],
    options: &HashMap<String, serde_json::Value>,
) -> Result<Vec<SurfaceOption>> {
    let names = options
        .get("surface_names")
        .map(|value| option_tokens(value, "surface_names"))
        .transpose()?;
    let requested = options
        .get("num_surfaces")
        .map(|value| option_usize(value, "num_surfaces"))
        .transpose()?;
    // Names are the node input variable names, so a count that disagrees with
    // them would produce a discipline whose inputs the client cannot address.
    if let (Some(count), Some(names)) = (requested, &names)
        && names.len() != count
    {
        return Err(invalid(format!(
            "`surface_names` has {} entries, expected {count}",
            names.len()
        )));
    }
    let count = requested
        .or(names.as_ref().map(Vec::len))
        .unwrap_or(current.len());
    if count == 0 {
        return Err(invalid("`num_surfaces` must be at least 1"));
    }
    let mut surfaces = if count == current.len() {
        current.to_vec()
    } else {
        // Another number of surfaces is another configuration: nothing of the
        // previous one, its controls included, is known to apply to it.
        (0..count)
            .map(|index| SurfaceOption {
                name: format!("surface_{index}"),
                ..SurfaceOption::default()
            })
            .collect()
    };
    if let Some(names) = names {
        for (surface, name) in surfaces.iter_mut().zip(names) {
            surface.name = name;
        }
    }

    let positive = |token: &str| token_usize(token).filter(|value| *value > 0);
    for (surface, value) in
        surfaces
            .iter_mut()
            .zip(surface_list(options, "surface_nx", count, positive)?)
    {
        surface.nx = value;
    }
    for (surface, value) in
        surfaces
            .iter_mut()
            .zip(surface_list(options, "surface_ny", count, positive)?)
    {
        surface.ny = value;
    }
    for (surface, value) in surfaces.iter_mut().zip(surface_list(
        options,
        "surface_component_index",
        count,
        token_usize,
    )?) {
        surface.component_index = value;
    }
    for (surface, value) in surfaces.iter_mut().zip(surface_list(
        options,
        "surface_y_duplicate_plane",
        count,
        |token| token.parse::<f64>().ok().filter(|value| value.is_finite()),
    )?) {
        surface.y_duplicate_plane = value;
    }
    for (surface, value) in surfaces.iter_mut().zip(surface_list(
        options,
        "surface_has_wake",
        count,
        token_flag,
    )?) {
        surface.has_wake = value;
    }
    for (surface, value) in surfaces.iter_mut().zip(surface_list(
        options,
        "surface_y_duplicated",
        count,
        token_flag,
    )?) {
        surface.y_duplicated = value;
    }
    for (surface, value) in surfaces.iter_mut().zip(surface_list(
        options,
        "surface_affected_by_freestream",
        count,
        token_flag,
    )?) {
        surface.affected_by_freestream = value;
    }

    if let Some(value) = options.get("controls") {
        for surface in &mut surfaces {
            surface.controls.clear();
        }
        add_controls(&mut surfaces, value)?;
    }
    Ok(surfaces)
}

/// Decode the `controls` option onto the surfaces its entries name.
fn add_controls(surfaces: &mut [SurfaceOption], value: &serde_json::Value) -> Result<()> {
    let decoded = if let Some(text) = value.as_str() {
        serde_json::from_str(text).map_err(|e| invalid(format!("invalid controls JSON: {e}")))?
    } else {
        value.clone()
    };
    let definitions = decoded
        .as_array()
        .ok_or_else(|| invalid("controls must be a JSON array"))?;
    for definition in definitions {
        let object = definition
            .as_object()
            .ok_or_else(|| invalid("control must be an object"))?;
        for key in object.keys() {
            if ![
                "surface",
                "name",
                "span_start",
                "span_end",
                "hinge",
                "gain",
                "duplicate_sign",
                "leading_edge",
            ]
            .contains(&key.as_str())
            {
                return Err(invalid(format!("unknown control field '{key}'")));
            }
        }
        let text = |key| {
            object
                .get(key)
                .and_then(|v| v.as_str())
                .ok_or_else(|| invalid(format!("control requires string '{key}'")))
        };
        let surface_name = text("surface")?;
        let surface = surfaces
            .iter_mut()
            .find(|s| s.name == surface_name)
            .ok_or_else(|| invalid(format!("unknown control surface '{surface_name}'")))?;
        let index = |key: &str| -> Result<usize> {
            let value = object
                .get(key)
                .and_then(|v| v.as_u64())
                .ok_or_else(|| invalid(format!("control requires integer '{key}'")))?;
            usize::try_from(value).map_err(|_| invalid("control index is too large"))
        };
        let hinge = object
            .get("hinge")
            .ok_or_else(|| invalid("control requires hinge"))?;
        let hinge = if let Some(value) = hinge.as_f64() {
            vec![value; surface.ny + 1]
        } else {
            hinge
                .as_array()
                .ok_or_else(|| invalid("hinge must be a number or array"))?
                .iter()
                .map(|v| {
                    v.as_f64()
                        .ok_or_else(|| invalid("hinge must contain numbers"))
                })
                .collect::<Result<Vec<_>>>()?
        };
        let mut control = MeshControlSurface::trailing_edge(
            text("name")?,
            index("span_start")?..index("span_end")?,
            hinge,
        );
        for (key, target) in [
            ("gain", &mut control.gain),
            ("duplicate_sign", &mut control.duplicate_sign),
        ] {
            if let Some(value) = object.get(key) {
                *target = value
                    .as_f64()
                    .ok_or_else(|| invalid(format!("{key} must be numeric")))?;
            }
        }
        if let Some(value) = object.get("leading_edge") {
            control.leading_edge = value
                .as_bool()
                .ok_or_else(|| invalid("leading_edge must be boolean"))?;
        }
        control
            .validate_layout(surface.nx, surface.ny)
            .map_err(|e| invalid(e.to_string()))?;
        surface.controls.push(control);
    }
    Ok(())
}

impl Discipline for VlmDiscipline {
    impl_registry!(registry);

    fn name(&self) -> &str {
        "ZephyrVLM"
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
        // Forces always act at bound-vortex centers. The option stays declared
        // so clients that pass `true` keep working; `false` is refused rather
        // than silently ignored.
        if let Some(value) = options.get("consistent_forces") {
            require_consistent_forces(value)?;
        }
        let settings = self.settings.updated(options)?;
        let panel_outputs = match options.get("panel_outputs") {
            Some(value) => option_flag(value, "panel_outputs")?,
            None => self.panel_outputs,
        };
        if self.setup_complete && panel_outputs != self.panel_outputs {
            return Err(invalid(
                "panel_outputs must be set before setup; create a new discipline to change it",
            ));
        }
        // The options that add or remove variables, which a built registry
        // cannot follow.
        let mut shaping = [
            ("control_geometry_inputs", self.control_geometry_inputs),
            ("strip_loads", self.strip_loads),
            ("stability_outputs", self.stability_outputs),
            ("dynamic_modes", self.dynamic_modes),
        ];
        for (name, flag) in &mut shaping {
            if let Some(value) = options.get(*name) {
                let requested = option_flag(value, name)?;
                if self.setup_complete && requested != *flag {
                    return Err(invalid(format!(
                        "{name} must be set before setup; create a new discipline to change it"
                    )));
                }
                *flag = requested;
            }
        }
        let [
            (_, control_geometry_inputs),
            (_, strip_loads),
            (_, stability_outputs),
            (_, dynamic_modes),
        ] = shaping;
        let profile = match options.get("profile_drag") {
            Some(value) => {
                let profile = profile::parse(value)?;
                if self.setup_complete && profile.is_some() != self.profile.is_some() {
                    return Err(invalid(
                        "profile_drag must be enabled or disabled before setup; create a new \
                         discipline to change it",
                    ));
                }
                Some(profile)
            }
            None => None,
        };
        let symmetry = updated_symmetry(self.symmetry, options)?;
        if self.setup_complete
            && (symmetry.y_symmetry != self.symmetry.y_symmetry
                || symmetry.z_symmetry != self.symmetry.z_symmetry)
        {
            return Err(invalid(
                "y_symmetry and z_symmetry must be set before setup; create a new discipline to \
                 change them",
            ));
        }
        if self.setup_complete && self.trim.is_some() {
            if options
                .keys()
                .any(|name| !RUNTIME_OPTIONS.contains(&name.as_str()))
            {
                return Err(invalid(
                    "trim configuration and registry options must be set before setup; create a new discipline to reconfigure",
                ));
            }
            // Only the solver settings can change here. Keep the cached trim
            // unless they did, as a repeated `consistent_forces` keeps it.
            if settings != self.settings {
                self.settings = settings;
                *self
                    .cache
                    .get_mut()
                    .map_err(|_| rejected("cache", "poisoned solution cache"))? = None;
                *self
                    .trimmed_cache
                    .get_mut()
                    .map_err(|_| rejected("cache", "poisoned solution cache"))? = None;
            }
            return Ok(());
        }

        // Everything is parsed before anything is stored, so a rejected
        // request leaves the configuration as it was.
        let trim = match options.get("trim") {
            Some(_) if self.setup_complete => {
                return Err(invalid(
                    "configure trim before setup; create a new discipline to rebuild variable ownership",
                ));
            }
            Some(_) => Some(super::trim::selected(options)?),
            None => None,
        };
        let outputs = match options.get("outputs") {
            Some(value) => {
                let outputs = option_tokens(value, "outputs")?;
                if outputs.is_empty() || outputs.iter().any(|name| !known_output(name)) {
                    return Err(invalid(
                        "outputs must select coefficients, Fx,Fy,Fz,Mx,My,Mz, \
                         CDi_near,CDv,CL_far,CY_far,CDi,e, or Ch_<control> and \
                         hinge_moment_<control>",
                    ));
                }
                Some(outputs)
            }
            None => None,
        };
        let mut declared_partials = self.declared_partials.clone();
        let fixed_inputs = options
            .get("fixed_inputs")
            .map(|value| option_tokens(value, "fixed_inputs"))
            .transpose()?;
        let surfaces = updated_surfaces(&self.surfaces, options)?;
        let analysis = self.updated_analysis(options)?;

        self.settings = settings;
        self.panel_outputs = panel_outputs;
        self.control_geometry_inputs = control_geometry_inputs;
        self.strip_loads = strip_loads;
        if let Some(profile) = profile {
            self.profile = profile;
        }
        self.stability_outputs = stability_outputs;
        self.dynamic_modes = dynamic_modes;
        self.symmetry = symmetry;
        self.surfaces = surfaces;
        if let Some(trim) = trim {
            self.trim = trim;
        }
        if let Some(outputs) = outputs {
            self.outputs = outputs;
        }
        if let Some(value) = options.get("declared_partials") {
            let entries = value.as_object().ok_or_else(|| {
                invalid("declared_partials must map output names to input-name lists")
            })?;
            let mut pairs = Vec::new();
            for (output, inputs) in entries {
                for input in option_tokens(inputs, "declared_partials")? {
                    pairs.push((output.clone(), input));
                }
            }
            // An empty map restores the default: every pair.
            declared_partials = (!pairs.is_empty()).then_some(pairs);
        }
        self.declared_partials = declared_partials;
        if let Some(fixed_inputs) = fixed_inputs {
            self.fixed_inputs = fixed_inputs;
        }
        if let Some(analysis) = analysis {
            self.analysis = Some(analysis);
        }
        *self
            .cache
            .get_mut()
            .map_err(|_| rejected("cache", "poisoned solution cache"))? = None;
        *self
            .analysis_cache
            .get_mut()
            .map_err(|_| invalid("analysis cache is poisoned"))? = None;
        *self
            .trimmed_cache
            .get_mut()
            .map_err(|_| rejected("cache", "poisoned solution cache"))? = None;
        Ok(())
    }

    fn setup(&mut self) -> Result<()> {
        if self.setup_complete && !self.registry.var_meta().is_empty() {
            return Err(invalid("discipline is already set up"));
        }
        let mut layout = MeshInput::default();
        for surface in &self.surfaces {
            let mut mesh = SurfaceMesh::new(&surface.name, surface.nx, surface.ny);
            for i in 0..=surface.nx {
                for j in 0..=surface.ny {
                    mesh.set_node(i, j, Vec3::new(i as f64, j as f64, 0.0))
                        .map_err(|e| invalid(e.to_string()))?;
                }
            }
            mesh.controls = surface.controls.clone();
            for control in &mesh.controls {
                control
                    .validate_layout(surface.nx, surface.ny)
                    .map_err(|e| invalid(e.to_string()))?;
            }
            layout.surfaces.push(mesh);
        }
        if let Some(problem) = &self.trim {
            problem
                .validate(&layout)
                .map_err(|e| invalid(e.to_string()))?;
        }
        if self.analysis.is_some()
            && (!self.fixed_inputs.is_empty()
                || self.declared_partials.is_some()
                || self.outputs.iter().map(String::as_str).ne(OUTPUTS)
                || self.strip_loads
                || self.stability_outputs
                || self.dynamic_modes
                || self.has_image_plane())
        {
            return Err(invalid(
                "analysis_outputs, analysis_gradients and analysis_mode select their own outputs \
                 and partials; they cannot be combined with outputs, fixed_inputs, \
                 declared_partials, strip_loads, stability_outputs, dynamic_modes or image \
                 planes",
            ));
        }
        if let Some(profile) = &self.profile {
            if !self.strip_loads {
                return Err(invalid(
                    "profile_drag acts on the strip loads; enable strip_loads with it",
                ));
            }
            self.check_profile_surfaces(profile)?;
        }
        if self.has_image_plane() {
            // The geometry adjoints do not represent the image system, so no
            // derivative with respect to the lattice's shape exists.
            if self.strip_loads {
                return Err(invalid(
                    "strip_loads cannot be combined with y_symmetry or z_symmetry: the \
                     strip-load adjoint does not represent image planes",
                ));
            }
            if let Some(output) = self
                .outputs
                .iter()
                .find(|output| ["CDi", "e"].contains(&output.as_str()))
            {
                return Err(invalid(format!(
                    "output '{output}' cannot be combined with y_symmetry or z_symmetry: the \
                     Trefftz-plane induced drag has no image wake"
                )));
            }
            let geometry = self
                .surfaces
                .iter()
                .map(|surface| surface.name.clone())
                .chain(self.control_geometry().into_iter().map(|input| input.name));
            for name in geometry {
                if self.active(&name) {
                    return Err(invalid(format!(
                        "y_symmetry and z_symmetry have no geometry derivatives; list '{name}' \
                         in fixed_inputs"
                    )));
                }
            }
        }
        // Resolved here rather than when the option arrived, so the surfaces
        // and controls a name refers to may be configured in a later request.
        self.trimmed = match (&self.analysis, &self.trim) {
            (Some(selection), Some(problem)) => {
                if selection.mode == SolverMode::HalfWing {
                    crate::trim::validate_half(&layout, problem)
                        .map_err(|e| invalid(e.to_string()))?;
                }
                Some(self.trimmed_plan(selection, problem)?)
            }
            _ => None,
        };
        self.analysis_request = match &self.analysis {
            Some(_) if self.trimmed.is_some() => None,
            Some(selection) => Some(AnalysisRequest {
                mode: selection.mode,
                outputs: selection
                    .outputs
                    .iter()
                    .map(|name| self.selective_output(name))
                    .collect::<Result<_>>()?,
                gradients: selection
                    .gradients
                    .iter()
                    .map(|(output, input)| {
                        Ok(GradientRequest {
                            output: self.selective_output(output)?,
                            input: self.analysis_input(input)?,
                        })
                    })
                    .collect::<Result<_>>()?,
                ..AnalysisRequest::default()
            }),
            None => None,
        };
        if self.analysis.is_none() {
            for name in &self.outputs {
                if let Some(control) = name
                    .strip_prefix("Ch_")
                    .or_else(|| name.strip_prefix("hinge_moment_"))
                    && !self.control_names().iter().any(|known| known == control)
                {
                    return Err(invalid(format!("output '{name}' names an unknown control")));
                }
            }
        }
        let inputs = self.physical_inputs();
        let outputs = match &self.analysis_request {
            None if self.trimmed.is_some() => {
                self.trimmed.as_ref().expect("checked").output_names()
            }
            Some(request) => {
                let mut outputs = request.outputs.clone();
                // A gradient output must exist in the discipline registry, even if
                // its value is only an internal dependency of the core request.
                outputs.extend(request.gradients.iter().map(|g| g.output));
                outputs.sort();
                outputs.dedup();
                outputs
                    .into_iter()
                    .map(|output| self.selective_output_name(output))
                    .collect()
            }
            None => self.output_names(),
        };
        let mut fields = self.panel_fields();
        fields.extend(self.strip_fields());
        fields.extend(self.stability_fields());
        let profile_inputs = self.profile_inputs();
        let modes: Vec<String> = self
            .mode_inputs()
            .iter()
            .chain(profile_inputs)
            .map(|(name, _)| (*name).to_owned())
            .collect();
        let mut unique = std::collections::BTreeSet::new();
        for name in inputs
            .iter()
            .chain(&modes)
            .chain(&outputs)
            .chain(fields.iter().map(|(name, _, _)| name))
        {
            if !unique.insert(name) {
                return Err(invalid(format!("input/output name collision '{name}'")));
            }
        }
        let differentiable = |input: &String| {
            inputs.contains(input) || profile_inputs.iter().any(|(name, _)| name == input)
        };
        for input in &self.fixed_inputs {
            if !differentiable(input) {
                return Err(invalid(format!(
                    "unknown or internally solved fixed input {input}"
                )));
            }
        }
        if let Some(pairs) = &self.declared_partials {
            let with_partials: Vec<String> = outputs
                .iter()
                .cloned()
                .chain(self.strip_fields().into_iter().map(|(name, _, _)| name))
                .collect();
            for (output, input) in pairs {
                if !with_partials.contains(output) {
                    return Err(invalid(format!(
                        "declared_partials names '{output}', which is not an output with partials"
                    )));
                }
                if !differentiable(input) || self.fixed_inputs.contains(input) {
                    return Err(invalid(format!(
                        "declared_partials names '{input}', which is not a differentiable input"
                    )));
                }
            }
        }
        let control_geometry = self.control_geometry();
        for name in inputs {
            if let Some(surface) = self.surfaces.iter().find(|s| s.name == name) {
                self.add_input(&name, &[surface.node_values()], "m")?;
                continue;
            }
            if let Some(input) = control_geometry.iter().find(|input| input.name == name) {
                let length = if input.hinge {
                    self.surfaces[input.surface].ny + 1
                } else {
                    1
                };
                self.add_input(&name, &[length], "")?;
                continue;
            }
            let units = match name.as_str() {
                "reference_area" => "m**2",
                "reference_chord" | "reference_span" | "moment_ref_x" | "moment_ref_y"
                | "moment_ref_z" => "m",
                "alpha" | "beta" => "rad",
                "dynamic_pressure" => "Pa",
                n if n.starts_with("control_") => "rad",
                _ => self
                    .trim
                    .as_ref()
                    .and_then(|p| p.balances.iter().find(|b| b.target_input == name))
                    .map(|b| b.quantity.units())
                    .or_else(|| {
                        name.strip_prefix("external_")
                            .and_then(AeroQuantity::from_name)
                            .map(AeroQuantity::units)
                    })
                    .unwrap_or(""),
            };
            self.add_input(&name, &[1], units)?;
        }
        for (name, units) in self.mode_inputs().iter().chain(profile_inputs) {
            self.add_input(name, &[1], units)?;
        }
        for name in outputs {
            let units = match &self.trimmed {
                Some(plan) if plan.is_state(&name) => self.output_units(&name),
                Some(_) => "",
                None if self.analysis_request.is_some() => "",
                None => self.output_units(&name),
            };
            self.add_output(&name, &[1], units)?;
        }
        for (name, length, units) in fields {
            self.add_output(&name, &[length], units)?;
        }
        self.setup_complete = true;
        Ok(())
    }

    fn setup_partials(&mut self) -> Result<()> {
        if let Some(plan) = &self.trimmed {
            for (output, input) in plan.pairs().to_vec() {
                self.declare_partials(&output, &input)?;
            }
            return Ok(());
        }
        if let Some(request) = &self.analysis_request {
            let pairs: Vec<_> = request
                .gradients
                .iter()
                .map(|g| {
                    (
                        self.selective_output_name(g.output),
                        self.input_name(&g.input),
                    )
                })
                .collect();
            for (output, input) in pairs {
                self.declare_partials(&output, &input)?;
            }
            return Ok(());
        }
        let strips = self.strip_fields().into_iter().map(|(name, _, _)| name);
        for output in self.output_names().into_iter().chain(strips) {
            for input in self.physical_inputs() {
                if self.active(&input) && self.declares(&output, &input) {
                    self.declare_partials(&output, &input)?;
                }
            }
        }
        // The profile drag's own inputs reach the strip arrays and `CDp` only.
        for (output, _, _) in self.strip_fields() {
            for (input, _) in self.profile_inputs() {
                if self.active(input) && self.declares(&output, input) {
                    self.declare_partials(&output, input)?;
                }
            }
        }
        Ok(())
    }
}

#[async_trait]
impl ExplicitDiscipline for VlmDiscipline {
    async fn compute(&self, inputs: &ArrayMap) -> Result<ArrayMap> {
        if let Some(plan) = &self.trimmed {
            return self.compute_trimmed(plan, inputs);
        }
        if let Some(request) = &self.analysis_request {
            let mut values_request = request.clone();
            values_request
                .outputs
                .extend(request.gradients.iter().map(|g| g.output));
            values_request.gradients.clear();
            if self.panel_outputs {
                values_request.details = Details {
                    circulation: true,
                    induced_velocity: true,
                    surface_loads: true,
                };
            }
            let result = self.evaluate_selected(inputs, &values_request)?;
            let mut outputs: ArrayMap = result
                .outputs
                .into_iter()
                .map(|(o, v)| (self.selective_output_name(o), scalar(v)))
                .collect();
            if let (Some(circulation), Some(induced), Some(loads)) = (
                &result.circulation,
                &result.induced_velocity,
                &result.surface_loads,
            ) {
                self.insert_panel_fields(circulation, induced, loads, &mut outputs);
            }
            return Ok(outputs);
        }
        let cache = self.solved(inputs)?;
        let state = cache.as_ref().expect("solved state");
        let values = state.trim.as_ref().map_or_else(
            || aerodynamic_values(&state.mesh, state.solver(), &state.condition),
            |trim| trim.values,
        );
        let mut outputs = HashMap::new();
        for quantity in self.quantities() {
            outputs.insert(
                quantity.name().to_owned(),
                scalar(values[quantity as usize]),
            );
        }
        let selective = self.selective_outputs();
        if !selective.is_empty() {
            let request = AnalysisRequest {
                outputs: selective.iter().map(|(_, output)| *output).collect(),
                ..AnalysisRequest::default()
            };
            let result =
                evaluate_at_solution(&state.mesh, state.solver(), &state.condition, &request)
                    .map_err(|e| rejected("far_field_outputs", e.to_string()))?;
            for (name, output) in self.extras() {
                outputs.insert(name, scalar(result.outputs[&output]));
            }
            let scale = state.condition.dynamic_pressure
                * state.mesh.reference.area
                * state.mesh.reference.chord;
            for (name, output) in self.hinge_loads() {
                outputs.insert(name, scalar(scale * result.outputs[&output]));
            }
        }
        if let Some(trim) = &state.trim {
            for (variable, value) in trim.problem.variables.iter().zip(trim.states.iter()) {
                outputs.insert(variable.name.clone(), scalar(*value));
            }
            if let Some(mixer) = &trim.problem.mixer {
                for surface in &mixer.surfaces {
                    let value = trim
                        .condition
                        .control_deflections
                        .iter()
                        .find(|(n, _)| n == surface)
                        .expect("realized control")
                        .1;
                    outputs.insert(format!("control_{surface}"), scalar(value));
                }
            }
        }
        if self.panel_outputs {
            let solver = state.solver();
            let loads = ForceCalculator::new().compute_with_references(
                &state.mesh.reference,
                solver.mesh(),
                solver.solution(),
                &state.condition,
            );
            self.insert_panel_fields(
                &solver.solution().circulation,
                &solver.solution().induced_velocity,
                &loads.surface_loads,
                &mut outputs,
            );
        }
        self.insert_strip_loads(state, &mut outputs)?;
        self.insert_stability(state, inputs, &mut outputs)?;
        Ok(outputs)
    }

    async fn compute_partials(&self, inputs: &ArrayMap) -> Result<PartialMap> {
        if let Some(plan) = &self.trimmed {
            return self.trimmed_partials(plan, inputs);
        }
        if let Some(request) = &self.analysis_request {
            let mut derivative_request = request.clone();
            derivative_request.outputs.clear();
            let result = self.evaluate_selected(inputs, &derivative_request)?;
            return Ok(result
                .gradients
                .into_iter()
                .map(|gradient| {
                    let key = (
                        self.selective_output_name(gradient.request.output),
                        self.input_name(&gradient.request.input),
                    );
                    let values = gradient_values(gradient.value);
                    (key, flat(values))
                })
                .collect());
        }
        let mut cache = self.solved(inputs)?;
        let state = cache.as_mut().expect("solved state");
        if let Some(partials) = &state.partials {
            return Ok(partials.clone());
        }
        let quantities = self.quantities();
        let blocks = self.control_geometry_blocks(state, &quantities)?;
        let mut partials = if state.trim.is_some()
            || quantities.iter().any(|q| q.load_index().is_some())
            || !blocks.is_empty()
        {
            self.linearized_partials(state, &quantities, blocks)?
        } else if quantities.is_empty() {
            PartialMap::new()
        } else {
            self.coefficient_partials(state)?
        };
        self.add_extra_partials(state, &mut partials)?;
        self.add_strip_partials(state, &mut partials)?;
        // After the trim chain rule, which reads the solved states' own rows.
        partials.retain(|(output, input), _| self.declares(output, input));
        state.partials = Some(partials.clone());
        Ok(partials)
    }
}

impl VlmDiscipline {
    /// Partials of the selected coefficients and dimensional resultants, and
    /// of every solved trim state, through the complete linearization. With
    /// trim they are totals through the converged operating condition.
    fn linearized_partials(
        &self,
        state: &SolvedState,
        quantities: &[AeroQuantity],
        blocks: BTreeMap<String, MatX>,
    ) -> Result<PartialMap> {
        let nodes = self.surfaces.iter().any(|s| self.active(&s.name));
        Ok(if let Some(trim) = &state.trim {
            trim.compute_partials_with(&state.mesh, quantities, nodes, blocks)
                .map_err(|e| rejected("trim_partials", e.to_string()))?
                .into_iter()
                .filter(|((_, input), _)| self.active(input))
                .map(|(key, values)| (key, flat(values)))
                .collect()
        } else {
            let mut aero = linearize_aerodynamics(
                &state.mesh,
                state.solver(),
                &state.condition,
                quantities,
                nodes,
            )
            .map_err(|e| rejected("load_partials", e.to_string()))?;
            aero.partials.extend(blocks);
            let mut partials = HashMap::new();
            for (input, block) in aero.partials {
                if self.active(&input) {
                    for output in quantities {
                        let values = (0..block.ncols())
                            .map(|c| block[(*output as usize, c)])
                            .collect();
                        partials.insert((output.name().into(), input.clone()), flat(values));
                    }
                }
            }
            partials
        })
    }

    /// Partials of the six coefficients at a prescribed operating condition.
    fn coefficient_partials(&self, state: &SolvedState) -> Result<PartialMap> {
        let (mesh, condition, solver) = (&state.mesh, &state.condition, state.solver());
        let solution = solver.solution();
        let results = ForceCalculator::new().compute_with_references(
            &mesh.reference,
            solver.mesh(),
            solution,
            condition,
        );

        // Both gradient sets run against the solution above rather than
        // solving again: the factorization is the expensive part of an
        // operating point, and one linearize used to pay for it three times.
        let mut calculator = GradientCalculator::new();
        calculator.set_output_selection(crate::gradients::OutputSelection {
            induced_drag: false,
            lift: self.outputs.iter().any(|s| s == "CL"),
            drag: self.outputs.iter().any(|s| s == "CD"),
            side: self.outputs.iter().any(|s| s == "CY"),
            roll: self.outputs.iter().any(|s| s == "Cl"),
            pitch: self.outputs.iter().any(|s| s == "Cm"),
            yaw: self.outputs.iter().any(|s| s == "Cn"),
        });
        // Skipped when every surface is held fixed, as it must be with an
        // image plane, which the geometry adjoint does not represent.
        let node_gradients = if self.surfaces.iter().any(|s| self.active(&s.name)) {
            calculator
                .node_gradients_at_solution(mesh, solver, condition)
                .map_err(|error| rejected("compute_mesh_node_gradients", error.to_string()))?
        } else {
            Vec::new()
        };
        let alpha_only = [
            "beta",
            "mach",
            "roll_rate",
            "pitch_rate",
            "yaw_rate",
            "moment_ref_x",
            "moment_ref_y",
            "moment_ref_z",
        ]
        .iter()
        .all(|name| !self.active(name));
        let flight = calculator
            .flight_gradients_at_solution(solver, condition, alpha_only)
            .map_err(|error| rejected("compute_flight_condition_gradients", error.to_string()))?;

        let mut partials: PartialMap = HashMap::new();
        let mut insert = |output: &str, input: &str, values: Vec<f64>| {
            if self.outputs.iter().any(|s| s == output) && self.active(input) {
                partials.insert((output.to_string(), input.to_string()), flat(values));
            }
        };

        // Node partials, surface by surface.
        for (surface, gradients) in self.surfaces.iter().zip(&node_gradients) {
            for (output, block) in [
                ("CL", &gradients.lift),
                ("CD", &gradients.drag),
                ("CY", &gradients.side),
                ("Cl", &gradients.roll),
                ("Cm", &gradients.pitch),
                ("Cn", &gradients.yaw),
            ] {
                let flattened: Vec<f64> = block
                    .nodes
                    .iter()
                    .flat_map(|node| [node.x, node.y, node.z])
                    .collect();
                insert(output, &surface.name, flattened);
            }
        }

        // Flight-condition partials.
        let columns = [
            ("alpha", &flight.by_alpha),
            ("beta", &flight.by_beta),
            ("mach", &flight.by_mach),
            ("roll_rate", &flight.by_roll_rate),
            ("pitch_rate", &flight.by_pitch_rate),
            ("yaw_rate", &flight.by_yaw_rate),
            ("moment_ref_x", &flight.by_moment_reference[0]),
            ("moment_ref_y", &flight.by_moment_reference[1]),
            ("moment_ref_z", &flight.by_moment_reference[2]),
        ];
        for (input, gradients) in columns {
            for (output, value) in [
                ("CL", gradients.coefficients.lift),
                ("CD", gradients.coefficients.drag),
                ("CY", gradients.coefficients.side),
                ("Cl", gradients.coefficients.roll),
                ("Cm", gradients.coefficients.pitch),
                ("Cn", gradients.coefficients.yaw),
            ] {
                insert(output, input, vec![value]);
            }
        }

        if self
            .control_names()
            .iter()
            .any(|name| self.active(&format!("control_{name}")))
        {
            let controls = calculator
                .control_gradients_at_solution(solver, condition)
                .map_err(|error| rejected("compute_control_gradients", error.to_string()))?;
            for control in controls {
                let input = format!("control_{}", control.name);
                let values = control.by_deflection.coefficients;
                for (output, value) in [
                    ("CL", values.lift),
                    ("CD", values.drag),
                    ("CY", values.side),
                    ("Cl", values.roll),
                    ("Cm", values.pitch),
                    ("Cn", values.yaw),
                ] {
                    insert(output, &input, vec![value]);
                }
            }
        }

        // The coefficients are already normalized by dynamic pressure, so it
        // scales out entirely.
        for output in OUTPUTS {
            insert(output, "dynamic_pressure", vec![0.0]);
        }

        // Reference quantities enter only as normalizing divisors, so each
        // derivative is minus the coefficient over that reference. Span does
        // not appear in any of the six, and chord only in the moments.
        let area = mesh.reference.area;
        let chord = mesh.reference.chord;
        for (output, value) in [
            ("CL", results.coefficients.lift),
            ("CD", results.coefficients.drag),
            ("CY", results.coefficients.side),
            ("Cl", results.coefficients.roll),
            ("Cm", results.coefficients.pitch),
            ("Cn", results.coefficients.yaw),
        ] {
            insert(output, "reference_area", vec![-value / area]);
            insert(output, "reference_span", vec![0.0]);
            let by_chord = if matches!(output, "Cl" | "Cm" | "Cn") {
                -value / chord
            } else {
                0.0
            };
            insert(output, "reference_chord", vec![by_chord]);
        }

        Ok(partials)
    }

    /// Direct partials of the coefficients and resultants with respect to the
    /// active `control_geometry_inputs`, as twelve-row blocks the complete
    /// linearization and the trim sensitivities take alongside their own.
    ///
    /// The six coefficient rows come from the selective adjoints at the solved
    /// state; only the rows the selected quantities and the trim balances read
    /// are evaluated. Empty when no such input is active or nothing reads one.
    fn control_geometry_blocks(
        &self,
        state: &SolvedState,
        quantities: &[AeroQuantity],
    ) -> Result<BTreeMap<String, MatX>> {
        let inputs: Vec<_> = self
            .control_geometry()
            .into_iter()
            .filter(|input| self.active(&input.name))
            .collect();
        let balances = state
            .trim
            .iter()
            .flat_map(|trim| trim.problem.balances.iter().map(|b| b.quantity));
        let mut rows: Vec<usize> = quantities
            .iter()
            .copied()
            .chain(balances)
            .flat_map(|quantity| match quantity {
                AeroQuantity::Fx | AeroQuantity::Fz => vec![0, 1],
                AeroQuantity::Fy => vec![2],
                AeroQuantity::Mx => vec![3],
                AeroQuantity::My => vec![4],
                AeroQuantity::Mz => vec![5],
                coefficient => vec![coefficient as usize],
            })
            .collect();
        rows.sort_unstable();
        rows.dedup();
        if inputs.is_empty() || rows.is_empty() {
            return Ok(BTreeMap::new());
        }
        let coefficients = [
            Output::Lift,
            Output::Drag,
            Output::Side,
            Output::Roll,
            Output::Pitch,
            Output::Yaw,
        ];
        let request = AnalysisRequest {
            gradients: rows
                .iter()
                .flat_map(|row| {
                    inputs.iter().map(|input| {
                        Ok(GradientRequest {
                            output: coefficients[*row],
                            input: self.analysis_input(&input.name)?,
                        })
                    })
                })
                .collect::<Result<_>>()?,
            ..AnalysisRequest::default()
        };
        let result = evaluate_at_solution(&state.mesh, state.solver(), &state.condition, &request)
            .map_err(|e| rejected("control_geometry_partials", e.to_string()))?;
        let values = state.trim.as_ref().map_or_else(
            || aerodynamic_values(&state.mesh, state.solver(), &state.condition),
            |trim| trim.values,
        );
        let mut blocks = BTreeMap::new();
        for gradient in result.gradients {
            let name = self.input_name(&gradient.request.input);
            let row = coefficients
                .iter()
                .position(|output| *output == gradient.request.output)
                .expect("a requested coefficient");
            let derivative = gradient_values(gradient.value);
            let block = blocks
                .entry(name)
                .or_insert_with(|| MatX::zeros(12, derivative.len()));
            for (column, value) in derivative.into_iter().enumerate() {
                block[(row, column)] = value;
            }
        }
        for (name, block) in &mut blocks {
            dimensional_rows(name, block, &values, &state.mesh, &state.condition);
        }
        Ok(blocks)
    }

    /// Add the partials of the selected induced, far-field and hinge-moment
    /// outputs.
    ///
    /// They come from the selective adjoints, run against the state already
    /// solved for the other outputs. With trim, each is the total through the
    /// converged operating condition: the direct partial plus the output's
    /// sensitivity to every solved operating variable times that variable's
    /// trim response, which `partials` already holds.
    fn add_extra_partials(&self, state: &SolvedState, partials: &mut PartialMap) -> Result<()> {
        let selective = self.selective_outputs();
        if selective.is_empty() {
            return Ok(());
        }
        let direct: Vec<String> = self
            .physical_inputs()
            .into_iter()
            .filter(|name| self.active(name))
            .collect();
        let solved = self.solved_names(state);
        let hinge_loads = self.hinge_loads();
        let mut request = AnalysisRequest {
            outputs: hinge_loads.iter().map(|(_, output)| *output).collect(),
            ..AnalysisRequest::default()
        };
        for (_, output) in &selective {
            for name in direct.iter().chain(&solved) {
                // Balance targets and external loads have no direct effect.
                if let Ok(input) = self.analysis_input(name) {
                    request.gradients.push(GradientRequest {
                        output: *output,
                        input,
                    });
                }
            }
        }
        let result = evaluate_at_solution(&state.mesh, state.solver(), &state.condition, &request)
            .map_err(|e| rejected("far_field_partials", e.to_string()))?;
        let mut gradients: HashMap<(Output, String), Vec<f64>> = result
            .gradients
            .into_iter()
            .map(|gradient| {
                (
                    (
                        gradient.request.output,
                        self.input_name(&gradient.request.input),
                    ),
                    gradient_values(gradient.value),
                )
            })
            .collect();
        let mut totals: HashMap<(Output, String), Vec<f64>> = HashMap::new();
        for (_, output) in &selective {
            for input in &direct {
                let direct = gradients
                    .remove(&(*output, input.clone()))
                    .unwrap_or_else(|| vec![0.0]);
                let by_solved: Vec<Vec<f64>> = solved
                    .iter()
                    .map(|name| vec![gradients[&(*output, name.clone())][0]])
                    .collect();
                totals.insert(
                    (*output, input.clone()),
                    chained(partials, &solved, input, direct, &by_solved),
                );
            }
        }
        for (label, output) in self.extras() {
            for input in &direct {
                partials.insert(
                    (label.clone(), input.clone()),
                    flat(totals[&(output, input.clone())].clone()),
                );
            }
        }
        // A dimensional hinge moment is its coefficient times `q S c`.
        let (q, area, chord) = (
            state.condition.dynamic_pressure,
            state.mesh.reference.area,
            state.mesh.reference.chord,
        );
        for (label, output) in hinge_loads {
            let coefficient = result.outputs[&output];
            for input in &direct {
                let mut total = totals[&(output, input.clone())].clone();
                for value in &mut total {
                    *value *= q * area * chord;
                }
                total[0] += coefficient
                    * match input.as_str() {
                        "dynamic_pressure" => area * chord,
                        "reference_area" => q * chord,
                        "reference_chord" => q * area,
                        _ => 0.0,
                    };
                partials.insert((label.clone(), input.clone()), flat(total));
            }
        }
        Ok(())
    }

    /// The operating variables an internal trim solved, by input name: its
    /// own states that are aerodynamic inputs, and the physical controls a
    /// mixer drives. A mixer command is not itself an aerodynamic input; it
    /// acts through the surfaces it drives. Empty without trim.
    fn solved_names(&self, state: &SolvedState) -> Vec<String> {
        state.trim.as_ref().map_or_else(Vec::new, |trim| {
            let mut names: Vec<String> = trim
                .problem
                .variables
                .iter()
                .map(|variable| variable.name.clone())
                .filter(|name| self.analysis_input(name).is_ok())
                .collect();
            if let Some(mixer) = &trim.problem.mixer {
                names.extend(mixer.surfaces.iter().map(|s| format!("control_{s}")));
            }
            names
        })
    }
}

/// The total derivative of an output with respect to one input, through an
/// internal trim: its direct partial plus, for every solved operating
/// variable, the output's sensitivity to that variable times the variable's
/// trim response to the input.
///
/// `direct` is row major, one row per output component; `by_solved` holds one
/// column per solved variable, a value per output component. `partials` must
/// already hold the trim responses `(variable, input)`.
pub(super) fn chained(
    partials: &PartialMap,
    solved: &[String],
    input: &str,
    mut direct: Vec<f64>,
    by_solved: &[Vec<f64>],
) -> Vec<f64> {
    for (name, sensitivity) in solved.iter().zip(by_solved) {
        let response = partials
            .get(&(name.clone(), input.to_owned()))
            .expect("trim partials cover every active input");
        let columns = response.len();
        for (row, by_state) in sensitivity.iter().enumerate() {
            for (column, response) in response.iter().enumerate() {
                direct[row * columns + column] += by_state * response;
            }
        }
    }
    direct
}

/// One gradient as the flat array a partial carries.
fn gradient_values(value: GradientValue) -> Vec<f64> {
    match value {
        GradientValue::Scalar(value) => vec![value],
        GradientValue::MeshNodes(nodes) => {
            nodes.iter().flat_map(|node| node.iter().copied()).collect()
        }
        GradientValue::Values(values) => values,
    }
}

/// Accept the retained `consistent_forces` option only in its supported form.
///
/// Forces act at bound-vortex centers, with the full collocation self
/// influence. The historical v0.2 convention it once switched to is gone.
fn require_consistent_forces(value: &serde_json::Value) -> Result<()> {
    if option_flag(value, "consistent_forces")? {
        return Ok(());
    }
    Err(invalid(
        "consistent_forces must be true: the legacy v0.2 force convention was removed, \
         and forces always act at bound-vortex centers",
    ))
}

fn analysis_output(name: &str) -> Result<Output> {
    match name {
        "CL" => Ok(Output::Lift),
        "CD" => Ok(Output::Drag),
        "CY" => Ok(Output::Side),
        "Cl" => Ok(Output::Roll),
        "Cm" => Ok(Output::Pitch),
        "Cn" => Ok(Output::Yaw),
        "CDi_near" => Ok(Output::NearFieldInducedDrag),
        "CDv" => Ok(Output::ViscousDrag),
        "CL_far" => Ok(Output::FarFieldLift),
        "CY_far" => Ok(Output::FarFieldSide),
        "CDi" => Ok(Output::FarFieldInducedDrag),
        "e" => Ok(Output::SpanEfficiency),
        _ => Err(invalid(format!("unknown analysis output '{name}'"))),
    }
}
fn output_name(output: Output) -> &'static str {
    match output {
        Output::Lift => "CL",
        Output::Drag => "CD",
        Output::Side => "CY",
        Output::Roll => "Cl",
        Output::Pitch => "Cm",
        Output::Yaw => "Cn",
        Output::NearFieldInducedDrag => "CDi_near",
        Output::ViscousDrag => "CDv",
        Output::FarFieldLift => "CL_far",
        Output::FarFieldSide => "CY_far",
        Output::FarFieldInducedDrag => "CDi",
        Output::SpanEfficiency => "e",
        Output::HingeMoment(_) => "Ch",
    }
}
/// Whether `name` could be a selective output: one of the twelve
/// coefficients, or a hinge moment whose control is checked at setup.
fn selective_name(name: &str) -> Result<()> {
    if name
        .strip_prefix("Ch_")
        .is_some_and(|rest| !rest.is_empty())
    {
        return Ok(());
    }
    analysis_output(name).map(|_| ())
}

/// Whether `name` could be a state an internal trim solves for: an operating
/// variable or a control command.
fn trim_state_name(name: &str) -> bool {
    matches!(
        name,
        "alpha" | "beta" | "roll_rate" | "pitch_rate" | "yaw_rate"
    ) || name
        .strip_prefix("control_")
        .is_some_and(|rest| !rest.is_empty())
}

impl VlmDiscipline {
    /// The selective request after applying the `analysis_*` options present
    /// in `options`, or `None` when none is. Absent ones keep their value.
    fn updated_analysis(
        &self,
        options: &HashMap<String, serde_json::Value>,
    ) -> Result<Option<Selection>> {
        if !["analysis_outputs", "analysis_gradients", "analysis_mode"]
            .iter()
            .any(|key| options.contains_key(*key))
        {
            return Ok(None);
        }
        let mut selection = self.analysis.clone().unwrap_or_default();
        if let Some(value) = options.get("analysis_mode") {
            selection.mode = match value.as_str() {
                Some("full") => SolverMode::Full,
                Some("half_wing") => SolverMode::HalfWing,
                _ => return Err(invalid("analysis_mode must be 'full' or 'half_wing'")),
            };
        }
        if let Some(value) = options.get("analysis_outputs") {
            selection.outputs = option_tokens(value, "analysis_outputs")?;
            for name in &selection.outputs {
                selective_name(name)?;
            }
        }
        if let Some(value) = options.get("analysis_gradients") {
            let entries = value.as_object().ok_or_else(|| {
                invalid("analysis_gradients must map output names to input-name lists")
            })?;
            selection.gradients.clear();
            for (name, inputs) in entries {
                // With `trim`, a solved state is an output too. Whether the
                // name is one is known at setup, where it is checked.
                if !trim_state_name(name) {
                    selective_name(name)?;
                }
                for input in option_tokens(inputs, "analysis_gradients")? {
                    selection.gradients.push((name.clone(), input));
                }
            }
        }
        Ok(Some(selection))
    }

    fn analysis_input(&self, name: &str) -> Result<Input> {
        if let Some(index) = self.surfaces.iter().position(|s| s.name == name) {
            return Ok(Input::MeshNodes(index));
        }
        if let Some(control) = name.strip_prefix("control_")
            && self.control_names().iter().any(|known| known == control)
        {
            return Ok(Input::Control(control.to_owned()));
        }
        if let Some(input) = self
            .control_geometry()
            .into_iter()
            .find(|input| input.name == name)
        {
            let (surface, control) = (input.surface, input.control);
            return Ok(if input.hinge {
                Input::ControlHinge { surface, control }
            } else {
                Input::ControlGain { surface, control }
            });
        }
        match name {
            "alpha" => Ok(Input::Alpha),
            "beta" => Ok(Input::Beta),
            "mach" => Ok(Input::Mach),
            "roll_rate" => Ok(Input::RollRate),
            "pitch_rate" => Ok(Input::PitchRate),
            "yaw_rate" => Ok(Input::YawRate),
            "moment_ref_x" => Ok(Input::MomentReference(0)),
            "moment_ref_y" => Ok(Input::MomentReference(1)),
            "moment_ref_z" => Ok(Input::MomentReference(2)),
            "reference_area" => Ok(Input::ReferenceArea),
            "reference_chord" => Ok(Input::ReferenceChord),
            "reference_span" => Ok(Input::ReferenceSpan),
            "dynamic_pressure" => Ok(Input::DynamicPressure),
            _ => Err(invalid(format!("unknown analysis input '{name}'"))),
        }
    }
    fn input_name(&self, input: &Input) -> String {
        match input {
            Input::Alpha => "alpha",
            Input::Beta => "beta",
            Input::Mach => "mach",
            Input::RollRate => "roll_rate",
            Input::PitchRate => "pitch_rate",
            Input::YawRate => "yaw_rate",
            Input::MomentReference(0) => "moment_ref_x",
            Input::MomentReference(1) => "moment_ref_y",
            Input::MomentReference(_) => "moment_ref_z",
            Input::ReferenceArea => "reference_area",
            Input::ReferenceChord => "reference_chord",
            Input::ReferenceSpan => "reference_span",
            Input::DynamicPressure => "dynamic_pressure",
            Input::MeshNodes(i) => return self.surfaces[*i].name.clone(),
            Input::Control(name) => return format!("control_{name}"),
            Input::ControlGain { surface, control } | Input::ControlHinge { surface, control } => {
                let stem = format!(
                    "{}_{}",
                    self.surfaces[*surface].name, self.surfaces[*surface].controls[*control].name
                );
                return if matches!(input, Input::ControlHinge { .. }) {
                    format!("{stem}_hinge")
                } else {
                    format!("{stem}_gain")
                };
            }
            Input::Section { .. } => unreachable!("section inputs are never parsed"),
        }
        .to_owned()
    }
    fn evaluate_selected(
        &self,
        inputs: &ArrayMap,
        request: &AnalysisRequest,
    ) -> Result<crate::analysis::AnalysisResult> {
        let mesh = self.build_mesh(inputs)?;
        let condition = self.build_condition(inputs)?;
        let mut cache = self
            .analysis_cache
            .lock()
            .map_err(|_| invalid("analysis cache is poisoned"))?;
        if cache.as_ref().is_none_or(|(previous, _)| previous != &mesh) {
            let analysis = self.settings.analysis(&mesh);
            *cache = Some((mesh, analysis));
        }
        cache
            .as_mut()
            .unwrap()
            .1
            .evaluate(&condition, request)
            .map_err(|e| rejected("selective analysis", e.to_string()))
    }
}
