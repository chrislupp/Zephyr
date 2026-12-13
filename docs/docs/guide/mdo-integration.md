---
sidebar_position: 15
---

import Figure from "@site/src/components/figures/Figure";
import { PhiloteArchitectureFigure } from "@site/src/components/figures/MdoIntegration";

# MDO Integration

Zephyr provides a native Rust aerodynamic solver and analytical gradients.
The optional `philote` feature exposes two explicit gRPC disciplines:
`MeshDiscipline` maps section parameters to a structured mesh and reference
quantities, and `VlmDiscipline` maps a mesh and operating condition to aerodynamic
functions. The VLM discipline can solve trim internally while retaining its
explicit interface.

<Figure number={1} caption={<><code>MeshDiscipline</code> (section parameters to mesh and reference quantities) and <code>VlmDiscipline</code> (mesh and flight condition to aerodynamic functions) run as separate gRPC servers with no direct link. The framework connects them and chains their analytical partials; everything outside the aerodynamics stays in the framework.</>}>
    <PhiloteArchitectureFigure />
</Figure>

## Explicit servers

```bash
cargo run --features philote --example philote_mesh_server
cargo run --features philote --example philote_vlm_server
```

The two chain: the mesh discipline turns a section parameterization into the
node mesh the VLM discipline takes. [The mesh discipline](#the-mesh-discipline)
is described at the end of this page; the rest is about the VLM discipline.

Every example under `examples/` drives the VLM discipline from Python. The
[Examples](../examples/basic-analysis.md) section walks through them.

## Options at a glance

Every option of the VLM discipline, by what it configures. Set them before
`setup`. The sections below say where a later change is accepted.

| Option | Default | Sets |
| --- | --- | --- |
| `num_surfaces` | `1` | the number of surfaces |
| `surface_names` | `Wing` | each surface's name, which is also the name of its node input |
| `surface_nx`, `surface_ny` | `1` | chordwise and spanwise panel counts |
| `surface_y_duplicated` | `false` | mirror the surface, as a second set of panels |
| `surface_y_duplicate_plane` | `0` | the `y` position of that mirror plane |
| `surface_component_index` | `0` | the component a surface belongs to; surfaces sharing an index are one body for the vortex-core regularization |
| `surface_affected_by_freestream` | `true` | `false` removes the freestream from the surface's boundary condition |
| `surface_has_wake` | `true` | recorded, and not acted on by the solver |
| `controls` | none | the control surfaces, [described below](#surfaces-and-controls) |
| `control_geometry_inputs` | `false` | [hinge lines and gains as inputs](#hinge-moments-and-control-geometry) |
| `outputs` | the six coefficients | [the scalar outputs](#outputs-and-partials) |
| `fixed_inputs` | none | inputs whose partials are not declared |
| `declared_partials` | every pair | the only output/input pairs declared |
| `panel_outputs` | `false` | [panel and strip arrays](#panel-outputs), without partials |
| `strip_loads` | `false` | [strip forces and moments](#strip-loads), with partials |
| `profile_drag` | off | [Bora profile drag](#profile-drag) on the strips |
| `stability_outputs` | `false` | [stability derivatives](#stability-derivatives-and-dynamic-modes) |
| `dynamic_modes` | `false` | [mode eigenvalues](#stability-derivatives-and-dynamic-modes) |
| `y_symmetry`, `z_symmetry` | `none` | [image planes](#image-planes) |
| `y_symmetry_plane`, `z_symmetry_plane` | `0` | their positions |
| `analysis_outputs`, `analysis_gradients`, `analysis_mode` | unset | the [selective analysis](./selective-analysis.md) and half-wing mode |
| `trim` | off | [an internal trim](#internal-trim-configuration) |
| `mirror_reuse`, `symmetric_factorization` | `false` | the [solver accelerations](#solver-accelerations) |
| `consistent_forces` | `true` | nothing; kept for older clients, and only `true` is accepted |

## Surfaces and controls

Configure surface names, dimensions, duplication, and controls before setup.
Per-surface lists accept JSON arrays or comma-separated strings. Controls use
material chordwise hinge coordinates, active span strips, and scalar radian
commands named `control_<name>`. The incoming mesh includes structural
deformation before the control normal rotations are applied.

Each surface takes its nodes as one input named after the surface, of length
`3 * (nx + 1) * (ny + 1)`: the `x`, `y`, `z` of node `(i, j)` start at
`3 * (i * (ny + 1) + j)`, with `i` running from the leading edge to the
trailing edge and `j` along the span. In NumPy that is an array of shape
`(nx + 1, ny + 1, 3)`, flattened.

`controls` is a list of objects, one per control on one surface:

| Field | Required | Meaning |
| --- | --- | --- |
| `surface` | yes | the name of the surface carrying it |
| `name` | yes | the command. The input is `control_<name>`, and controls sharing a name share the command |
| `span_start`, `span_end` | yes | the spanwise strips it covers, start inclusive and end exclusive |
| `hinge` | yes | the hinge line as a chordwise node position, `0` at the leading edge and `nx` at the trailing edge: one number, or a list of `ny + 1`, one per spanwise node |
| `gain` | no, `1` | rotation per unit command |
| `duplicate_sign` | no, `1` | the command's sign on the mirrored half: `-1` makes an aileron |
| `leading_edge` | no, `false` | deflect the panels ahead of the hinge instead of behind it |

[Control Surfaces](./control-surfaces.md) explains the model behind these
fields.

Options are incremental. One omitted from a request keeps the value it had, so
a later request can change a single setting without repeating the rest. Three
rules complete the picture:

- A request is applied whole or not at all. An unknown option name, a value
  that is not clearly of its type (`"ture"` for a boolean, `2.5` for a count),
  or a per-surface list longer than the number of surfaces is rejected, and the
  configuration stays as it was. A list shorter than the number of surfaces
  sets the leading surfaces and leaves the rest alone.
- `controls` replaces every declared control; send `[]` to remove them all.
- A different number of surfaces, from `num_surfaces` or from a `surface_names`
  list of another length, starts the surface configuration over: per-surface
  options return to their defaults and declared controls are dropped. A
  `surface_names` list of the current length renames the surfaces in place.
  Without names, a new count names the surfaces `surface_0`, `surface_1`, ….

## Outputs and partials

Without trim, the VLM inputs are surface nodes, `reference_area`,
`reference_chord`, `reference_span`, `moment_ref_x/y/z`, `alpha`, `beta`, `mach`,
`dynamic_pressure`, normalized `roll_rate/pitch_rate/yaw_rate`, and each control
command. Its default outputs remain `CL,CD,CY,Cl,Cm,Cn`. Angles and commands
are radians, lengths metres and the dynamic pressure pascals; every one of them
is supplied on every evaluation, zeros included.

The selective `analysis_outputs`, `analysis_gradients` and `analysis_mode`
options described in [Selective Analysis](./selective-analysis.md) choose their
own outputs and partials, so they cannot be combined with `outputs`,
`fixed_inputs`, `declared_partials`, `strip_loads`, `stability_outputs`,
`dynamic_modes` or image planes. They do take `controls`, hinge moments,
control-geometry inputs, `panel_outputs` and `trim`; with `trim` the whole trim
runs on the selective analysis, on one semispan in `half_wing` mode.

The `outputs` option selects from four groups, in any mixture:

| Group | Names |
| --- | --- |
| Coefficients | `CL`, `CD`, `CY`, `Cl`, `Cm`, `Cn` |
| Dimensional resultants | `Fx`, `Fy`, `Fz`, `Mx`, `My`, `Mz` |
| Induced and far-field | `CDi_near`, `CDv`, `CL_far`, `CY_far`, `CDi`, `e` |
| Hinge moments | `Ch_<control>`, `hinge_moment_<control>` |

Each is a scalar function with analytical partials with respect to every
input: mesh nodes, reference quantities, the flight condition, and every
control command. The last two groups are evaluated on the state already solved
for the others, so they cost their adjoint solves and no second factorization,
and they combine with trim, `fixed_inputs` and `panel_outputs` like the rest.
`CDv` is zero for a node mesh, which carries no section polars.
`fixed_inputs` suppresses selected input derivative columns while retaining
their physical effect. Geometry derivatives include moving control hinge axes.

`declared_partials` narrows the declaration further, to named pairs:

```json
{"declared_partials": {"CD": ["Wing", "alpha"], "Ch_flap": ["control_flap"]}}
```

Only those pairs are declared and returned; an input no pair names is treated
as fixed, and its derivative work is skipped. With trim the pairs kept are still
totals through the trimmed state. An empty map restores every pair.

## Hinge moments and control geometry

`Ch_<control>` is the hinge moment of a declared control as a coefficient of
$q\,S\,c$, and `hinge_moment_<control>` the same in N m. It is the moment of
the loads on the control's panels about its hinge line, weighted by the
control's gain: the generalized force conjugate to the command, so a name
shared by several surfaces (or by both halves of a mirrored one) reports their
sum. An antisymmetric control therefore reports the moment that resists the
antisymmetric command.

`control_geometry_inputs` (boolean, default `false`, set before setup) makes
each declared control's own definition an input:

| Input | Length | Contents |
| --- | --- | --- |
| `<surface>_<control>_hinge` | `ny + 1` | the hinge line, as a chordwise node position per spanwise node |
| `<surface>_<control>_gain` | 1 | rotation per unit command |

They replace the `hinge` and `gain` given in `controls`, and every output has
analytical partials with respect to them, on the ordinary path, through trim
and on the selective path. A hinge moved across a panel changes which fraction
of that panel deflects, so the hinge derivative is piecewise smooth. Where a
hinge sits exactly on a node row it is the one-sided derivative toward the
panels the control deflects: the hinge moving aft for a trailing-edge control,
forward for a leading-edge one. A finite difference across such a hinge
straddles the corner and matches neither side.

## Panel outputs

`panel_outputs` (boolean, default `false`) adds four arrays per surface to the
outputs, for plotting and post-processing:

| Output | Length | Contents |
| --- | --- | --- |
| `<surface>_circulation` | `nx * ny` | the solver's panel circulation, panel `(i, j)` at `i * ny + j`, the node order |
| `<surface>_induced_velocity` | `3 * nx * ny` | the induced velocity at each panel's bound vortex, per unit freestream speed, three components per panel in the same order |
| `<surface>_span_loading` | `ny` | the strip normal loading $c\,c_n$, in metres |
| `<surface>_coefficients` | 6 | the surface's own `CL`, `CD`, `CY`, `Cl`, `Cm`, `Cn` |

They describe the converged state, trimmed when trim is configured. A
`y_duplicated` surface reports the panel arrays of the half its nodes describe,
and the coefficients of both halves together, so the surfaces' coefficients add
up to the configuration's. They declare no partials, so they are invisible to a
gradient-based driver. Like the other registry options, `panel_outputs` must be
set before setup. It works with the `analysis_*` options too, half-wing mode
included. [VTK Visualization](../examples/vtk-visualization.md) writes them to
a file.

## Strip loads

`strip_loads` (boolean, default `false`, set before setup) adds the distributed
loads a structural discipline consumes, with derivatives:

| Output | Length | Contents |
| --- | --- | --- |
| `<surface>_strip_force` | `3 * ny` | the resultant force on each spanwise strip, N, mesh axes |
| `<surface>_strip_moment` | `3 * ny` | its moment about the strip's quarter-chord point, N m |
| `<surface>_mirror_strip_force`, `<surface>_mirror_strip_moment` | `3 * ny` | the same for the mirrored half of a `y_duplicated` surface |

The quarter-chord point is that of the strip's mean chord line, the blend
$\tfrac{3}{8}$ of each leading-edge corner node and $\tfrac{1}{8}$ of each
trailing-edge one. Summed over every strip and carried to the reference point,
the arrays are `Fx,Fy,Fz` and `Mx,My,Mz`.

Every strip array has analytical partials with respect to every input: node
arrays, the flight condition, the reference point, control commands and
control-geometry inputs, and through an internal trim. All of them come from
one batched adjoint solve, one column per strip component. `strip_loads` is not
available with the `analysis_*` options or with image planes.

### Profile drag

Built with the crate's `bora` feature as well, the discipline can attach a
lift-matched two-dimensional profile drag to every strip:

```json
{
  "strip_loads": true,
  "profile_drag": {
    "model_size": "large",
    "airfoil": {"n_crit": 9.0},
    "airfoils": {"Tail": {"te_thickness": 0.002}}
  }
}
```

The strip arrays then include the profile drag, the output `CDp` is its total
as a drag coefficient, and two inputs are added, `airspeed` (m/s) and
`kinematic_viscosity` (m²/s), which set each strip's Reynolds number. All of it
has analytical partials. `airfoil` describes the section of every surface and
`airfoils` overrides it by surface name; each takes any of Bora's
`upper_weights` and `lower_weights` (eight Kulfan weights each),
`leading_edge_weight`, `te_thickness`, `n_crit`, `xtr_upper` and `xtr_lower`.
`lift_mapping` is `"matched"` or `"linear"` and `minimum_confidence` the
smallest analysis confidence accepted.

The correction is one-way, as in [Coupled
Interfaces](./coupled-interfaces.md): the circulation, the six coefficients and
an internal trim do not see it, so add `CDp` to `CD` yourself. It is defined at
zero angular rates only, and a strip whose lift the attached branch cannot
reach is an error rather than a clipped value.

## Image planes

| Option | Values |
| --- | --- |
| `y_symmetry`, `z_symmetry` | `"none"` (default), `"symmetric"`, `"antisymmetric"` |
| `y_symmetry_plane`, `z_symmetry_plane` | the plane's position, default `0` |

A symmetric image has the same sign as the lattice and acts as a solid wall: in
`y` it stands in for the mirrored half of a wing, and in `z` it is the ground.
An antisymmetric image is a free surface. The loads reported are those of the
modelled lattice alone, so a half wing with a symmetric `y` image returns half
the lift coefficient of the mirrored wing at the same reference area.

The geometry adjoints do not represent an image system. Every node array, and
every control-geometry input, must therefore be listed in `fixed_inputs`, and
setup says which one is missing. The partials that remain, with respect to the
flight condition, the reference quantities and the control commands, are
exact, through trim as well. `CDi` and `e` are refused, because the
Trefftz-plane integral has no image wake; so are `strip_loads` and the
`analysis_*` options. For derivatives with respect to shape, mirror the
surface with `surface_y_duplicated` instead. The plane kinds are fixed at
setup; the positions may change afterwards.

## Stability derivatives and dynamic modes

`stability_outputs` (boolean, default `false`, set before setup) adds the
[stability derivatives](./stability-analysis.md) at the evaluated condition.
Each array holds the derivatives of `CL`, `CD`, `CY`, `Cl`, `Cm`, `Cn`:

| Output | With respect to |
| --- | --- |
| `stability_alpha`, `stability_beta` | the angle, per radian |
| `stability_roll_rate`, `stability_pitch_rate`, `stability_yaw_rate` | the normalized rate |
| `stability_control_<name>` | each control's command, per radian |
| `neutral_point_x`, `static_margin` | scalars, in metres and chords |

`dynamic_modes` (likewise) adds the eigenvalues of the longitudinal and lateral
[small-disturbance systems](./dynamic-modes.md) as
`longitudinal_eigenvalues_real`, `longitudinal_eigenvalues_imag`,
`lateral_eigenvalues_real` and `lateral_eigenvalues_imag`, four values each in
1/s, most damped first, with the two members of a conjugate pair adjacent. It
needs seven more inputs: `mass`, `inertia_xx`, `inertia_yy`, `inertia_zz`,
`air_density`, `gravity` and `pitch_attitude`. The moment reference point is
taken as the centre of gravity, and the airspeed follows from the dynamic
pressure and the density.

Both follow the trimmed state when trim is configured, and both declare no
partials: a derivative of a derivative is a second-order sensitivity the
library does not compute. They are the library's linearized derivatives, which
hold the induced velocity fixed; for the exact first derivatives of the
coefficients, use the discipline's own partials.

## Solver accelerations

Two boolean options switch on the solver's opt-in accelerations for lattices
built from y-duplicated surfaces. Both default to `false`:

```json
{
  "surface_y_duplicated": [true, true],
  "mirror_reuse": true,
  "symmetric_factorization": true
}
```

- `mirror_reuse` derives the mirrored half of the influence operators by
  reflection instead of evaluating it. Results are bit-identical to having it
  off.
- `symmetric_factorization` factorizes two half-size systems instead of one
  full one when the system matrix is exactly mirror-symmetric. Outputs and
  partials then agree with the full factorization to rounding of the
  elimination, not bit for bit. Where the half-size form
  cannot apply, the discipline silently uses the full factorization and results
  are bit-identical to having it off: antisymmetric control deflections such as
  ailerons, surfaces that are not y-duplicated, and `analysis_mode` `half_wing`.

Each accepts a JSON boolean, `0`/`1`, or the strings `true`/`false` (also
`yes`/`no`); any other value is rejected. They apply to every solve the
discipline makes: ordinary function and partial evaluations, every iteration of
the internal trim and its sensitivities, and the selective `analysis_*` path.
They combine with every other option. Changing either clears the cached solved
state. Like `outputs`, an option omitted from a later request keeps its value.
Unlike the registry and trim options, they may also be changed after setup when
trim is configured; re-sending the current values there keeps the converged
trim. `VlmDiscipline::symmetric_factorization_applies` tells native callers
whether the cached solve used the half-size factorization.

## Internal trim configuration

The `trim` option accepts a JSON object or a JSON-encoded string. Set it in the
same request as the complete surface and control configuration, before setup:

```json
{
  "num_surfaces": 2,
  "surface_names": ["Wing", "Tail"],
  "surface_nx": [2, 2],
  "surface_ny": [3, 3],
  "surface_y_duplicated": [true, true],
  "controls": [
    {"surface": "Tail", "name": "elevator", "span_start": 0,
     "span_end": 3, "hinge": 1.2}
  ],
  "outputs": ["CL", "CD", "Fz", "My"],
  "trim": {
    "enabled": true,
    "variables": ["alpha", "control_elevator"],
    "balances": [
      {"quantity": "Fz", "scale": 1000.0},
      {"quantity": "My", "scale": 1000.0}
    ],
    "initial_guess": {"alpha": 0.03, "control_elevator": 0.0},
    "bounds": {"alpha": [-0.3, 0.3], "control_elevator": [-0.4, 0.4]}
  }
}
```

Selected `alpha`, `beta`, `roll_rate`, `pitch_rate`, `yaw_rate`, or control
commands become outputs. A solved rate is in the normalized units of the rate
inputs. Supply unselected operating variables as inputs; supply no physical
input for solved variables.
All solved variables are exposed even if `outputs` selects only one function.
Registry and trim settings are fixed after setup; create a new discipline to
change them.

Forces always act at bound-vortex centers, with every bound leg included in the
control-point normalwash. The `consistent_forces` option is still declared so
existing clients keep working: it accepts only `true`, which is the default and
changes nothing, and `false` is rejected because the legacy v0.2 force
convention was removed.

For the example, each evaluation includes scalar `trim_target_Fz` and
`trim_target_My`, plus all six `external_Fx/Fy/Fz/Mx/My/Mz` inputs. Each dimensional
balance is aerodynamic load plus prescribed external load minus target. For
example, external Fz of -1200 N and zero Fz target require an aerodynamic Fz of
1200 N. A custom `target_input` string can rename a balance's target variable.
Targets are differentiable physical inputs, so optimization can change them.

Coefficient balances such as `CL` and `Cm` use coefficient minus target and do
not add external loads. A problem using only coefficient balances declares no
external-load inputs. Mixed coefficient and dimensional rows are supported.

There must be one independent solved variable per unique balance quantity.
The example enforces Fz and My only; it does not establish all six aircraft
equilibrium equations. Speed, Mach, dynamic pressure, and any rate that is not
a solved variable are prescribed. A rate is solved like an angle: a `roll_rate`
variable against a `Cl` balance, for instance, finds the steady roll rate at
which roll damping cancels a given aileron deflection.
Atmosphere, propulsion, attitude transformations, and maneuver equations belong
to the surrounding model.

## Load conventions

Forces use mesh/body coordinate axes: x has positive drag and z has positive
lift at zero alpha. Moments are mathematical right-hand moments about
`moment_ref_x/y/z`. Dimensional Mx and Mz remove the conventional Cl and Cn sign
flips. All existing moment coefficients use reference chord for normalization.
Fx and Fz rotate near-field CL/CD into body axes and multiply by dynamic
pressure and reference area. No Trefftz drag substitution is made.

External forces and moments must use those same axes and moment reference.
The external model must differentiate any coordinate or moment-reference
transformation it applies. Normalized rate inputs also affect onset velocity
about the moment reference, and their analytical effects are included.

## Linked controls

A fixed linear mixer can reduce redundant physical controls to independent
trim commands. Add to the trim object, with physical controls already defined:

```json
{
  "mixer": {
    "commands": ["control_pitch"],
    "surfaces": ["elevator", "tab"],
    "matrix": [[1.0], [-0.4]],
    "offsets": [0.01, 0.02],
    "bounds": {"elevator": [-0.3, 0.3], "tab": [-0.2, 0.2]}
  }
}
```

Replace the solved `control_elevator` variable with `control_pitch` in this
configuration. Every mixer command must be a solved variable whose name differs
from physical control names. Rows are physical controls; columns are independent
commands. The realized commands are `offsets + matrix * commands`. Offsets
default to zero. Matrix weights and offsets are configuration rather than
design variables. Physical surface gains and duplication signs still apply.

Mixer-driven surface commands become outputs alongside the independent
commands, including their trim derivatives. They cease to be prescribed
inputs. Commands compose normal rotations in alphabetical physical-name order.

## Numerical solution and analytical gradients

`initial_guess` defaults to zero for each variable. `bounds` defaults to
unbounded; `variable_scales` defaults to one. Residual scales default to one in
each quantity's units. Optional `max_iterations` defaults to 30,
`max_backtracks` to 25, `absolute_tolerance` and `relative_tolerance` to 1e-10,
and `rank_tolerance` to 1e-12.

Scaled damped Newton uses analytical derivatives, backtracking, variable and
realized-control bounds, and a scaled Jacobian singular-value check. Each row
must satisfy absolute plus relative tolerance, where relative tolerance uses
that row's initial scaled residual. Small steps alone do not imply convergence.
Failures report operating states and unscaled physical balance residuals.
Configured initial guesses make repeated evaluations reproducible; continuation
warm starts are not currently provided.

For physical inputs p, solved states z, trim residual r, and an output f:

```text
r(p, z) = 0
dz/dp = -solve(dr/dz, dr/dp)
df/dp = partial(f)/partial(p) + partial(f)/partial(z) dz/dp
```

`compute_partials` returns the derivative of the complete trimmed explicit
mapping. These component partials include both circulation and trim response,
for every selected output: the induced and far-field ones carry the same trim
response as the coefficients and resultants.
For example, CL can depend on dynamic pressure through dimensional trim even
though its direct dynamic-pressure derivative is zero. Direct and adjoint
methods differentiate the converged equations; Newton iterations and numerical
initial guesses are not differentiation inputs.

Function and derivative requests share an exact-input solved-state cache.
Derivative requests may precede function requests. Failed trim solves clear
the valid cache and return an error rather than approximate derivatives.
`VlmDiscipline::trim_diagnostics` gives native callers the cached convergence
residuals, iteration count, and scaled singular-value ratio.

### Trim on one semispan

`trim` combines with the `analysis_*` options. The Newton iteration then runs on
the selective analysis, and with `"analysis_mode": "half_wing"` on one semispan
of a symmetric aircraft. The outputs are the ones `analysis_outputs` names plus
the solved states, and the partials are the pairs `analysis_gradients` names,
each a total through the trim; a solved state may be named there as an output,
and `trim_target_<quantity>` and `external_<load>` as inputs.

A half-wing trim is a longitudinal one: it solves for `alpha`, `pitch_rate` and
symmetric controls, and balances `CL`, `CD`, `Cm`, `Fx`, `Fz` or `My`. Setup
refuses a lateral state, an antisymmetric control or a lateral balance there.
[Selective Analysis](./selective-analysis.md#trim-on-the-selective-path) has a
complete configuration and the full list of restrictions.

## The mesh discipline

`MeshDiscipline` builds the node mesh of one surface from values at its
spanwise stations, and the reference quantities that go with it. Its `mesh`
output has the layout of the VLM discipline's node input, so the two connect
directly.

| Option | Default | Sets |
| --- | --- | --- |
| `nx`, `ny` | `1` | chordwise and spanwise panel counts |
| `cosine_chordwise_spacing` | `false` | cluster the chordwise nodes toward the leading and trailing edges instead of spacing them uniformly |
| `y_duplicated` | `false` | the stations describe one half of a mirrored surface, so the reference area and span are doubled |

| Input | Length | Contents |
| --- | --- | --- |
| `chord` | `ny + 1` | chord at each station, m |
| `twist` | `ny + 1` | twist about the leading edge, rad, positive nose up |
| `xle`, `zle` | `ny + 1` | leading-edge `x` and `z`, m |
| `eta` | `ny + 1` | spanwise position as a fraction of `halfspan` |
| `halfspan` | 1 | the span the fractions scale, m |

| Output | Length | Contents |
| --- | --- | --- |
| `mesh` | `3 * (nx + 1) * (ny + 1)` | the node coordinates, m |
| `reference_area` | 1 | the planform area, m², measured along the surface so that dihedral lengthens a panel |
| `reference_span` | 1 | the span the stations cover, m |
| `reference_chord` | 1 | the mean aerodynamic chord, m |

Every output has analytical partials with respect to every input it depends
on. The reference quantities do not depend on `xle` or `twist`. Set
`y_duplicated` here together with `surface_y_duplicated` on the VLM
discipline, so that the reference quantities describe the whole wing.
[Chord Optimization](../examples/chord-optimization.mdx) chains the two under
OpenMDAO.

## External coupling and examples

An external aeroelastic framework supplies deformed meshes and external loads,
receives a locally trimmed response, and converges structural and other feedback
connections using these explicit derivatives. External loads are fixed inside
each Zephyr solve. Loads depending on solved operating variables must be
connected through the external model and converged there. Angle of attack is
not an aircraft-attitude model for gravity.

The explicit mapping requires a nonsingular local trim Jacobian. Ineffective
controls, infeasible bounds, or branch changes can prevent a differentiable
local solution. Bound-active optimal control allocation is not provided.
The discipline's `panel_outputs` carry the strip loading and panel circulation
for post-processing, without derivatives. Distributed loads with derivatives, as
a load-transfer operator needs them, are the [`strip_loads`](#strip-loads)
outputs; the native strip-load APIs behind them are described in [Coupled
Interfaces](./coupled-interfaces.md).

Run the native example without transport:

```bash
cargo run --example mesh_trim
```

See [Mesh Trim](../examples/mesh-trim.md) for a walk-through, and
[Trimmed Sizing](../examples/philote-optimization.md) for the SciPy
driver.

For the explicit wire example, start a fresh VLM server and run this in another
terminal:

```bash
cargo run --features philote --example philote_trim_client
```

The client configures a deformed wing/tail trim, discovers solved variables,
requests functions and analytical gradients, and changes an external load.
The core `MeshTrimSolver` and `MeshTrimSolution::compute_partials` provide the
same mapping for native Rust optimizers without Philote dependencies.
