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

<Figure number={1} caption={<>The two disciplines are separate servers, and neither calls the other: the framework connects the mesh discipline's outputs to the VLM discipline's inputs. Each returns analytical partials with its outputs; what lies outside the aerodynamics stays in the framework.</>}>
    <PhiloteArchitectureFigure />
</Figure>

## Explicit servers

```bash
cargo run --features philote --example philote_mesh_server
cargo run --features philote --example philote_vlm_server
cargo run --features philote --example philote_aircraft_server
```

The first two chain: the mesh discipline turns a section parameterization into
the node mesh the VLM discipline takes. The third, described under
[Section-based aircraft](#section-based-aircraft), takes a whole AVL aircraft
instead. Everything up to that section is about the VLM discipline.

Configure surface names, dimensions, duplication, and controls before setup.
Per-surface lists accept JSON arrays or comma-separated strings. Controls use
material chordwise hinge coordinates, active span strips, and scalar radian
commands named `control_<name>`. The incoming mesh includes structural
deformation before the control normal rotations are applied.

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

Without trim, the VLM inputs are surface nodes, `reference_area`,
`reference_chord`, `reference_span`, `moment_ref_x/y/z`, `alpha`, `beta`, `mach`,
`dynamic_pressure`, normalized `roll_rate/pitch_rate/yaw_rate`, and each control
command. Its default outputs remain `CL,CD,CY,Cl,Cm,Cn`.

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
of that panel deflects, so the hinge derivative is piecewise smooth: where a
hinge sits exactly on a node row it is one-sided.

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

## Section-based aircraft

`AircraftDiscipline`, served by `philote_aircraft_server`, evaluates a whole
section-based aircraft. Its geometry comes from an AVL file, either a path the
server reads or the text itself:

```json
{"avl_file": "aircraft.avl", "outputs": "CL,CD,Cm,CDi,Ch_elevator"}
```
```json
{"avl_geometry": "<contents of an AVL file>", "analysis_mode": "half_wing"}
```

The paneling, controls, airfoils and mirroring are the file's own. Its inputs
are, for each surface, one value per section:

| Input | Units | Contents |
| --- | --- | --- |
| `<surface>_chord` | m | section chords |
| `<surface>_twist` | deg | section twists, in degrees like all geometry incidence |
| `<surface>_x_le`, `<surface>_y_le`, `<surface>_z_le` | m | section leading edges |

beside `alpha`, `beta`, `mach`, the normalized rates, `reference_area`,
`reference_chord`, `reference_span`, `moment_ref_x/y/z` and a `control_<name>`
command per control. `<surface>` is the surface's name with every character
other than a letter, a digit or an underscore replaced by an underscore. The
section inputs replace the file's values, so start a design from those.

`outputs` selects from the coefficients, the induced and far-field quantities
and `Ch_<control>`; the default is the six coefficients. Every output has an
analytical partial with respect to every input not listed in `fixed_inputs`,
from one adjoint solve per output. `analysis_mode`, `mirror_reuse` and
`symmetric_factorization` are those of [Selective
Analysis](./selective-analysis.md). An aircraft that declares an image plane
(`iYsym` or `iZsym`) is refused: mirror its surfaces with `YDUPLICATE`.

Run the native example without transport:

```bash
cargo run --example mesh_trim
```

See [Mesh Trim](../examples/mesh-trim.md) for a walk-through, and
[Philote Optimization](../examples/philote-optimization.md) for the SciPy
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
