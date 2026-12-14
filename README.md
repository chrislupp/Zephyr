<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/chrislupp/Zephyr/main/docs/static/img/logo/zephyr-logo-dark.svg">
    <img alt="Zephyr" width="360" src="https://raw.githubusercontent.com/chrislupp/Zephyr/main/docs/static/img/logo/zephyr-logo-light.svg">
  </picture>
</p>

# Zephyr VLM

Zephyr is a vortex lattice solver written in safe Rust. It computes
aerodynamic loads, stability and control derivatives, trim states and
rigid-body modes. Analytical gradients support design optimization and coupled
simulations. Zephyr reads AVL geometry and mass files and exports results to
VTK.

Install `zephyr-vlm` from crates.io and import it as `zephyr_vlm`. The Rust
API replaces the earlier C++ interface.

## Status

The test suite compares aerodynamic results with independent OptVL 2.1.1
reference cases for full and symmetric wings, a wing–tail configuration and a
680-panel uCRM wing. Legacy C++ fixtures remain useful for span geometry and
dynamics. Known errors in the original port limit their use for aerodynamic
loads.

Zephyr evaluates normalwash at the control points using every bound vortex.
For forces and moments, it evaluates velocity at the bound-vortex force points
and excludes each panel's own bound leg. The adjoint differentiates both
velocity operators.

Section models follow AVL's CSPACER and CLAF conventions. Direct meshes use
the supplied node positions, including twist, with bound vortices at quarter
chord and control points at three-quarter chord. The two representations can
produce different lattices for the same nominal wing.

The crate has no C, C++, or Python runtime dependency. Philote is optional.

## Units and axes

Zephyr uses double precision throughout. In its right-handed body frame, x
points aft, y to starboard and z up.

- Section twist and surface incidence are in **degrees**.
- Flight angles and control deflections are in **radians**, including when
  solved in trim. Their derivatives are per radian. Section twist derivatives
  are per degree.
- Length, area, mass, density, and dynamic pressure use a consistent unit
  system selected by the caller.
- Aerodynamic coefficients and normalized body rates are dimensionless.

## Add the crate

```bash
cargo add zephyr-vlm
```

For a minimal build without the default `vtk` feature:

```bash
cargo add zephyr-vlm --no-default-features
```

To follow unreleased work instead, depend on the repository:

```toml
[dependencies]
zephyr-vlm = { git = "https://github.com/chrislupp/Zephyr.git" }
```

The default `vtk` feature uses the pure-Rust `vtkio` crate. With
`default-features = false`, export functions return
`ZephyrError::FeatureDisabled`.

Enable `parallel` to distribute influence assembly and geometry reverse sweeps
across threads, including in Philote's selective half-wing analysis. Set
`RAYON_NUM_THREADS` before starting the process. Systems with fewer than 128
circulation unknowns run serially. LU factorization is always serial. Fixed
row groups and ordered accumulation keep the results independent of thread
count.

The following command starts a Philote server with ten threads.

```bash
RAYON_NUM_THREADS=10 cargo run --release --features philote,parallel \
  --example philote_vlm_server 127.0.0.1:50053
```

The optional `bora` feature adds `zephyr_vlm::viscous`. It evaluates strip
profile drag at the local lift coefficient using
[`bora-foil`](https://crates.io/crates/bora-foil), a Rust port of NeuralFoil.
`StripLoadAdjoint` propagates drag sensitivities to mesh nodes, flight angles,
controls, airspeed and Kulfan (CST) section weights.

## Basic analysis

```rust
use zephyr_vlm::aero::ForceCalculator;
use zephyr_vlm::core::{DEGREES_TO_RADIANS, Vec3};
use zephyr_vlm::geometry::{Aircraft, Section, Surface};
use zephyr_vlm::solver::{FlightCondition, VortexLatticeSolver};

let mut wing = Surface::new("Wing");
wing.set_chordwise_panel_count(4);
wing.set_spanwise_panel_count(16);
wing.add_section(Section::new(Vec3::new(0.0, -5.0, 0.0), 1.0, 0.0));
wing.add_section(Section::new(Vec3::new(0.0,  5.0, 0.0), 1.0, 0.0));

let mut aircraft = Aircraft::new("Rectangular wing");
aircraft.set_reference_area(10.0);
aircraft.set_reference_chord(1.0);
aircraft.set_reference_span(10.0);
aircraft.set_moment_reference_point(Vec3::new(0.25, 0.0, 0.0));
aircraft.add_surface(wing);

let condition = FlightCondition {
    alpha: 5.0 * DEGREES_TO_RADIANS,
    ..FlightCondition::default()
};
let mut solver = VortexLatticeSolver::new();
solver.set_aircraft(&aircraft)?;
let solution = solver.solve(&condition)?;
let results = ForceCalculator::new().compute_for_aircraft(
    &aircraft,
    solver.mesh(),
    &solution,
    &condition,
);

assert!(results.is_valid);
assert!(results.coefficients.lift > 0.0);
# Ok::<(), zephyr_vlm::ZephyrError>(())
```

## Controls in external optimizations and coupled simulations

Add `MeshControlSurface` definitions to a `SurfaceMesh`. Supply the
structurally deformed mesh **before control actuation** and set the
deflections in radians in `FlightCondition::control_deflections`. Zephyr
rotates the panel normals while leaving the nodes and wake fixed. If the mesh
already includes a physical deflection, omit that command to avoid applying it
twice.

```rust
use zephyr_vlm::geometry::MeshControlSurface;

// For a 4 x 6 panel mesh: strips 1 through 5, hinge at chordwise node row 3.
let flap = MeshControlSurface::trailing_edge("flap", 1..6, vec![3.0; 7]);
// wing.controls.push(flap);
```

Specify the hinge in **material mesh coordinates**. The leading edge is `0`,
the trailing edge is `nx` and `i + f` interpolates between node rows `i` and
`i + 1`. Provide `ny + 1` coordinates, including inactive stations. The hinge
follows the mesh as it bends and twists.

Zephyr averages the panel overlap at the two span stations. Align panel edges
with the hinge where practical. Mesh derivatives hold the hinge coordinates
and active span interval fixed. To differentiate the hinge line or gain, use
`Input::ControlHinge` and `Input::ControlGain` or Philote's
`control_geometry_inputs`. Span limits remain fixed. Request hinge moments
with `Output::HingeMoment` or `Ch_<control>`.

`gain` sets rotation per unit command, positive by the right-hand rule about
the hinge from station `j` to `j + 1`. On a mirrored mesh, set
`duplicate_sign` to +1 for symmetric deflection or −1 for antisymmetric
deflection. Set `leading_edge = true` for panels ahead of the hinge.

Controls with the same name share a command across surfaces. Use separate
meshes and names for independent left and right commands. Multiple definitions
can mix flap and aileron commands. Zephyr applies commands in flight-condition
order, then in definition order on each panel. Keep both orders fixed during
optimization.

Omitted commands default to zero. Unknown names return an error. For repeated
names, a named derivative varies all matching entries together. For an omitted
command, the derivative uses a zero command appended to the list.

- `GradientCalculator::compute_control_gradients` returns derivatives per radian
  for all named commands, honoring `OutputSelection`, including near-field and
  Trefftz induced drag.
- `compute_mesh_node_gradients` and section-geometry gradients support nonzero
  control deflections. Mesh gradients include the changing hinge direction.
- `StripLoadAdjoint::control_cotangents` differentiates arbitrary functionals of
  distributed strip forces and moments. Its `mesh_node_cotangents` and
  `flight_condition_cotangents` also work with active controls. Load seeds use
  the existing raw Kutta–Joukowski resultant convention: multiply seeds by
  dynamic pressure when differentiating dimensional loads. Moment points are
  held fixed; callers must differentiate their motion separately.

The external application handles structural equilibrium, load transfer, and
total coupled derivatives. It can supply trim commands or use the optional
internal trim solve below. Geometry/strip
adjoints still require explicit mesh duplication rather than symmetry planes,
and do not support section drag polars. This remains a quasi-steady VLM normal
rotation model, not a separated-flow or unsteady control model.

Run the complete native example with `cargo run --example control_surfaces`.

With the `philote` feature, the VLM discipline accepts a `controls` option as a
JSON array (or a JSON-encoded string over the wire):

```json
[
  {"surface": "Wing", "name": "flap", "span_start": 1, "span_end": 6,
   "hinge": 3.0, "gain": 1.0, "duplicate_sign": 1.0}
]
```

`hinge` accepts a scalar or an array of `ny + 1` coordinates. `leading_edge`
defaults to false. Set the surface names and dimensions in the same options
request.

Each unique name adds a scalar input `control_<name>` in radians. Philote
applies the commands alphabetically. Supply every command on each evaluation,
including zero deflections. The solution cache includes the command values.

Both the standard and selective interfaces provide analytical control
derivatives. Listing a command in `fixed_inputs` suppresses its partials while
preserving the deflection and its effect on mesh derivatives. Native callers
can populate `SurfaceOption::controls` directly.

The [MDO integration guide](docs/docs/guide/mdo-integration.md) covers
dimensional loads, induced drag, hinge moments, strip and panel data, image
planes, stability derivatives and dynamic modes. It also explains how to
request individual derivative pairs with `declared_partials`.

## Optional trim in the explicit Philote discipline

Set `trim` before setup to solve for selected angles, body rates or control
commands inside `VlmDiscipline`. Each solved variable becomes an output. The
remaining operating variables stay inputs.

The discipline retains its explicit interface. All declared gradients include
the response of the converged trim to changes in mesh nodes, targets, external
loads, dynamic pressure and prescribed commands. Trim is disabled by default.

```json
{"trim": {
  "enabled": true,
  "variables": ["alpha", "control_elevator"],
  "balances": [{"quantity": "Fz", "scale": 1000.0},
               {"quantity": "My", "scale": 1000.0}],
  "initial_guess": {"alpha": 0.03, "control_elevator": 0.0},
  "bounds": {"alpha": [-0.3, 0.3], "control_elevator": [-0.4, 0.4]}
}}
```

For dimensional balances, supply `external_Fx`, `external_Fy`, `external_Fz`,
`external_Mx`, `external_My`, and `external_Mz`, plus the declared balance target
inputs (by default `trim_target_Fz` and `trim_target_My` in this example).
The residual is aerodynamic load plus prescribed external load minus target.
This example enforces vertical-force and pitching-moment equilibrium only.
Coefficient targets such as `CL` and `Cm` also work and require no external loads.

`outputs` can select `CL,CD,CY,Cl,Cm,Cn` and dimensional `Fx,Fy,Fz,Mx,My,Mz`.
Forces use the mesh/body coordinate axes: x has positive drag and z has positive
lift at zero angle of attack. Dimensional moments follow the right-hand rule
about the configured reference point; Mx/Mz remove the conventional Cl/Cn sign
flips. External loads must use the same axes and reference point.

For a native Rust example with a deformed wing and tail, run `cargo run
--example mesh_trim`. To run the same case over gRPC, start `cargo run
--features philote --example philote_vlm_server`, then run `cargo run
--features philote --example philote_trim_client` in a second terminal. See
[MDO integration](docs/docs/guide/mdo-integration.md) for control mixers,
numerical options, derivatives and external coupling.

The SciPy SLSQP example varies wing semispan and tail chord within prescribed
bounds to minimize near-field drag plus an area penalty representing profile
drag. At each evaluation, Zephyr solves `Fz + external_Fz = 0` and `My = 0`
for angle of attack and elevator deflection. The design gradient includes
changes in weight, deformed node positions and reference dimensions.

Start a fresh server:

```bash
cargo run --release --features philote --example philote_vlm_server
```

Run the Python driver in another terminal.

```bash
pip install philote-mdo numpy scipy
python examples/trim_optimization.py
```

The driver checks objective and trim-state gradients against perturbed
solutions at the initial and final designs. It verifies optimizer success,
objective improvement and trim convergence at every evaluation, then writes
the iteration history and gradient checks to JSON.

The [recorded run](examples/trim_optimization_results.json) reduced the
objective from 32.481917 to 27.833541 N in seven iterations. Maximum residuals
were 6.82e-13 N in vertical force and 2.35e-13 N·m in pitching moment. The
model prescribes deformation and centre of gravity and enforces only these two
balances.

## AVL and mass files

`AvlReader::read_path` and `AvlReader::read_str` load AVL geometry. Relative
`AFILE` paths are resolved from the geometry file. `MassReader` provides the
corresponding path and string APIs for AVL mass files. Parse errors retain the
source name, line, and active keyword.

```rust,no_run
use zephyr_vlm::io::{AvlReader, MassReader};

let aircraft = AvlReader::new().read_path("aircraft.avl")?;
let mass = MassReader::read_path("aircraft.mass")?;
# let _ = (aircraft, mass);
# Ok::<(), zephyr_vlm::ZephyrError>(())
```

## Analytical gradients

The adjoint calculation includes both the implicit circulation response and
the explicit fixed-circulation force response. Flight angles, rates, and Mach
use analytical derivatives; section and mesh-node gradients reuse one primal
solve and cached batched transpose solves. Objectives use `AeroOutput` instead
of integer selectors.

```rust,no_run
use zephyr_vlm::gradients::{AeroOutput, TotalDerivative};
use zephyr_vlm::solver::{FlightCondition, VortexLatticeSolver};
# use zephyr_vlm::geometry::Aircraft;
# fn evaluate(aircraft: &Aircraft) -> zephyr_vlm::Result<()> {

let condition = FlightCondition::default();
let mut solver = VortexLatticeSolver::new();
solver.set_aircraft(aircraft)?;
solver.solve(&condition)?;
let lift = TotalDerivative::compute(&solver, &condition, AeroOutput::Lift)?;
println!("dCL/dalpha = {}", lift.by_alpha);
# Ok(())
# }
```

## Shape optimization in OpenMDAO

`examples/chord_optimization.py` minimizes Trefftz-plane induced drag at fixed
lift and planform area. Starting from a rectangular wing, IPOPT varies six
B-spline control points for the chord distribution and the angle of attack.
The optimized planform approaches the ellipse predicted by lifting-line
theory.

OpenMDAO's pyOptSparse driver runs IPOPT. Two Zephyr disciplines supply the
analysis over gRPC. `MeshDiscipline` maps section parameters to a structured
mesh and reference quantities. `VlmDiscipline` uses that mesh and the flight
condition to compute `CL` and `CDi`. OpenMDAO combines the analytical partials
from both disciplines to obtain the total derivatives.

```bash
cargo run --release --features philote --example philote_mesh_server
cargo run --release --features philote --example philote_vlm_server
pip install openmdao philote-mdo pyoptsparse numpy scipy
python examples/chord_optimization.py
```

Pass `--check-partials` to compare the total derivatives across both
disciplines against finite differences of the same chain before optimizing.

In the [recorded run](examples/chord_optimization_results.json), induced drag
fell 4.06 % in 29 IPOPT iterations at constant lift and area. Both constraints
were satisfied to machine precision. The computed drag was 2.1 % below the
lifting-line minimum because of Trefftz-plane discretization error. The [chord
optimization example](docs/docs/examples/chord-optimization.mdx) explains the
error and plots the planform and convergence history.

## Selective outputs and half-wing analysis

Use `analysis::Analysis` to request individual outputs and derivatives. It
skips unnecessary force calculations, Trefftz interactions, detail arrays and
derivative stages. The default mode solves the full geometry. For a symmetric
model, `SolverMode::HalfWing` solves one semispan while accounting for the
reflected sources. `MeshTrimSolver::solve_selective` supports longitudinal
trim on the same reduced system.

See [the selective analysis guide](docs/docs/guide/selective-analysis.md) for the request API,
symmetry restrictions, reference conventions, caching, and Philote options. Run
`cargo run --release --example selective_analysis` for a working example.

## VTK visualization

The visualization module writes surface meshes (`.vtu`) and spanwise loads,
wakes, and velocity fields (`.vtp`) in XML ASCII or binary form. Each export is
written to a temporary sibling and renamed only after serialization succeeds,
so failed exports do not leave a partial result.

## Development

Rust 1.93.1 is pinned in `rust-toolchain.toml`.

```text
cargo test --all-features
cargo test --no-default-features
cargo fmt --check
cargo clippy --all-targets --all-features -- -D warnings
RUSTDOCFLAGS="-D warnings" cargo doc --all-features --no-deps
```

The repository includes Rust and Python examples, Criterion benchmarks,
regression fixtures and a manifest linking the original non-Philote CTest
cases to their Rust counterparts.

## Origins

Zephyr began as a C++ port of [OptVL](https://github.com/joanibal/optvl), Josh
Anibal's library adaptation of
[AVL](https://web.mit.edu/drela/Public/web/avl/), the vortex lattice program
by Mark Drela and Harold Youngren. The Rust implementation retains AVL's
geometry and mass file formats and conventions. It replaces OptVL's
automatically differentiated routines with hand-derived analytical adjoints.

## License

Zephyr is licensed under GPL-3.0-or-later. See the repository's `LICENSE`
file.

## Public release

This work has been cleared for public release, distribution unlimited, case
number: AFRL-2026-2198.

The views expressed are those of the authors and do not reflect the official
guidance or position of the United States Government, the Department of
Defense or of the United States Air Force.

Statement from DoD: The Appearance of external hyperlinks does not constitute
endorsement by the United States Department of Defense (DoD) of the linked
websites, of the information, products, or services contained therein. The
DoD does not exercise any editorial, security, or other control over the
information you may find at these locations.
