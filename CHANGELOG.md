# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

## [0.9.0] - 2026-12-17

### Added

- Docker images for the Philote VLM and mesh servers. GitHub Actions tests
  both on Linux AMD64 and ARM64 and publishes them to Docker Hub as
  `chrislupp/zephyr` and `chrislupp/zephyr-mesh`. The VLM image includes
  parallel execution and Bora profile drag. Local builds can omit Bora
  with `--build-arg BORA=false`.
- Trim runs in half-wing mode. `MeshTrimSolver::solve_selective` converges
  the same Newton iteration on the selective `Analysis` in a `SolverMode`, so
  `SolverMode::HalfWing` trims a symmetric aircraft on one semispan, and
  returns a `SelectiveTrimSolution` whose `compute_partials` gives the same
  trimmed totals as `MeshTrimSolution`. A half-wing trim solves for `alpha`,
  `pitch_rate` and symmetric controls and balances `CL`, `CD`, `Cm`, `Fx`,
  `Fz` or `My`; a lateral state, an antisymmetric control or a lateral
  balance is an `InvalidTrim` error.
- The VLM Philote discipline's `trim` option combines with the `analysis_*`
  options, which setup used to refuse. The trim then runs on the selective
  analysis, on one semispan with `analysis_mode` `half_wing`. The solved
  states are outputs beside the selected ones, `analysis_gradients` may name
  a solved state as an output and a balance target or external load as an
  input, and each declared partial is a total through the trim.
  `panel_outputs`, hinge moments and control-geometry inputs work there too.
- `Analysis` differentiates with respect to mesh nodes and section variables
  with controls deflected, in full and half-wing mode. The request was
  previously rejected whenever the flight condition listed a control, even at
  zero deflection. The derivatives include the hinge axes that move with the
  geometry, and for the six near-field coefficients they agree with
  `GradientCalculator`, which already carried them.
- The VLM Philote discipline's selective `analysis_*` options accept
  `controls`. Each control is a `control_<name>` input in radians there as on
  the ordinary path, `analysis_gradients` accepts those names, and mesh-node
  partials hold with the controls deflected. Far-field induced drag and span
  efficiency are thereby available, with exact partials, on a mesh that has a
  flap. In `half_wing` mode an antisymmetric control must stay at zero.
- The discipline's `outputs` option accepts the induced and far-field
  quantities `CDi_near`, `CDv`, `CL_far`, `CY_far`, `CDi` and `e` next to the
  coefficients and dimensional resultants. They have analytical partials with
  respect to every input, are evaluated on the state already solved for the
  other outputs, and combine with `trim`, `fixed_inputs` and `panel_outputs`;
  under trim their partials include the converged trim response. A trimmed
  Trefftz-plane induced drag can therefore be an objective.
- `roll_rate`, `pitch_rate` and `yaw_rate` are trim variables of
  `MeshTrimProblem`, and of the discipline's `trim` option, where a solved rate
  becomes an output like a solved angle. Its sensitivities are analytical.

- Hinge moments. `Output::HingeMoment(k)` is the hinge-moment coefficient of
  the `k`-th control name (`Analysis::control_names` lists them in that
  order), referenced to `q S c`: the generalized force conjugate to the
  control's command, summed over every surface carrying the name. It has
  analytical derivatives with respect to every input, in full and half-wing
  mode, for direct meshes and section-based aircraft. The VLM Philote
  discipline exposes it as the outputs `Ch_<control>` and, dimensional,
  `hinge_moment_<control>`, on the ordinary path, through trim and on the
  selective path.
- A mesh control's own definition is differentiable. `Input::ControlGain` and
  `Input::ControlHinge` are the gain and the hinge line of one control of a
  direct-mesh surface; the hinge gradient arrives as the new
  `GradientValue::Values`, one entry per spanwise node. Where a hinge sits
  exactly on a node row it is the one-sided derivative toward the panels the
  control deflects: the hinge moving aft for a trailing-edge control and
  forward for a leading-edge one. The discipline's
  `control_geometry_inputs` option makes them the inputs
  `<surface>_<control>_gain` and `<surface>_<control>_hinge`, with analytical
  partials of every output on every path.
- `StripLoadAdjoint::strip_loads` returns the strip forces and moments its
  cotangents differentiate; `operating_cotangents` gives every functional's
  derivative with respect to the angles, the Mach number, the rates, the
  reference point and each control from one batched solve
  (`StripLoadOperatingDerivatives`); and `mesh_control_cotangents` gives the
  derivatives with respect to each mesh control's gain and hinge line
  (`MeshControlCotangent`).
- The VLM Philote discipline has a `strip_loads` option: per surface, the
  resultant force on each spanwise strip and its moment about the strip's
  quarter chord, as the array outputs `<surface>_strip_force` and
  `<surface>_strip_moment` (and `<surface>_mirror_...` for the mirrored half
  of a duplicated surface). They have analytical partials with respect to
  every input, node arrays included, and through an internal trim. Distributed
  loads therefore now travel through Philote.
- With the crate's `bora` feature, the discipline's `profile_drag` option
  attaches Bora's lift-matched profile drag to those strips. The strip arrays
  include it, the new output `CDp` is its total, and `airspeed` and
  `kinematic_viscosity` become inputs, all with analytical partials.
- The discipline takes image planes: `y_symmetry` and `z_symmetry`, with
  `y_symmetry_plane` and `z_symmetry_plane`. A symmetric `y` image stands in
  for a mirrored half and a symmetric `z` image is a ground plane. Partials
  with respect to the operating condition, the reference quantities and the
  controls are exact, through trim as well; node arrays must be listed in
  `fixed_inputs`, because the geometry adjoints do not represent an image.
- The discipline has `stability_outputs` and `dynamic_modes` options. The
  first adds the stability derivatives by angle, rate and control, the neutral
  point and the static margin; the second the eigenvalues of the longitudinal
  and lateral systems, from added mass, inertia, density, gravity and attitude
  inputs. Both follow the trimmed state and declare no partials.
- The discipline has a `declared_partials` option naming the only
  output/input pairs to declare and return on the ordinary path, trim
  included. An input no pair names is treated as fixed.
- The VLM Philote discipline has a `panel_outputs` option. When set, it adds
  four arrays per surface to the outputs: `<surface>_circulation`, the panel
  circulation in the order of the surface's nodes;
  `<surface>_induced_velocity`, the induced velocity at each panel's bound
  vortex; `<surface>_span_loading`, the strip normal loading `c c_n`; and
  `<surface>_coefficients`, the surface's own six coefficients. They describe
  the converged state, trimmed or not, and declare no partials. The option is
  off by default and also works with the `analysis_*` options, half-wing mode
  included.
- Every example now has a Python script that solves the same case through the
  Philote VLM discipline: `basic_analysis.py`, `trim_flight.py`,
  `stability_analysis.py`, `vtk_visualization.py`, `control_surfaces.py`,
  `mesh_trim.py` and `selective_analysis.py`, alongside the Rust programs. The
  published crate now carries every Python example.

### Changed

- Rust builds now enable `bora` alongside `vtk` by default. Profile drag
  still runs only when requested. To keep VTK export and omit Bora's
  model weights and HDF5 reader, use `--no-default-features --features vtk`.
- The documentation now uses Philote as the project name. The package name
  remains `philote-mdo`.
- Installation runs the Docker images of the current minor release series and
  clones the release tag, where it used the `next` images and the `develop`
  branch. The release workflow keeps both on the release being made. Its
  dependency for following unreleased work now names `develop`; without a
  branch it resolved to the latest release.
- The crate's page on crates.io links to the documentation site, and docs.rs
  builds the API reference with every feature enabled, so the Philote
  disciplines and the `parallel` and `geometry-products` APIs appear there.
- `CONTRIBUTING.md` says where pull requests go, which checks to run, and how
  the changelog, the documentation and releases are handled.
- The VLM Philote discipline's options are incremental: one omitted from a
  request keeps its value. Previously a request without the surface options
  reset every surface to an unnamed 1-by-1 panel and dropped every declared
  control, while `outputs`, `trim` and the solver settings persisted.
  `controls`, when sent, replaces the declared controls. A different number of
  surfaces still starts the surface configuration over. As a consequence, a
  request that sets panel counts without `surface_names` keeps the configured
  surface name (`Wing` by default) instead of renaming it `surface_0`, and
  `surface_names` alone now sets the surface count.
- Both Philote disciplines reject what they used to accept silently: an
  unknown option name, a boolean that is not clearly one (`"ture"` was read as
  `false`), a count that is not a whole number, a zero panel count (the mesh
  discipline clamped it to one), and a per-surface list with more entries than
  surfaces. A rejected request now leaves the configuration untouched instead
  of partly applied.
- `GradientValue` has a third variant, `Values`, so a `match` on it must
  cover it.
- `Analysis` refuses a section-based aircraft that declares an image plane
  (AVL's `iYsym` or `iZsym`). Its operators never assembled the image, so it
  used to return the loads of the lattice without it; mirror the surfaces
  with `YDUPLICATE`, or use `VortexLatticeSolver`, which does assemble images.
- A name in `analysis_gradients` that matches no input is reported at setup
  instead of when the option is set, so the option can precede the surfaces
  and controls it names.
- The documentation leads with Python. Every example page, the Quick Start and
  Installation show the Python script, driving the Philote discipline, by
  default, with the Rust program a tab away; the tab chosen is remembered from
  page to page. Installation gains a section on building the discipline server
  and installing the Python client.
- `examples/trim_optimization.py` talks to the VLM discipline server directly
  through the Philote Python client. The `philote_trim_optimization` example,
  the Rust bridge it used to send each design through, is removed. The
  optimization itself is unchanged, and the recorded results are regenerated.
- The basic analysis, trim flight, stability analysis and VTK visualization
  examples now use uniform panel spacing, so that the Rust programs and the
  Python scripts solve the same lattice and print the same numbers. Their
  results, and the documentation figures drawn from them, change accordingly.
- The control surfaces example reports the flap's hinge moment and its
  derivatives with respect to the flap and the angle of attack, in both
  languages. `examples/stability_analysis.py` requests `stability_outputs` and
  `dynamic_modes`, and prints the linearized derivatives and the longitudinal
  eigenvalues the Rust program prints; it now sets the dynamic pressure of
  50 m/s at sea level, which leaves its coefficients unchanged.
- The guides follow what the discipline exposes. MDO Integration has a table
  of every option of both disciplines, the fields of a control, the node
  layout, and a section on the mesh discipline. Control Surfaces documents
  hinge moments and the derivatives with respect to a control's hinge line and
  gain, and Loads, Stability and Control Derivatives and Dynamic Modes each
  say how to get their results through Philote. The Control Surfaces, Stability
  Modes, Mesh Trim and Selective Analysis example pages cover hinge moments,
  strip loads, mode eigenvalues and half-wing trim.

- The documentation start page loads the same composition at every screen
  size. The uCRM render is now placed and sized from the content column
  instead of the viewport, so it no longer balloons and crops on very wide
  screens or shifts between three unrelated layouts as the window narrows.
  The case caption, the lift and induced-drag readouts and the panel-loading
  colour bar are gone from it.
- The start page's capability row is rewritten around speed, exact gradients
  and verification. Its third visual is now the uCRM wing's spanwise loading
  from Zephyr with AVL's values on it, in place of the list of fixture names,
  and the cards no longer carry links.
- The captions under the start page's three capability visuals are gone;
  each card now goes straight from its visual to its name.
- The documentation footer links to the Copyright and License page from every
  page, after the copyright line. The start page no longer ends with its own
  licence and public-release line.
- Every example page in the documentation now has figures of the problem it
  solves and the results it gets: lattices and meshes in plan view, lift
  curves and polars, spanwise loadings, trim solutions, eigenvalues, adjoint
  cotangents, work counters and optimization histories. The Getting Started
  and Guide pages gain diagrams of axes, panels, data flow and solver stages,
  and measured plots where a page makes a quantitative claim. The figures are
  inline SVG components that follow the site theme, and every plotted number
  comes from the solver through `docs/figure-data`, a small program outside
  the published crate that rebuilds each page's case and exports its data.
- The Performance guide page is now titled Tuning Performance.
- The Philote Optimization example page is now titled Trimmed Sizing, after
  the problem it solves. Its address is unchanged.
- The Chord Optimization and Trimmed Sizing example pages show their
  models as N2 diagrams in place of the box-and-arrow flow figures. Hovering
  over, focusing or tapping a coupling lists the variables it carries. The
  diagrams are [Prelude](https://chrislupp.github.io/Prelude/) files in
  `docs/src/data/n2/`, drawn with `mdo-n2`; `npm run n2` in `docs/` renders
  them.
- The README now links to the quick start, API reference and Philote guide.
  The documentation covers setup, units, solver reuse, mesh convergence and
  the distinction between stability derivatives and optimization gradients.
- Every figure caption in the docs is rewritten to state the case shown and
  its result, without instructions on how to read the figure.
- The documentation build now requires Node.js 22.22.2 or later on the 22.x
  line, 24.15 or later on the 24.x line, or 26 and later, and CI builds the
  site on Node.js 24. `jsdom`, which renders the N2 diagrams, moved to 31.

### Fixed

- Moving the reference point on a `VortexLatticeSolver` invalidates the
  solution and its derivatives until the next solve. Previously, a body
  rate could leave circulation from the old point marked valid. The solver
  keeps the influence matrix and its factorization for reuse.
- The Trim Flight example's horizontal tail was one tapered section run from
  a 0.6 m chord at one tip to 0.4 m at the other, an asymmetric tail where a
  root-to-tip taper was meant. The Rust example, the Python script and the
  figure case now taper it from a 0.6 m root to 0.4 m at each tip: the
  trimmed alpha moves from 5.9582° to 5.9525°, and with the elevator from
  6.3285° and −6.2680° to 6.3284° and −6.3112°.
- The VTK Visualization page no longer suggests colouring the surface mesh by
  its `Cp` array, which is currently always zero; it says so, and its figure
  uses `Circulation`.
- The Dynamic Modes guide quotes the short-period eigenvalue the stability
  example prints, −0.721 ± 1.115i, instead of a value from an earlier lattice.
- The Stability Modes example page says that its moment reference sits just
  behind the neutral point, so the wing it analyses is slightly unstable in
  pitch, rather than implying a positive static margin.

### Security

- Updated the documentation build to use a patched `css-what`.
- Updated `h2`, `serde_json`, `tokio` and `rustix` to patched releases.
- The VTK exporter now writes binary arrays directly, removing the vulnerable
  `quick-xml` and `lz4_flex` dependencies pulled in by `vtkio`. It also refuses
  to overwrite an existing file or follow a link at its temporary path.

## [0.8.0] - 2026-12-06

### Added

- `VortexLatticeSolver::solution_condition` returns the `FlightCondition` the
  current solution was solved at, and `None` once anything invalidates the
  solution (a new aircraft or mesh, a mesh mutation, a symmetry or
  factorization setting). A caller holding only the solver no longer has to
  carry the condition alongside it to call the gradient entry points that
  check it.
- `gradients::horseshoe_velocity_core_derivative`, the analytical derivative of
  the regularized Biot–Savart kernel with respect to the Leishman core radius.
  The mesh-node gradients already use it internally to follow the radius's
  dependence on panel width and strip chord; it is now public alongside
  `horseshoe_velocity_pg_derivative` for objectives built from the kernels.

## [0.7.0] - 2026-12-04

### Fixed

- Far-field (Trefftz-plane) induced drag of mirrored surfaces. The Trefftz sum
  applied its cross-surface vortex core between a `y_duplicated` surface and
  its own mirror image, because the image is a separate surface. Near the root
  the core, at least 1% of the chord, grows relative to the strip width as the
  lattice is refined, so `FarFieldInducedDrag` drifted upwards with spanwise
  refinement: 0.00629 against AVL's 0.00572 for a swept tapered wing on 16 x 128
  panels per semispan. The core is now keyed on the component, as in the
  influence builder and AVL's `TPFORC`, so a surface and its mirror image
  interact without one, and the result matches OptVL's `CDff` to 1 part in
  10^7. This applies to `ForceCalculator`, `Analysis` in both full and
  half-wing mode, and every far-field gradient. Distinct surfaces given the
  same `component_index` now also interact without a Trefftz core. Span
  efficiency changes with the drag.

### Added

- A Verification & Validation section in the documentation with a
  performance benchmark: run times of function evaluations and gradients for
  AVL, OptVL, OpenAeroStruct, VortexLattice.jl, VSPAERO, DUST and Zephyr on one
  wing at lattice sizes from 64 to 8192 panels. The harness, inputs and raw
  timings are in `benchmarks/solver-comparison`.
- `gradients::trefftz_geometry_vjp`, the transpose of `trefftz_geometry_jvp`.
  For a weighted sum of far-field lift, side force and induced drag at fixed
  circulation, it returns the cotangents of every trailing-edge bound-vortex
  endpoint and strip chord in one call, as a `TrefftzGeometryCotangent`. The
  forward product needs one call per direction. The mesh-node induced-drag
  gradient now runs on the same sweep, so the two cannot drift apart.
- An opt-in `bora` feature, off by default, with lift-matched strip profile
  drag from the [`bora-foil`](https://crates.io/crates/bora-foil) crate, a port
  of NeuralFoil with analytic gradients. `viscous::ProfileDrag` reads each
  strip's section drag at the incidence that reproduces its own lift
  coefficient, so lift is not counted twice, and acts at the physical quarter
  chord over the strip area. `LiftMapping::Linear` inverts a straight lift line
  instead, so an aircraft lift limit can be imposed independently of
  NeuralFoil. Unreachable lift and low-confidence predictions are errors; this
  is an attached-flow correction, not a stall model.
  `StripLoadAdjoint::with_profiles` attaches the drag to the strip-load adjoint,
  and its node, flight-angle, control and moment-point pullbacks then include
  it; `profile_cotangents` returns the airspeed, viscosity and Kulfan (CST)
  weight cotangents. `viscous::strip_corners` gives each strip's corners,
  `y_duplicated` halves included.

## [0.6.0] - 2026-11-29

### Added

- An opt-in `geometry-products` feature, off by default, with forward and
  reverse products of the aerodynamics with mesh-node directions for coupled
  aeroelastic Jacobians. `gradients::MeshLinearization::strip_load_jvp` returns
  every strip's force and moment tangent along a few node directions from one
  batched tangent solve on the primal factorization, optionally with moment
  points that move with the structure; it is the transpose of
  `StripLoadAdjoint`. `MeshLinearization::jvp` and `vjp` give directional
  derivatives and weighted node cotangents of the coefficients, and
  `StripLoadAdjoint::moment_point_cotangents` the cotangents of the strip
  moment points. Without the feature the public API is unchanged.
- `analysis::Analysis`, `AnalysisRequest` and `AnalysisResult` for selecting
  individual aerodynamic outputs, derivative pairs and optional circulation,
  induced-velocity and surface-load arrays. Requests reuse cached operators,
  factorizations, loads and adjoints; omitted quantities are absent from the
  result. `Work` reports the operations and operator storage used by each call.
- `SolverMode::HalfWing` solves only the original semispan and includes its
  reflected influence, retaining full-aircraft coefficient normalization and
  folding geometry derivatives onto the supplied inputs. Requested detail arrays
  expand to the full wing. It requires surfaces duplicated about `y = 0` and
  symmetric flight conditions and controls; unsupported cases return an error.
  Full geometry remains the default. A native example and selective-analysis
  guide demonstrate the API.
- Philote `VlmDiscipline` options `analysis_outputs`, `analysis_gradients` and
  `analysis_mode` expose selective requests and half-wing symmetry. The discipline
  declares the selected outputs and derivative pairs and reuses the primal
  analysis when computing partials at the same mesh and flight condition. These
  options select their own outputs and partials and cannot be combined with the
  `trim`, `outputs`, `fixed_inputs` or `controls` options.
- The public release statement (case number AFRL-2026-2198) and the
  accompanying DoD disclaimers, in the README and in the header of every Rust
  and Python source file. Source headers now also carry the GPL notice, which
  only `src/lib.rs` had before.
- A logo: a Z whose diagonal is a swept vortex lattice, each panel filled
  with Zephyr's own solution of that shape, between two thin swept bars. It
  replaces the favicon and the navbar's colour chip, heads the README, and is
  the rustdoc logo. `docs/scripts/render_logo.py` regenerates every variant
  (mark, icon cut, one-colour, lockups, favicon and app icons) and records
  how the panel loads were solved.
- An "Origins" section in the README and on the documentation's Copyright and
  License page. It credits AVL and OptVL: Zephyr started as an AVL port that
  took OptVL's pared-down library structure as its starting point.
- A shape-optimization example, `examples/chord_optimization.py`. It minimizes
  far-field induced drag over the section chords of a rectangular wing at fixed
  lift and planform area, using IPOPT through OpenMDAO against the `philote`
  feature's mesh and VLM disciplines over gRPC. The chord distribution is
  driven by a B-spline rather than one variable per station, which keeps the
  optimizer out of the sawtooth directions a per-station parameterization
  leaves open. Both report analytical
  partials, so OpenMDAO assembles the total derivatives across the two by the
  chain rule and nothing is finite-differenced; `--check-partials` compares
  them with finite differences of the same chain. The wing converges to the
  elliptical planform, and the recorded run is committed at
  `examples/chord_optimization_results.json` and plotted on the Chord
  Optimization documentation sheet.
- A Copyright and License sheet in the documentation site, outside the
  versioned docs so it applies to every version and listed in the rail of
  every page. It carries the copyright, the GPL-3.0-or-later terms, and the
  public release and distribution statement. The site footer is now the
  copyright line alone, with no link columns and no clearance line.
- `GradientCalculator::mesh_node_gradients_from` and
  `flight_condition_gradients_from` reuse a solver's existing solution. The
  Philote derivative path reuses its solved state the same way.
- `VortexLatticeSolver::control_velocity_matrix` exposes the velocity influence
  at boundary-condition control points, separately from the bound-force operator
  returned by `velocity_matrix`.
- Independent OptVL 2.1.1 reference fixtures and a regeneration script, covering
  lattice coordinates, circulation, lift, drag, pitch and alpha derivatives.
  Cases include cosine and negative-sine spacing, nonuniform CLAF, wing–tail
  interference, and 40-/680-panel symmetric uCRM wings. Matching section cases
  agree within 2e-8 for coefficients/circulation and 2e-7 for alpha derivatives.
- Optional internal trim in the explicit Philote VLM discipline and a
  transport-independent `MeshTrimSolver`: selected operating-variable outputs,
  dimensional force/moment balances or coefficient targets, linked controls,
  scaled damped Newton with bounds and conditioning diagnostics, and exact
  direct/adjoint sensitivities through the converged trim solution.
- A runnable SciPy sizing optimization through explicit Philote RPCs, with
  analytical gradients through internal trim, independent gradient checks,
  and a recorded optimization maintaining Fz/My equilibrium at every evaluation.
- Dimensional Philote body resultants `Fx,Fy,Fz,Mx,My,Mz`, including analytical
  scaling and frame-conversion partials; native and explicit-client trim examples.
- `MeshControlSurface` definitions on structured meshes: material hinge
  coordinates, span intervals, leading/trailing-edge coverage, gains and mirrored
  signs. Hinges follow the incoming deformed mesh; commands rotate normals.
- Analytical `GradientCalculator::compute_control_gradients` for coefficients
  and induced drag, and `StripLoadAdjoint::control_cotangents` for distributed
  force/moment functionals. External applications own coupled solves and can
  supply commands directly or use internal trim.
- Philote `controls` metadata and per-command `control_<name>` inputs with exact
  partials, cache invalidation and `fixed_inputs` support; native usage example
  and independent re-solve checks for controls and deformed geometry.
- Philote `VlmDiscipline` declares a `consistent_forces` option for clients
  written against the unreleased opt-in force convention.
  Forces always use the bound-center convention described under Fixed, so the
  option accepts only `true`, which is the default and changes nothing; `false`
  is rejected because the legacy v0.2 force convention was removed. There is no
  corresponding `MeshInput` field.
- Batched strip-adjoint calculation of the six mesh-node coefficient gradients
  when Trefftz induced drag is not requested. Philote uses this path to avoid
  one aerodynamic geometry sweep per mesh node.
- Exact single-horseshoe force/moment and mesh-gradient regression checks for
  the bound-center force convention.

- `VortexLatticeSolver::set_symmetric_factorization` (off by default), with
  `symmetric_factorization()` and `symmetric_factorization_applies()`. For
  lattices built from `y_duplicated` surfaces whose system matrix is exactly
  block-symmetric under the mirror pairing, the solver factorizes two half-size
  systems instead of one full one (about a quarter of the LU cost); every solve
  and adjoint solve uses the same factorization. Antisymmetric deflections,
  unpaired meshes and half-wing models fall back to the full LU. Results agree
  with the full LU to a few 1e-15 relative; with the setting off they are
  unchanged.

- `Analysis::set_mirror_reuse` and `Analysis::set_symmetric_factorization` (both
  off by default, with getters and `Analysis::symmetric_factorization_applies`)
  bring the solver's opt-in mirror reuse and block-symmetric factorization to the
  selective analysis path in full mode. Mirror reuse is bit-identical; the
  symmetric factorization agrees with the full LU to rounding. Neither has an
  effect in half-wing mode. `set_mesh`/`set_aircraft` keep both settings.

- Philote `VlmDiscipline` options `mirror_reuse` and `symmetric_factorization`
  (booleans, both off by default) apply the solver's mirror reuse and
  block-symmetric factorization to every solve the discipline makes: ordinary
  function and partial evaluations, the internal trim iteration and its
  sensitivities, and the selective `analysis_*` path. They combine with every
  other option, clear the cached state when changed, and may be changed after
  setup even with trim configured. Values that are not booleans are rejected.
  `VlmDiscipline::symmetric_factorization_applies` reports whether the cached
  solve used the half-size factorization. `MeshTrimSolver::solve_with_solver`
  converges trim with a caller-configured solver, keeping its settings;
  `MeshTrimSolver::solve` is unchanged.
- The release workflow publishes the crate to crates.io after it pushes the tag
  and creates the GitHub release, so released versions are installable from the
  registry instead of only as a git dependency. Prereleases publish under their
  qualifier, and a version already present on the registry is skipped rather
  than re-published.
- The documentation site now covers the library rather than pointing at it.
  New sheets: Conventions (axes, units, signs, coefficient definitions, panel
  ordering), Geometry, Control Surfaces, Loads and Coefficients, Trim, Dynamic
  Modes, AVL Input Files, Coupled Interfaces, Performance, and Validity and
  Limits, plus examples for the control-surface, mesh-trim, selective-analysis
  and Philote-optimization programs and API sheets for `MeshInput`, `Analysis`,
  `MeshTrimSolver`, `StripLoadAdjoint`, `VtkExporter` and `ZephyrError`. The
  existing sheets were expanded from stubs. The selective-analysis guide moved
  from `docs/selective-analysis.md` into the site as a Guide sheet.

### Changed

- Releases are built and checked before anything is pushed. Every pull
  request into `main` now runs the release it would produce — version, changelog,
  docs snapshot, signed commit and tag, tests, `cargo publish --dry-run` and the
  docs build — as the required `release-check` checks. After the merge the
  release workflow repeats them on the merge commit and pushes the commit and tag
  atomically only if they pass. Publishing to crates.io moved to its own
  workflow, triggered by the GitHub release and re-runnable by hand for a tag; it
  prefers crates.io trusted publishing and falls back to the registry token.
- The documentation's accent is now an engineering blue instead of a viridis
  teal-green, and code listings use a calmer scheme: keywords in the accent,
  names in plain ink, strings and literals in two warm tones.
- The documentation's colour map is now an ice map, deep navy to pale ice,
  instead of viridis, so nothing on the site is green. It colours the start
  page's renders, the colour bar, the progress bar and the logo's lattice.
- The documentation site has a new design and a start page. The site root
  now shows Zephyr's own solution on the uCRM transport wing, coloured by
  panel loading, with Get started and the install command, followed by three
  capabilities and a short listing, in place of the redirect to Installation.
  The site defaults to a dark theme with a light variant, and its fonts and
  the KaTeX stylesheet are served by the site itself.

- **Breaking:** the project is now named Zephyr. The package is `zephyr-vlm`
  and the import name `zephyr_vlm` (previously `pegasus-vlm` / `pegasus_vlm`),
  the error type is `ZephyrError`, the Philote disciplines report themselves as
  `ZephyrVLM` and `ZephyrMesh`, and the repository and documentation site live
  under `chrislupp/Zephyr`. The documentation site and its navbar are
  titled "Zephyr" instead of "VLM".
- The documentation site footer credits Christopher A. Lupp as copyright
  holder instead of "VLM Authors" and notes the public release case number.
- Mesh-node sensitivities now accumulate in a shared reverse geometry sweep and
  scatter onto the input nodes, replacing a separate forward sweep for every
  node coordinate. Section sensitivities contract against the same lattice
  cotangents. Control-point and bound-force kernel Jacobians are each shared
  across requested outputs.
- The `parallel` feature covers geometry reverse sweeps and selective full- and
  half-wing influence assembly, including Philote's `analysis_mode="half_wing"`.
  Independent columns and fixed row chunks with ordered reductions preserve
  results across thread counts. Systems below 128 circulation unknowns retain
  serial loops; LU factorization remains serial. The VLM server reports whether
  parallel support is enabled and the Rayon thread count at startup.
- Near-field analysis now requires distinct control-point and bound-force
  velocity operators. Work counters include both kernel passes and their
  storage. Earlier timings of the single-operator implementation do not describe
  the corrected calculation.
- `force_geometry_jvp` now takes bound-force-point directions as its final
  geometry argument, including any subtraction for motion of the moment
  reference point. Callers that supplied control-point directions must update
  them to match the corrected moment arms.
- Geometry and strip-load adjoints now support deflected control normals,
  including hinge-direction changes with mesh deformation and section-control
  coverage changes. The reverse geometry sweep differentiates the rotated
  normals and pulls their cotangents back onto the base normals, hinge axes and
  gains. Symmetry-plane and viscous geometry restrictions remain.
- Control derivative calls reject stale solved states and unknown commands;
  solves reject unknown control names. Fixed-control angle/rate updates reuse
  the deflected factorization.
- The `parallel` feature also threads the strip-load mesh-adjoint pairwise
  geometry sweep at 128 or more panels. Sixteen fixed blocks and an ordered
  reduction preserve reproducibility across thread counts and serial/parallel
  builds, with bounded O(N * outputs) scratch storage. Smaller meshes retain
  serial accumulation.
- Philote VLM function and derivative requests reuse one solved state, keyed by
  all input arrays and invalidated when options change. Node and flight
  derivatives reuse that factorization instead of rebuilding separate solvers.
- Optional Philote `outputs` and `fixed_inputs` selections restrict returned
  coefficients and declared partials. Defaults retain the complete interface.
  Alpha-only requests bypass unused Mach/rate/reference derivative calculations.
- `set_mirror_reuse` now also derives the bound-centre (force-velocity)
  influence pass by reflection, halving its kernel evaluations. Output remains
  bit-identical to plain assembly.
- A repeated `solve()` at unchanged control deflections reuses the deflected
  unit responses as well as the deflected factorization; results are unchanged.
- Gradient kernels compute the shared horseshoe geometry once per vortex pair.
  Flight-condition gradients at nonzero Mach are about 5x faster serially and
  about 20x faster with `parallel`: the Mach derivative is applied to the
  circulation directly instead of through a dense 3N x N matrix, is threaded
  under `parallel`, and is skipped at Mach 0. Mesh-node gradients are 1.6-2.4x
  faster, and the flight-condition circulation gradient no longer copies the
  velocity matrix. Gradient values change only at rounding level; serial and
  `parallel` builds stay bit-identical.
- The selective analysis path is faster: full-mode operators come from the tuned
  influence builder (bit-identical), half-wing assembly hoists per-source data,
  the Mach derivative is threaded under `parallel` and skipped at Mach 0, the
  mesh-node reverse sweep uses single-seed kernel products, and the near-field
  seed no longer copies the transposed velocity operator. Primal results are
  unchanged; derivatives change at rounding level only, except that the Mach
  derivative below the Mach 0 threshold is now exactly zero.
- `StripLoadAdjoint` and the batched mesh-node coefficient gradients that route
  through it are faster: the pairwise sweep gathers its per-pair terms into one
  dense product per group of source panels, takes single-seed products where
  the panel normal is the only seed, and reuses the solver's control-point
  influence matrix instead of re-evaluating the kernel. Each additional
  functional costs about 1.3 ns per panel pair instead of 20. Results change
  only at rounding level, and `parallel` output stays bit-identical to serial.
- `StabilityDerivativeCalculator::compute` and `compute_body_axis` reuse a
  solution the solver already holds for the same condition instead of solving
  again. The values are unchanged.

### Fixed

- Mathematics on the documentation site rendered twice, once as formatted
  output and once as raw text, because the KaTeX stylesheet was loaded from a
  CDN with an integrity hash that no longer matched and the browser refused
  it. The stylesheet now ships with the site.
- The documentation site's favicon pointed at a file that did not exist.

- `TrimSolver` now takes exact Newton steps. Its Jacobian left out the coupling
  between state and control equations (for example dCL/d(elevator) and
  dCm/d(alpha)) and used the frozen-induced-velocity stability derivatives, so
  trims with a control variable converged linearly. A wing-tail elevator trim
  now converges in 3 iterations instead of 12. The converged root is unchanged;
  at the default tolerance the returned state may differ within that tolerance.
- `Analysis::evaluate` rejects flight conditions that name an unknown control,
  as `VortexLatticeSolver::solve` does, instead of ignoring the deflection.
- Mesh-node gradients now include the vortex core radius's dependence on the
  geometry. The radius is `0.0001` of the source panel's width, or across
  components the larger of that and `0.0001` of its strip chord, but
  `StripLoadAdjoint`, the coefficient geometry adjoint behind
  `GradientCalculator` and the selective `Analysis` gradients all held it
  fixed. Section gradients share the coefficient adjoint and pick up the same
  term. It is negligible unless a field point lies within a few core radii of a
  vortex line. With a tail one core radius from a wing's trailing leg, the
  gradients were off by 0.1% to 0.9% of their largest entry; they now match
  finite differences. Serial geometry gradients take about 7% longer.

- Control-point normalwash includes each panel's own bound vortex, as in AVL.
  Force velocities are evaluated at the bound-force points with the self-bound
  leg excluded, and moments use those same force points. The previous port
  omitted the self-bound contribution from the flow solve and reused
  control-point velocities for force integration, producing incorrect lift,
  drag and moments.
- Legacy and selective full/half-wing derivatives now differentiate the
  appropriate control and force operators separately, including cached control
  updates, Mach/flight derivatives, moment-reference derivatives and mesh/section
  adjoints. Section bound-force points have their own geometry sensitivities;
  with cosine span spacing they need not lie halfway between the bound endpoints.
- Section chordwise placement follows AVL CSPACER for the supported spacing
  distributions. CLAF shifts control points, with consistent section and camber
  sensitivities. Direct-node meshes retain node-defined panel placement.
- Vortex-core widths use the bound leg's yz projection, and direct-mesh Trefftz
  normals use the correct components and orientation.
- Aerodynamic assertions that reproduced the v0.2.0 port errors now use the
  independent OptVL references. Historical span-geometry and dynamics checks
  remain, trim must reach its requested lift, and mesh/section gradients are
  checked against re-solves. The finite-wing lift-slope test uses the corrected
  Helmbold formula.


## [0.5.0] - 2026-09-05

### Added
- `StripLoadAdjoint::flight_condition_cotangents`, giving the angle-of-attack and sideslip derivatives of the same per-strip functionals `mesh_node_cotangents` answers for on the geometry. `GradientCalculator::compute_alpha_gradients` reports these for integrated coefficients, which is not what an aeroelastic coupling needs: the structure feels each strip's resultant, so the derivative has to be taken per strip. Both paths are carried — the freestream in the total velocity the Kutta-Joukowski force reads, explicit at frozen circulation, and the flow-tangency right-hand side that moves the circulation itself. The second is the adjoint's, and it reuses the same batched transpose solve with no sweep over vortex pairs after it, so the flight condition costs a fraction of what the mesh does. Differenced against the whole functional in `tests/coupled_strip_adjoint.rs`

## [0.4.0] - 2026-08-15

### Added

- `gradients::StripLoadAdjoint`, the reverse-mode sensitivity of a lattice's
  *per-strip* resultant force and moment to the surface mesh nodes. The
  aerodynamic adjoints already covered aircraft-level coefficients; an
  aeroelastic coupling needs the strip resultants, because those are what a
  structure feels. A caller supplies one `StripLoadCotangent` per functional —
  a coupled Jacobian supplies one per structural degree of freedom — and gets
  back a `MeshNodeCotangent` per functional. Every functional shares one
  batched transpose solve and one sweep over vortex pairs, so the cost per
  extra column is a contraction rather than another kernel evaluation. The
  path is reverse mode throughout: no tangent solve and no forward geometry
  JVP. Deflected control normals, symmetry planes and section drag polars are
  rejected, matching `GeometryAdjointContext`.
- `gradients::horseshoe_velocity_jacobians`, the dense 3x3 geometry blocks of
  the horseshoe-vortex kernel, and the `HorseshoeVelocityJacobians` they come
  in. The existing VJPs are the right shape for a single seed per field point;
  a reverse sweep carrying many seeds at once would otherwise re-derive the
  same geometry once per seed. Built from the same bound and trailing-leg
  derivatives the VJPs use, and pinned against `aic_element_gradient` by test.

### Fixed

- The release workflow's final step, which merges the release commit back to
  `develop`, no longer aborts on a shell syntax error. Its `if git merge main`
  block lost its closing `fi`, so bash rejected the script at parse time and
  the step failed after the tag and GitHub release had already been published
  — leaving `develop` without the version bump, the finalized changelog, or
  the versioned docs snapshot. The `fi` present through v0.2.0 is restored.
- The release workflow's changelog step now writes real newlines into the link
  footer. Its `printf` format escaped the backslashes, so v0.3.0 appended the
  literal text `\n[Unreleased]: ...\n[0.3.0]: ...\n` as a single line: the
  comparison links did not render, and the file lost its trailing newline.
  The mangled line also defeated the `/^\[Unreleased\]:/d` delete that the
  next release relies on to retire the previous link, which would have
  accumulated a stale `[Unreleased]` entry every release from here on. The
  v0.3.0 footer is repaired in place.

## [0.3.0] - 2026-08-15

### Added

- `FullGradients::by_moment_reference`, the analytical derivative of every
  aerodynamic output with respect to movement of the moment reference point,
  indexed x, y, z. The struct derives `Default`, so existing construction
  through `..Default::default()` is unaffected.
- A safe Rust 2024 library implementing geometry, structured meshing, the
  primal VLM solver, near- and far-field loads, stability derivatives, trim,
  mass properties, 4-state and 12-state eigenmodes, and analytical adjoints.
- AVL geometry and AVL mass parsers with typed, source-aware errors.
- Pure-Rust `.vtu` and `.vtp` export through the default `vtk` feature,
  including ASCII/binary output and atomic file replacement.
- Native Rust examples, a Criterion scaling benchmark, Rust API guides, and
  Linux CI.
- A committed v0.2.0 numerical oracle, and a frozen inventory of the 488
  non-Philote CTest cases in `tests/fixtures/parity/ctest-manifest.json`. The
  manifest records which cases existed and at what tolerance; it carries no
  expected values and is not itself a behavioural oracle. Numerical parity is
  asserted by `tests/oracle_parity.rs` against committed v0.2.0 fixtures. The
  three Philote cases the manifest deferred are now ported as well, so all 491
  cases in the v0.2.0 CTest suite are individually accounted for: 478 ported,
  4 covering deliberately removed behaviour, 6 manifest entries with no C++
  test behind them, and those 3. `tests/parity_cases.rs` asserts the partition.
- Opt-in reflection reuse for lattices built from `y_duplicated` surfaces, via
  `set_mirror_reuse` on the solver and the influence builder. The induced
  velocity is equivariant under the mirror `M = diag(1, -1, 1)`, so half the
  influence entries can be derived rather than evaluated; measured 1.15-1.34x.
  Off by default, and enabling it never changes results. Assembly verifies the
  reflection relation against the actual panel geometry before using it and
  falls back to evaluating every entry otherwise, so symmetry images, partially
  duplicated meshes, and mirror planes away from `y = 0` are all handled
  correctly rather than approximated. `mirror_reuse_applies` reports which path
  a given mesh will take.
- A non-default `parallel` feature that multithreads influence assembly over
  source panels via rayon. Each column writes a disjoint slice and reads
  nothing another column writes, so results are bit-identical to the serial
  build and independent of the thread count; below 128 panels it keeps to the
  serial driver, where distribution costs more than it saves. Measured 1.5-1.8x
  on an 8-performance-core M1 Pro. The default build remains single-threaded.
  `faer/rayon` is deliberately not enabled, since gemm's cache blocking differs
  between its sequential and parallel paths and would perturb the LU's last ULP.
- Philote disciplines behind a non-default `philote` feature, built on the
  `philote-mdo` crate: `VlmDiscipline` maps node meshes plus a flight condition
  to the six force and moment coefficients, and `MeshDiscipline` maps a
  section parameterization to a node mesh and reference quantities. Both
  declare analytical partials — the VLM node partials come from the adjoint, so
  a gradient-based optimizer pays one transposed solve per output rather than
  one primal solve per node coordinate. Runnable servers are in
  `examples/philote_{vlm,mesh}_server.rs`.
  The feature is off by default and nothing outside `src/philote/` references
  it, so the library's own dependency graph, `cargo package` output and
  feature-off build are unchanged. Per-surface options accept either JSON
  arrays or the comma-separated strings the v0.2.0 C++ discipline used, so a
  client written against either works unchanged.

### Changed

- Section-geometry gradients are now fully analytical. `compute_geometry_gradients`
  previously cloned the aircraft, perturbed each section by a hardcoded step,
  regenerated two lattices and central-differenced them; it now builds the
  lattice tangent in closed form through the new `section_geometry` module and
  feeds the same adjoint context. The interpolated-twist derivative is the exact
  chord-weighted form `(K dS - S dK) / (S² + K²)`, **not** the small-angle
  linearization used by the v0.2.0 C++ `PropagateTwistGradient`, which is exact
  only when the chords and twists match at both ends of an interval and is off
  by tens of percent on any tapered, twisted wing. `interpolated_twist_jvp` and
  `panel_normal_jvp` are exported so the kernels can be verified directly.
- `GeometryAdjointContext` rejects meshes carrying section drag polars rather
  than returning an inviscid-only geometry gradient for them. The viscous term
  needs strip-area and quarter-chord sensitivities that `LatticeDirections`
  does not yet represent, and a silently incomplete derivative is worse than a
  refusal. Flight-condition gradients are unaffected and do handle polars.
- `compute_flight_condition_gradients` assembles each output's circulation
  gradient once and performs a single batched transpose solve. It previously
  built every gradient twice and ran two adjoint solves per output — 2K
  assemblies and 2K solves for K outputs.
- `force_geometry_jvp` and `trefftz_geometry_jvp` return `Result` and reject
  direction slices that do not match the lattice. They previously truncated to
  the shortest slice or zero-filled the missing entries, returning a partial
  derivative indistinguishable from a correct one; `strip_chord_direction` was
  never length-checked at all.
- `control_circulation_derivative` reuses the cached factorization when the
  effective normals match the solved ones, instead of taking a fresh O(N³)
  decomposition of a matrix that was already factorized, and contracts the
  normal-derivative matrix into the circulation directly rather than
  materializing a dense N×N to use once.
- Spanwise discretization is computed once by `Surface` and shared with the
  mesher, replacing a second copy of the arc accumulation and per-interval
  rounding. `Surface::spanwise_strip_count` exposes the result.
- `PegasusError::Parse` carries a structured `ParseLocation { path, line }`
  instead of a pre-formatted string, so callers can recover the line number and
  file programmatically. `PegasusError` is now `#[non_exhaustive]`.
- All 488 frozen C++ cases are now accounted for, with 478 of them having their
  real assertions reproduced in Rust — up from none. Every one of the 28 C++
  test files has been ported. `parity_cases.rs` tracks four disjoint categories
  and asserts each: 478 ported, 4 unportable because the behaviour was
  deliberately removed, 6 with no v0.2.0 counterpart at all, and 0 outstanding.
- Six manifest entries are recorded as having no corresponding test in the
  v0.2.0 C++ tree. The manifest claims provenance from commit `556b0ea`, but
  `ForwardJvpBatchTest.{BatchMatchesPerDirectionJVPs,
  GeometryVJPsAreExactTransposes, MeshPerturbationJVPMatchesResolve}`,
  `SectionUnitTest.{TwistOffsetDefaultsToZero, TwistOffsetAddsToGeometricTwist}`
  and `VortexLatticeTest.TwistOffsetEquivalentToGeometricTwist` match no
  `TEST`, `TEST_F` or `TEST_P` declaration anywhere under `tests/` at that tag —
  found by extracting all 482 declarations and diffing against the manifest's
  488. They cannot be ported, since there are no upstream assertions to
  reproduce. The behaviour they name is real and is covered on its own merits:
  a surface angle offset adding to section twist is now asserted in
  `tests/vortex_lattice.rs`, and the batched-JVP, transpose-identity and
  mesh-perturbation checks already live in `tests/gradients.rs`.
- `tests/parity_cases.rs` no longer generates one test per frozen CTest case.
  The 488 generated tests all dispatched to one of eight category-level smoke
  checks, so every case within a category ran byte-identical assertions
  regardless of the C++ behaviour it was named after — 488 reported passes
  backed by eight assertions, which also inflated the line-coverage gate. The
  file now asserts the manifest's integrity and records the porting gap
  explicitly; real behavioural coverage lives in the dedicated suites.
- Meshes large enough to reach the multithreaded assembly are now covered by
  `tests/mirror_reuse.rs`. Both rayon drivers gate at 128 panels and no test
  mesh had previously exceeded that, so the parallel code was compiled but
  never executed and CI's `RAYON_NUM_THREADS` sweep exercised nothing.
- The package is now `pegasus-vlm`, imported as `pegasus_vlm`, and requires
  Rust 1.93.1.
- The public API uses owned Rust data, checked slices and indices,
  `PegasusError`, grouped `Coefficients`, and `AeroOutput`.
- A single partial-pivot AIC factorization is cached and reused for primal,
  transposed-adjoint, unit-response, and repeated-flight-condition solves,
  avoiding duplicate cubic work while preserving single-threaded execution.
- The `analysis_scaling` example now mirrors the v0.2.0 C++ `benchmark_analysis`
  harness iteration for iteration: one untimed warm-up, 50 timed repetitions,
  an explicit `rebuild_aic`, and the force calculation inside the timed region.
  It previously ran 10 repetitions with no warm-up and omitted the forces,
  which made it measure less work than the C++ harness it is compared against.
- Influence assembly now iterates source panels on the outside and target
  panels on the inside, matching the column-major storage order, and fuses the
  normalwash contraction into the same pass. This replaces a strided traversal
  plus a second full pass over the velocity matrix, and hoists the source panel
  width, core radii, and symmetry-image geometry out of the inner loop. Output
  is bit-for-bit unchanged.
- The influence kernel sums its two trailing-leg contributions with each other
  before adding them to the bound contribution, instead of accumulating them
  one leg at a time. This is a reassociation, not a correction: neither order is
  more accurate. It makes the kernel equivariant under a y-reflection in
  floating point rather than only in exact arithmetic, which is what lets
  mirrored influence entries be derived instead of evaluated.
  **This shifts results.** Influence coefficients move by about one unit in the
  last place; circulations move by that amplified by the AIC condition number,
  measured as 1.5e-16 relative on an 8-panel wing rising to 4.2e-12 on 384
  panels. All parity fixtures pass unchanged, the strictest with roughly three
  orders of magnitude of tolerance to spare.
- Rejecting a singular system no longer costs a separate full pass over the
  assembled normalwash matrix. Finiteness is accumulated while the matrix is
  written and reported through `normalwash_and_velocity_checked`.
- Unit-response solves no longer form the `A x - b` residual. The product was
  used only to test for non-finite values, which `rebuild_aic` and the solver
  already reject, so it cost a full `N²×6` product and an `N×6` allocation
  without establishing any additional property.
- The release profile enables fat LTO and a single codegen unit. Cargo ignores
  library profiles for downstream consumers, so this affects only this
  workspace's examples, benchmarks, and tests.
- Flight-condition, aircraft-section, and direct mesh-node gradients use
  analytical influence/force kernels and adjoint contractions; the Mach
  derivative no longer requires perturbed full solves.
- The missing fixed-circulation alpha term in the adjoint force derivative now
  includes freestream and body-to-stability-axis effects. The former disabled
  CL validation is enabled and extended across all six primary coefficients.
- Section drag polars are now applied to the loads. v0.2.0 parsed `CDCL`,
  interpolated the six coefficients onto each strip and set `has_viscous_data`,
  but no force path ever read them back — every reference to `viscous_polar` in
  the C++ tree is a write. `strip_loads` folds the polar-interpolated term into
  the strip body force, so drag, roll, pitch and yaw now respond to a `CDCL`
  block that the oracle silently ignored. Lift and side are unchanged, since
  the added vector is parallel to the stability drag axis.

### Removed

- The C++ API, C ABI expectations, CMake build, system Eigen/VTK/OpenMP
  discovery, GoogleTest, and C++ examples.
- The Philote-dependent OpenMDAO workflows, including the chord-optimization
  driver. The disciplines they drove are still shipped, behind the non-default
  `philote` feature; only the Python workflows around them are gone. The
  OpenAeroStruct comparison benchmarks under `examples/` are unaffected.
- `GradientCalculator::set_finite_difference_step`, a deprecated no-op, along
  with the internal finite-difference machinery it documented. No finite
  difference remains anywhere in `src/`.
- `VortexLattice::{vortex_core_radius_chord_fraction,
  set_vortex_core_radius_chord_fraction, vortex_core_radius_width_fraction,
  set_vortex_core_radius_width_fraction}`. These were a second, independent
  pair of core-radius fractions with different defaults (0.75/0.25 against the
  builder's 0.0001/0.0001) that were never passed to assembly, so setting them
  left the AIC bit-identical while appearing to tune the regularization. The
  live knobs are `InfluenceMatrixBuilder::{set_core_radius_chord_fraction,
  set_core_radius_width_fraction}`, which apply between panels on different
  components.
- The `Directional` forward-mode scalar in `gradients/trefftz.rs`, a second
  dual number under another name, along with its five operator impls.
  `trefftz_geometry_jvp` now carries the value and its directional rate as
  plain paired scalars through hand-written closed forms. With this and the
  Biot-Savart change, no operator-overloaded differentiation scalar of any kind
  remains in `src/`.
- `ApparentMass`, `EigenmodeAnalysis::set_apparent_mass`, and the added-mass
  terms in the state matrices. v0.2.0 exposed `SetApparentMass` and stored the
  value, but `eigenmode_analysis.cpp` never read it back, so the setter was
  inert and the struct was carried purely to be assigned to. The Rust had
  revived it with an invented convention — effective mass `m + tr(M) / 3` and a
  matching inertia diagonal — that no oracle behaviour corresponds to. The
  state matrices now use the real mass and inertia directly. The two frozen
  C++ cases covering this, `ApparentMassTest.DefaultState` and
  `EigenmodeAnalysisTest.SetApparentMass`, are correspondingly unportable: the
  first asserted the struct's zero defaults and the second only that the setter
  did not crash.
- The internal forward-mode dual-number scalar that the Biot-Savart VJPs were
  built on. `v0.2.0` had already deleted `gradients/dual_number.h` and
  `gradients/autodiff_tape.h` in favour of hand-derived closed forms, so
  carrying a dual through the kernel put back the machinery the behavioural
  oracle deliberately removed. The three `horseshoe_velocity_vjp_*` functions
  are now closed-form expressions matching the oracle's
  `analytical_biot_savart.cpp`, and no automatic differentiation of any kind
  remains in `src/`.

### Fixed

- Moment-reference derivatives are computed instead of reported as zero.
  `VlmDiscipline` inherited v0.2.0's placeholder, which set all eighteen
  `moment_ref_{x,y,z}` partials to zero with the comment that the exact partial
  "requires the total force vector". They are not zero. Moving the reference
  point changes every moment arm, and because that point is also the center the
  body rates rotate about, it shifts the rotational onset velocity and so the
  circulation — which moves the forces too, not just the moments. Both terms are
  now analytical: the arm term reuses `force_geometry_jvp`, and the onset term
  is the uniform residual sensitivity `(omega x e_k) . n` carried through the
  existing adjoint, the same path alpha and beta already use. A zero gradient is
  worse than a missing one, because an optimizer takes it at face value and
  never explores the direction. Verified against central differences of the
  discipline's own `compute` at a condition with sideslip, compressibility, all
  three body rates and an offset reference point: worst relative error over the
  full 78-entry scalar Jacobian is 1.1e-8, which is the difference's own
  roundoff floor.
- `ControlDerivatives::default()` reports a unit gain again. v0.2.0 declared
  `Scalar gain{1.0}` and asserted it; the Rust used a derived `Default`, which
  gave zero. Gain is a multiplier, so the neutral element is one — a
  default-constructed value scaled every derivative it touched to nothing.
  `StabilityDerivativeCalculator` always set the field explicitly, so no
  computed result was affected; the defect was reachable only through the
  public struct literal.
- The Trefftz circulation gradients now skip exactly the strips the primal
  far-field loop skips. `ForceCalculator` drops a strip when its trailing-edge
  width is `< EPSILON` and `trefftz_circulation_gradients` used `<=`, so a strip
  of width exactly `EPSILON` was summed into the primal while its circulation
  derivative was left at zero.
- The Biot-Savart VJPs are now invariant under a uniform rescaling of the
  geometry, matching the primal. `horseshoe_vortex_velocity` tests collinearity
  with the dimensionless `cross_sq > EPSILON * a_sq * b_sq`, but the gradient
  kernel compared the length⁴ quantity `cross_sq` against an absolute
  `EPSILON` — the same class of bug that was fixed in influence assembly, but
  left in place on the derivative side. Below roughly millimetre scale the
  VJP therefore dropped the bound-leg term that the primal still evaluated: at
  1e-4 scale the derivative disagreed with a centered difference by the entire
  bound contribution, including a sign flip on the bound-right x-component,
  with no error reported. A sweep of 12960 derivative components across four
  decades of geometry scale now agrees with centered differences to 8.6e-7,
  the truncation floor of the difference itself.
- Flight-condition gradients now include the section drag polar. `strip_loads`
  folds a polar-interpolated viscous term into the strip's body force, which
  flows into the totals and, through `arm x force`, into the moments — but the
  gradient module contained no reference to it at all, so loading any AVL file
  with a `CDCL` block produced derivatives that were wrong by the polar slope on
  drag, roll, pitch and yaw. Lift and side were unaffected, because the added
  vector is parallel to the stability drag axis and cancels exactly; that
  asymmetry is now asserted. The chain is non-local: a strip's viscous drag
  depends on its lift coefficient and hence, through the induced velocity, on
  every circulation in the mesh.
- `interpolate_drag_polar` and its slope are produced by one function,
  `drag_polar_value_and_slope`, so the gradient kernels cannot drift from the
  primal. The `max(0.0)` clamp and the coincident-breakpoint fallback both
  report a zero slope, matching the flat primal there.
- Degenerate section geometry is rejected at solver entry instead of meshing
  into NaN. Zero or negative chord, coincident spanwise stations, sections that
  reverse spanwise direction, and non-finite coordinates all previously
  generated a lattice "successfully": repeating a station — a standard AVL
  spacing-break idiom — produced 2 non-finite control points out of 18, which
  then poisoned every entry of the AIC. The station-separation test is relative
  to the longest interval, so it means the same thing at any model scale.
- `Aircraft::total_vortex_count` and `total_strip_count` now agree with the
  lattice the mesher builds. They multiplied the surface-level panel count by
  the duplicate factor, ignoring per-section overrides and the per-interval
  rounding, so they reported 20 strips where the mesher produced 19, and 20
  where a section-level override produced 7.
- Influence assembly is now invariant under a uniform rescaling of the
  geometry. The bound-leg guard compared a length⁴ quantity, and the trailing
  legs a length, against an absolute `EPSILON`, so below roughly millimetre
  scale the bound contribution was silently dropped from every panel: `‖AIC‖`
  moved 3.3% at 1e-3 scale and 4.2% at 1e-4, with no error reported. The tests
  are the dimensionless ratios that were intended, and agree with the previous
  thresholds at unit scale.
- `solve` now rejects non-finite body rates and a NaN dynamic pressure. Only
  `alpha`, `beta`, `mach` and the control deflections were validated, so a NaN
  roll rate returned an all-NaN circulation flagged as a valid solution; NaN
  also defeated the `dynamic_pressure < 0.0` test, since every ordered
  comparison against NaN is false.
- `solve` now rejects Mach numbers at or above 1 instead of clamping the
  Prandtl-Glauert factor to 1 and returning the incompressible answer, which
  produced finite, plausible-looking results for a regime the method cannot
  represent while `mach_number()` still reported the supersonic value.
- `InfluenceMatrixBuilder::induced_velocity` now includes the doubly-reflected
  yz image. Assembly adds it whenever both symmetry planes are active, so the
  sampled velocity field disagreed with the influence matrix by roughly 3%,
  including a sign flip in the y component.
- A failed `rebuild_aic` no longer publishes non-finite matrices. The fields
  were written before the finiteness check, so `aic()`, `velocity_matrix()`,
  `linearized_aic()` and `solution_aic()` handed out NaN-laden matrices paired
  with a stale factorization.
- `SurfaceMeshInfo::original_surface_index` is now always a `surface_info`
  slot. The aircraft generator stored an `Aircraft::surfaces()` index and the
  direct-mesh generator left it at the `Default` of 0, so for
  `[wing(duplicated), tail]` the tail's value pointed at the wing's mirror.
- Reflection reuse now verifies that its mirror blocks tile the column space
  contiguously and in order. That held only because both generators happen to
  append each duplicate immediately after its original, and the check was a
  `debug_assert` that vanished in release, where a violation would have written
  columns into the wrong block.
- The AVL reader no longer panics on out-of-range panel counts. `value as usize`
  saturates, so a paneling field of `1e30` became `usize::MAX` and overflowed
  the mesher's panel arithmetic; counts are now range-checked at parse time and
  rejected with a typed error.
- `CubicSpline::evaluate` no longer panics on a NaN parameter. NaN satisfies
  neither interval comparison, so the interval search returned 0 and the
  caller's `i - 1` underflowed. NaN now propagates through as a NaN result, as
  the legacy binary search did. Reachable from `Airfoil::camber`.
- The mass reader no longer discards a line because of its comment. Comments
  are stripped before the line is classified, so an `=` inside a comment such
  as `! main gear (x = 1.2 m)` no longer captures the line as a unit
  assignment and silently drops the component's mass, centre of gravity and
  inertia.
- Mass `*` scale and `+` offset lines no longer read numbers out of their own
  comments, and leave the previous value untouched when fewer than three
  numeric fields are present.
- Mass component fields stop at the first token that does not parse, matching
  the legacy stream extraction, instead of skipping it and promoting later
  numbers into earlier slots.
- A `CONTROL` line without the optional trailing `SgnDup` field is accepted
  with a default sign of 1.0. Requiring it rejected the entire aircraft over an
  omission the legacy reader tolerated.
- A failed `AFILE` load is now a parse error carrying the line number instead
  of being silently swallowed, which left the section on its default flat plate
  and let the solve report success against the wrong camber. The filename is
  comment-stripped.

## [0.2.0] - 2026-05-04

### Added
- `OutputSelection` struct and `GradientCalculator::SetOutputSelection()` to select which aerodynamic outputs (CL, CD, CY, Cl, Cm, Cn, CDi) have gradients computed, reducing adjoint solves and O(n²) velocity-kernel operations for unused outputs
- `MeshDiscipline` now computes `reference_area`, `reference_span`, and `reference_chord` (MAC) as outputs with analytical partials
- Comprehensive unit tests for geometry (Surface, Aircraft, Airfoil, Section, AVL reader), math utilities, influence matrix, trim solver, flight constraints, aerodynamic results, eigenmode analysis, mass properties, vortex lattice, and VLM solver — line coverage increased from ~80% to ~92%
- Philote and VTK/visualization source exclusion from Codecov coverage reporting
- Optimization convergence history plot (CD vs major iteration) in OpenMDAO optimization example

### Changed
- `MeshDiscipline` replaces absolute `yle` input with scalar `halfspan` and normalized `eta` array parameterization, adding wingspan as a design variable for gradient-based optimization with analytical partials
- License changed from AGPL-3.0-or-later to GPL-3.0-or-later

### Removed
- God header `pegasus/pegasus.h` — consumers now include specific headers directly
- Autodiff tape and dual number headers (`gradients/autodiff_tape.h`, `gradients/dual_number.h`)

### Fixed
- CI job names now match branch protection required checks (`format`, `build`)

## [0.1.0] - 2026-05-03

### Added
- Analytical adjoint derivatives replacing Enzyme AD — exact VJPs for Biot-Savart, AIC matrix, force kernel, and Trefftz plane
- Direct mesh input API (`MeshInput`) as alternative to section-based Aircraft geometry
- Analytical mesh node gradients for all aerodynamic coefficients (CL, CD, CY, Cl, Cm, Cn)
- Philote MDO disciplines (`VlmDiscipline`, `MeshDiscipline`) with gRPC-based remote execution and full `ComputePartials`
- OpenMDAO examples for VLM analysis, chord optimization, and performance benchmarks vs OpenAeroStruct
- GitHub Actions CI pipeline with format checking, build, static analysis, and code coverage
- Docusaurus documentation site with getting started guides, user guide, examples, and API reference
- GitHub Actions workflow for deploying docs to GitHub Pages on push to `develop`
- Automated release workflow with label-driven semantic versioning
- `.clang-format` configuration (Google-based, C++17, 4-space indent, 80-column limit)
- `.clang-tidy` static analysis configuration (bugprone, modernize, performance checks)
- Codecov integration for code coverage tracking

### Changed
- Reorganized examples into subdirectories
- Refactored `ForceCalculator` and `AdjointSolver` to accept `ReferenceQuantities` directly

### Removed
- Enzyme automatic differentiation compiler plugin dependency and all AD kernels (~3,200 lines removed)

### Fixed
- Docs homepage redirect to use relative path instead of absolute (avoiding baseUrl bypass)

[0.1.0]: https://github.com/chrislupp/Pegasus/releases/tag/v0.1.0
[0.2.0]: https://github.com/chrislupp/Pegasus/releases/tag/v0.2.0
[0.3.0]: https://github.com/chrislupp/Pegasus/releases/tag/v0.3.0
[0.4.0]: https://github.com/chrislupp/Pegasus/releases/tag/v0.4.0
[0.5.0]: https://github.com/chrislupp/Pegasus/releases/tag/v0.5.0
[0.6.0]: https://github.com/chrislupp/Zephyr/releases/tag/v0.6.0
[0.7.0]: https://github.com/chrislupp/Zephyr/releases/tag/v0.7.0
[0.8.0]: https://github.com/chrislupp/Zephyr/releases/tag/v0.8.0
[Unreleased]: https://github.com/chrislupp/Zephyr/compare/v0.9.0...HEAD
[0.9.0]: https://github.com/chrislupp/Zephyr/releases/tag/v0.9.0
