---
sidebar_position: 2
---

import Figure from "@site/src/components/figures/Figure";
import { MeshIndexingFigure, SectionsPlanformFigure, SpacingLawsFigure } from "@site/src/components/figures/Geometry";

# Geometry

Use sections to describe a planform or supply mesh nodes to control the
lattice directly.

- **Sections.** Define each `Surface` by its spanwise sections, including
  chord, twist and airfoil. Zephyr generates the lattice from the resulting
  `Aircraft`. The AVL reader produces this representation.
- **Direct meshes.** Supply a `MeshInput` containing one `SurfaceMesh` grid
  per surface. Use this approach when an optimizer or structural solver
  determines the node positions.

`VortexLatticeSolver::set_aircraft` and `set_mesh` each replace the solver's
current geometry.

## Surfaces and sections

A `Surface` needs at least two sections and a nonzero projected span. Each
`Section` carries a leading-edge point, a chord, a twist in **degrees**, and
optionally an airfoil, a lift-slope factor, a viscous polar, spanwise overrides,
and control-surface and design-variable metadata.

```rust
use zephyr_vlm::core::{SpacingType, Vec3};
use zephyr_vlm::geometry::{Airfoil, Section, Surface};

let mut wing = Surface::new("Wing");
wing.set_chordwise_panel_count(8);
wing.set_spanwise_panel_count(24);
wing.set_chordwise_spacing(SpacingType::Cosine);
wing.set_spanwise_spacing(SpacingType::Uniform);
wing.set_y_duplicate(0.0);

let mut root = Section::new(Vec3::new(0.0, 0.0, 0.0), 2.0, 2.0);
root.set_airfoil(Airfoil::naca4(2412, 61)?);
wing.add_section(root);

let mut tip = Section::new(Vec3::new(1.8, 7.0, 0.3), 0.8, -2.0);
tip.set_airfoil(Airfoil::naca4(2410, 61)?);
wing.add_section(tip);
```

Sections are added in increasing span order. The leading-edge points define
sweep and dihedral. Between two sections, the leading-edge position and the
chord are interpolated linearly in projected arc length. Twist follows AVL's
chord-weighted convention rather than a linear blend of angles: the strip twist
is the arctangent of the interpolated $c\sin\theta$ over the interpolated
$c\cos\theta$. Camber slope, viscous polar coefficients, and the lift-slope
factor are blended across the interval as well.

<Figure number={1} caption={<>Starboard half of the two-section wing above, as meshed: leading edge and chord interpolated between the sections, 8 cosine-spaced chordwise panels by 24 uniform strips. <code>y_duplicate</code> generates the port half.</>}>
  <SectionsPlanformFigure />
</Figure>

The section mesher places bound vortices and control points along the chord
line at AVL's chordwise stations. Camber changes the panel normals while
leaving those positions fixed.

## Panel spacing

`SpacingType` chooses the distribution of panel edges:

| Variant | Distribution |
| --- | --- |
| `Uniform` | equal intervals |
| `Cosine` | clustered at both ends |
| `Sine` | clustered at the trailing end |
| `Blend` | the average of `Uniform` and `Cosine` |
| `None` | no override — inherit from the surface |

<Figure number={2} caption={<>Panel edges for 11 panels on one interval under each spacing law, from <code>zephyr_vlm::utils::spacing</code>. Spanwise these are the strip edges exactly; chordwise, the AVL-style construction applies the same laws with its own station placement.</>}>
  <SpacingLawsFigure />
</Figure>

`Surface::default()` is `Cosine` in both directions. A `Section` may override
the spanwise distribution for the interval that begins at it; `None` there falls
back to the surface's own setting.

On an isolated wing, cosine spacing concentrates strips near the tip, where
circulation changes rapidly. Uniform spacing can simplify alignment with
control edges, structural ribs or panel edges on another surface.

AVL's signed numeric spacing parameters are accepted directly through
`set_numeric_spanwise_spacing` and `set_numeric_chordwise_spacing`: zero means
uniform, positive means cosine, negative means trailing-edge sine. The AVL
reader uses these, so a parsed file keeps its spacing.

### How the spanwise count is distributed

`Section::set_spanwise_panel_count` sets the panel count for the interval
starting at that section. A zero count lets Zephyr allocate panels in
proportion to projected arc length. It rounds each share down, with a minimum
of one panel per interval. The default surface count is ten.

Rounding can reduce the total. Use `Surface::spanwise_strip_count` to get the
number of strips the mesher will generate.

## Duplication

`set_y_duplicate(plane)` reflects a surface across the specified `y` plane.
The copy has its own panels and unknowns. Its entry in
`VortexLattice::surface_info` immediately follows the original, and
`SurfaceMeshInfo::original_surface_index` identifies the source.

Use explicit duplication for geometry or strip-load adjoints. Image planes
(`VortexLatticeSolver::set_symmetry`) add reflected influence without extra
unknowns, but these adjoints do not support them.

A duplicated half-model is also the precondition for the three symmetry
accelerations: mirror reuse, symmetric factorization, and half-wing mode. See
[Tuning Performance](./performance.md).

## Airfoils

`Airfoil` stores the camber line and thickness distribution. The local camber
slope rotates the panel normal. Thickness appears only in visualizations and
reports.

| Constructor | Source |
| --- | --- |
| `Airfoil::flat_plate()` | zero camber, zero thickness |
| `Airfoil::naca4(2412, 61)` | four-digit NACA from a numeric code |
| `Airfoil::naca4_str("2412", 61)` | the same from text |
| `Airfoil::from_coordinate_file(path)` | Selig or Lednicer coordinate file |
| `Airfoil::from_coordinates(&x, &y, is_camber_line)` | explicit camber line, or closed coordinates to split |

A section with no airfoil behaves as a flat plate. `Section::airfoil_mut`
creates one on demand.

`Section::set_cl_alpha_factor` is AVL's `CLAF`: it scales the section lift slope
by moving the chordwise control-point position, so a value above one raises
$C_{L\alpha}$ for that section. It is applied in the chordwise spacing
construction, so it is exact for every spacing law.

## Surface flags

Three per-surface flags correspond to AVL's `NOALBE`, `NOWAKE`, and `NOLOAD`.
Only the first currently changes a result:

| Setter | Status |
| --- | --- |
| `set_affected_by_alpha_beta(false)` | **Active.** The freestream does not drive this surface's boundary condition: its right-hand side is zero. |
| `set_has_wake(false)` | Recorded on each generated panel as `enforce_flow_tangency = false`. The solver does not currently act on it. |
| `set_contributes_to_loads(false)` | Recorded on the surface. The force integration does not currently exclude it. |

A `NOALBE` surface can carry loads, respond to controls and induce velocity on
other surfaces. The freestream makes no direct contribution to its boundary
condition. A fuselage or nacelle represented as a lifting shell is a typical
application.

To exclude a surface from the reported totals, subtract its contribution using
`AerodynamicResults::surface_loads`. The AVL reader preserves all three flags
even when the solver ignores them.

`set_component_index` groups surfaces that are physically one body. The core
regularization radius is smaller between panels of the same component than
across components, which is what keeps a wing-and-flap pair or an
intentionally-touching junction from producing a singular influence.

`set_translation` and `set_scale` apply a per-axis offset and scale to the whole
surface after its sections are read, matching AVL's `TRANSLATE` and `SCALE`.
`set_angle_offset_degrees` adds an incidence offset to every section, matching
`ANGLE`.

## Viscous drag

Two independent corrections add profile drag to the inviscid result.

- `Aircraft::set_profile_drag_coefficient` is a single constant added to the
  aircraft's drag coefficient. It is AVL's header `CDp`.
- `Surface::set_cl_cd_polar` and `Section::set_viscous_polar` are AVL's `CDCL`:
  three $(C_l, C_d)$ pairs, packed as six values. Each strip evaluates its own
  $C_d$ from its own local $C_l$ and contributes it to the drag.

The polar is a Lagrange quadratic through the three points, deliberately
unclamped, so it extrapolates parabolically outside the fitted range rather than
saturating. That is a choice you should know about before relying on it far from
where you fitted it. Strip viscous drag is applied along the freestream
direction, so it rotates with $\alpha$, and it is reported separately as
`AerodynamicResults::viscous_drag` as well as being folded into `drag`.

## Bodies

The AVL reader stores elliptic body sections from `BODY` and `BSEC` blocks as
`Body` and `BodySection` objects in `Aircraft::bodies`. **These bodies have no
aerodynamic effect.** Zephyr has no source-line or doublet-line body model. To
approximate a fuselage as a lifting shell, define a surface with `NOALBE`.

## Direct meshes

A `SurfaceMesh` is an `(nx+1) × (ny+1)` grid of nodes, row-major, indexed
`i * (ny + 1) + j`, with `i` chordwise from leading to trailing edge and `j`
spanwise (Figure 3).

```rust
use zephyr_vlm::core::Vec3;
use zephyr_vlm::geometry::{MeshInput, SurfaceMesh};

let mut wing = SurfaceMesh::new("Wing", 4, 16);
wing.y_duplicated = true;
for i in 0..=wing.nx {
    for j in 0..=wing.ny {
        let x = i as f64 / wing.nx as f64;
        let y = 5.0 * j as f64 / wing.ny as f64;
        wing.set_node(i, j, Vec3::new(x, y, 0.0))?;
    }
}

let mut input = MeshInput::default();
input.surfaces.push(wing);
input.reference.area = 10.0;
input.reference.chord = 1.0;
input.reference.span = 10.0;
input.reference.moment_reference_point = Vec3::new(0.25, 0.0, 0.0);
input.validate()?;
```

Panels are built from the nodes directly: the bound vortex sits a quarter of the
way from node row `i` to row `i + 1`, the control point three quarters of the
way, and the normal comes from the cell's diagonals. So camber and twist are
whatever the node positions say they are — there is no airfoil to blend and no
twist angle to apply.

<Figure number={3} caption={<>Node indexing of a 3 × 4 direct mesh, with the bound vortex and control point of the panel between node rows 1 and 2. The same construction applies to any swept, tapered or deformed grid.</>}>
  <MeshIndexingFigure />
</Figure>

In an aeroelastic analysis, pass the deformed nodes directly from the
structural solver. Even for the same nominal wing, the resulting lattice can
differ from a section mesh because the node positions determine where each
panel starts and ends.

`SurfaceMesh` fields mirror the surface flags: `component_index`,
`affected_by_freestream`, `has_wake`, `y_duplicated`, `y_duplicate_plane`, and a
`controls` list of [mesh control surfaces](./control-surfaces.md).
`validate()` checks the dimensions and that every coordinate is finite;
`MeshInput::validate` checks every surface and the reference quantities.

Reference quantities travel in `MeshInput::reference`, not on the surfaces.
`ReferenceQuantities::from(&aircraft)` extracts them from a section model, which
is how you move a model from one interface to the other without changing its
normalization.
