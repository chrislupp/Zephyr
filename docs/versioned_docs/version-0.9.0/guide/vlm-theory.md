---
sidebar_position: 1
---

import Figure from "@site/src/components/figures/Figure";
import { HorseshoeFigure, NearFarFigure, SymmetryFigure } from "@site/src/components/figures/VlmTheory";

# VLM Theory

The vortex lattice method models inviscid, incompressible, irrotational flow
around thin lifting surfaces. Zephyr represents each surface as a sheet of
horseshoe vortices. Enforcing flow tangency at the control points gives a
linear system for the vortex strengths. The resulting circulation determines
the aerodynamic loads.

See [Validity and Limits](./limitations.md) for the assumptions behind this
model.

## Discretization

A lifting surface contains `ny` spanwise **strips** of `nx` chordwise
panels each. The far-field integration and the spanwise load report use
the same strips.

- The **bound vortex** lies on the panel quarter chord.
- Two **trailing legs** extend downstream to infinity from its endpoints.
- The **control point** lies at three-quarter chord.
- The **force point** lies at the centre of the bound vortex.

<Figure number={1} caption={<>One panel's horseshoe vortex. Plan view: the bound leg on the panel quarter chord, trailing legs to downstream infinity, and the control point at three-quarter chord. Section: the panels lie on the chord line, and camber enters only through the control-point normal, where flow tangency is imposed.</>}>
  <HorseshoeFigure />
</Figure>

Zephyr uses AVL's CSPACER construction to locate the bound vortices and
control points for each chordwise spacing law. The section lift-slope factor
(`CLAF`) adjusts the effective lift slope by shifting the control point along
the chord.

Local camber slope, section twist and surface incidence rotate the panel
normal. Airfoil thickness affects visualization only.

## The horseshoe velocity

The velocity a unit-strength horseshoe induces at a field point is the
Biot–Savart integral over its three legs. For the bound segment with endpoints
$\mathbf{r}_1$ and $\mathbf{r}_2$ measured from the field point,

$$
\mathbf{v}_{\text{bound}} = \frac{\Gamma}{4\pi}
\frac{(\mathbf{r}_1 \times \mathbf{r}_2)\,(r_1 + r_2)}
     {r_1 r_2\,(r_1 r_2 + \mathbf{r}_1 \cdot \mathbf{r}_2)}
$$

and the two trailing legs contribute their own closed-form terms. Zephyr
evaluates all three in `solver::horseshoe_vortex_velocity`, which is also the
kernel the gradient module differentiates.

Three properties of the kernel affect derivatives and symmetry.

**Core regularization.** A field point on a filament gives an unbounded
velocity. Each evaluation carries a core radius $\epsilon$ that enters as
$\sqrt{d^4 + \epsilon^4}$ in the denominators, which is smooth and keeps the
kernel differentiable everywhere. The radius is derived from panel size, not
from an absolute length, so it scales with the model. A target on the same
component as the source sees $10^{-4}$ of the source width; a target on another
component sees the larger of $10^{-4}$ of the source chord and $10^{-4}$ of the
source width. Because the radius moves with the mesh, the mesh-node, section and
strip-load gradients differentiate it through that width and chord as well as
through the filament endpoints.

**Scale invariance.** The degeneracy tests are dimensionless ratios —
$\sin^2\theta > \varepsilon$ for collinearity rather than a comparison of a
length-to-the-fourth quantity against a fixed epsilon. A model expressed in
millimetres gets the same lattice as the same model in metres.

**Reflection equivariance.** The two trailing legs are summed with each other
before being added to the bound term, and signed zeros are produced by
subtraction rather than unary negation. Floating-point addition is commutative
but not associative, so this is what makes a mirrored panel evaluate
bit-identically to its reflection — which is in turn what lets the mirror-reuse
and symmetric-factorization accelerations be exact rather than approximate.

## Compressibility

Subsonic compressibility is a Prandtl–Glauert correction applied inside the
kernel. With $\beta = \sqrt{1 - M_\infty^2}$, streamwise separations are scaled
by $1/\beta$ before the Biot–Savart evaluation, and the streamwise velocity
component is divided by $\beta$ again. Setting `FlightCondition::mach` to zero
recovers the incompressible kernel exactly.

Mach is a solver-level quantity: changing it invalidates the influence matrices
and their factorization. Mach derivatives are available analytically, and are
assembled from the same kernel rather than by re-solving at a perturbed Mach.

## The linear system

Enforcing flow tangency at every control point gives

$$
\sum_{j=1}^{N} A_{ij}\,\Gamma_j = -\,\mathbf{V}_i \cdot \hat{\mathbf{n}}_i
$$

where $A_{ij}$ is the normalwash the $j$-th unit horseshoe induces along the
$i$-th control point's normal, and $\mathbf{V}_i$ is the onset velocity there:
the unit freestream plus the rotational contribution of the body rates about the
reference point.

Zephyr evaluates induced velocity at two sets of points.

| Operator | Points | Bound legs | Used for |
| --- | --- | --- | --- |
| Normalwash, $N \times N$ | control points | all, including the panel's own | the circulation solve |
| Velocity, $3N \times N$ | bound-force points | the panel's own leg excluded | force velocities |

The panel's own bound leg contributes to the boundary condition at the control
point. At the force point, the velocity induced by that leg is singular, so
the force calculation excludes it. Zephyr assembles both operators in one pass
and differentiates both in the adjoint.

A surface flagged `NOALBE` (`set_affected_by_alpha_beta(false)`) gets a zero
right-hand side; it still induces velocity on everything else and still carries
loads, but the freestream does not drive it.

## Symmetry

Zephyr supports three ways to represent symmetry.

- **`y_duplicate`** on a surface generates a real mirrored copy with its own
  panels and unknowns. The lattice is the full aircraft.
- **`SymmetryConfig`** adds image planes during influence assembly. The images
  contribute velocity but have no unknowns of their own.
- **`SolverMode::HalfWing`** in `analysis::Analysis` keeps only one semispan's
  unknowns and folds the reflected influence into the system matrix, solving
  $A_{\text{same}} + A_{\text{reflected}}$. See
  [Selective Analysis](./selective-analysis.md).

<Figure number={2} caption={<>The three symmetry treatments for <i>N</i> unknowns per half. Filled dots are unknown circulations; open rings in half-wing mode are mirrored panels whose circulation equals that of their starboard counterpart.</>}>
  <SymmetryFigure />
</Figure>

Geometry and strip-load adjoints support explicit duplication but not image
planes: mirror a wing with `y_duplicate` if you intend to differentiate it.

## Loads

Zephyr reports both near-field and far-field loads (Figure 3).

<Figure number={3} caption={<>Where each load integration samples the solution. The near field evaluates the Kutta–Joukowski force at every bound vortex; the far field uses only each strip's net circulation and the wake's trace in the Trefftz plane.</>}>
  <NearFarFigure />
</Figure>

**Near field.** At each bound-force point, the Kutta–Joukowski theorem gives

$$
\mathbf{F}_i = \rho\,\Gamma_i\,(\mathbf{V}_i \times \boldsymbol{\ell}_i)
$$

with $\mathbf{V}_i$ the local velocity from the velocity operator and
$\boldsymbol{\ell}_i$ the bound-vortex vector. This gives all six coefficients
and the full strip-level distribution.

**Far field.** Integration over the trailing wake in the Trefftz plane
gives lift, side force and induced drag from the spanwise circulation
distribution. The induced drag coefficient is

$$
C_{D_i} = \frac{1}{S_{\text{ref}}}\sum_s \Gamma_s\,(w_{y,s}\,\Delta z_s - w_{z,s}\,\Delta y_s)
$$

Far-field drag is less sensitive to chordwise resolution because it depends on
the wake circulation. Its accuracy still depends on spanwise resolution and
spacing. See [Loads and Coefficients](./loads.md) for a convergence
comparison.

## Why this structure matters for gradients

Circulation is the only implicit variable in the aerodynamic solve. The
derivative of a scalar output combines an explicit term at fixed circulation
with the circulation response. One solve with the transposed influence matrix
gives the latter contribution for all design variables.

$$
\frac{dJ}{dx} = \frac{\partial J}{\partial x}\bigg|_\Gamma
+ \boldsymbol{\lambda}^{\!\top}\!\left(\frac{\partial \mathbf{b}}{\partial x} - \frac{\partial A}{\partial x}\boldsymbol{\Gamma}\right),
\qquad
A^{\!\top}\boldsymbol{\lambda} = \frac{\partial J}{\partial \boldsymbol{\Gamma}}
$$

The adjoint reuses the LU factors from the circulation solve. For a given
scalar output, the number of adjoint solves stays the same as the number of
design variables grows. See [Analytical and Adjoint
Gradients](./automatic-differentiation.md).
