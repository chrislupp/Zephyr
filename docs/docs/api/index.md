---
sidebar_position: 1
---

# API Reference

Add the `zephyr-vlm` crate and import it as `zephyr_vlm`. This reference
describes the inputs, conventions, results and cache behavior of the main
types. For complete signatures, see [docs.rs](https://docs.rs/zephyr-vlm) or
run `cargo doc --open` in a checkout.

## Modules

| Module | Contents |
| --- | --- |
| `core` | scalar and vector aliases, constants, `SymmetryType`, `SpacingType` |
| `geometry` | `Aircraft`, `Surface`, `Section`, `Airfoil`, `Body`, and the direct-mesh types |
| `solver` | lattice generation, influence assembly, `VortexLatticeSolver` |
| `aero` | `ForceCalculator`, `StabilityDerivativeCalculator`, and their result types |
| `analysis` | the request-driven `Analysis` interface and half-wing mode |
| `gradients` | analytical kernels, adjoints, `GradientCalculator`, `StripLoadAdjoint` |
| `trim` | constraints and presets, `TrimSolver`, `MeshTrimSolver` |
| `dynamics` | `MassProperties`, `FlightState`, `EigenmodeAnalysis` |
| `io` | `AvlReader`, `MassReader` |
| `viscous` | Bora strip profile drag and its derivatives, behind the default `bora` feature |
| `visualization` | `VtkExporter`, behind the default `vtk` feature |
| `philote` | Philote gRPC disciplines, behind the non-default `philote` feature |
| `error` | `ZephyrError`, `Result`, `ParseLocation` |

## Core types

```rust
use zephyr_vlm::core::{Scalar, Vec3, MatX, VecX};
```

`Scalar` is always `f64`. The vector and matrix types `Vec3`, `Mat3`, `VecX`
and `MatX` are aliases for nalgebra types and support the corresponding
nalgebra operations.

Constants: `PI`, `DEGREES_TO_RADIANS`, `RADIANS_TO_DEGREES`, `EPSILON`
(`1e-12`), `DEFAULT_TOLERANCE` (`1e-10`).

## Two geometry paths

The geometry representation determines which interfaces to use for loads,
gradients, controls and trim.

| | Section model | Direct mesh |
| --- | --- | --- |
| Type | `geometry::Aircraft` | `geometry::MeshInput` |
| Solver | `set_aircraft` | `set_mesh` |
| Forces | `compute_for_aircraft` | `compute_with_references` |
| Gradients | section variables | node coordinates |
| Controls | `ControlSurfaceDefinition` | `MeshControlSurface` |
| Trim | `TrimSolver` | `MeshTrimSolver` |

See [Geometry](../guide/geometry.md) for which to choose.

## Conventions

Section twist and surface incidence use **degrees**. Flight angles and control
deflections use **radians**. All three moment coefficients use the reference
chord. See [Conventions](../getting-started/conventions.md) for axes, signs,
rate normalization and panel ordering.

## Errors

Fallible calls return `Result<T, ZephyrError>`. See [Errors](./errors.md).
