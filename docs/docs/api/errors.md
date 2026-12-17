---
sidebar_position: 17
---

# Errors

Fallible calls return `zephyr_vlm::Result<T>`, an alias for
`Result<T, ZephyrError>`. `ZephyrError` implements `std::error::Error` through
`thiserror`, so it composes with `anyhow`, `?`, and the rest of the ecosystem
normally.

```rust
use zephyr_vlm::{Result, ZephyrError, io::AvlReader};

fn load(path: &str) -> Result<()> {
    match AvlReader::new().read_path(path) {
        Ok(aircraft) => { let _ = aircraft; Ok(()) }
        Err(ZephyrError::Parse { location, message }) => {
            eprintln!("{location}: {message}");
            Ok(())
        }
        Err(other) => Err(other),
    }
}
```

## Variants

| Variant | Raised when |
| --- | --- |
| `Io { path, source }` | a file could not be read or written; the path is kept |
| `Parse { location, message }` | text input was invalid; `location` carries the path and line |
| `InvalidGeometry(String)` | an aircraft, airfoil, or adjoint configuration is unusable |
| `InvalidMesh(String)` | a direct mesh is invalid, or does not describe the solved lattice |
| `InvalidFlightCondition(String)` | a non-finite or out-of-range condition, or an unknown control name |
| `InvalidTrim(String)` | a trim problem is misconfigured — not square, or a control not owned |
| `TrimFailed(String)` | a trim solve did not converge |
| `SingularSystem` | the aerodynamic system is singular or ill-conditioned |
| `Eigensolver(String)` | the eigensolver failed, or its inputs were rejected |
| `InvalidSolution` | a valid, matching aerodynamic solution was required |
| `FeatureDisabled(&'static str)` | a call needs a Cargo feature this build does not have |

## `ParseLocation`

```rust
// `location` is the ParseLocation from a ZephyrError::Parse.
if let (Some(path), Some(line)) = (&location.path, location.line) {
    eprintln!("{}:{line}", path.display());
}
```

The path and 1-based line number are separate fields. Use them to group errors
by file or navigate to a source line. `Display` includes both in the error
message.

Constructors, for code building on the readers: `ZephyrError::io`,
`ZephyrError::parse`, `ZephyrError::parse_path`, and `with_source_path`, which
attaches a path to an error raised by a text parser.

## Checking result status {#things-that-are-not-errors}

Two APIs report failure through the returned value.

- **Section trim.** Check `TrimResult::status` before using the last iterate.
  `TrimSolver` returns it even when convergence fails. `MeshTrimSolver` returns
  an error on failure.
- **Force integration.** Check `AerodynamicResults::is_valid` before
  interpreting zero loads. An invalid result has all fields set to their
  defaults.

## Mach and validity

`VortexLatticeSolver::solve` returns `InvalidFlightCondition` for non-finite
angles, rates, Mach number or dynamic pressure. Mach must satisfy $0 \le M <
1$, and dynamic pressure must be nonnegative.

[`ZephyrError` rustdoc](https://docs.rs/zephyr-vlm/latest/zephyr_vlm/error/enum.ZephyrError.html)
