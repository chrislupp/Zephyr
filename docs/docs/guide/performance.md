---
sidebar_position: 13
---

import Figure from "@site/src/components/figures/Figure";
import { SymmetricBlocksFigure, SymmetryWorkFigure } from "@site/src/components/figures/Performance";

# Tuning Performance

For $N$ panels, assembling the influence operators takes $O(N^2)$ kernel
evaluations and factoring the normalwash matrix takes $O(N^3)$ operations. The
$N \times N$ and $3N \times N$ operators together store $4N^2$
double-precision values.

For repeated analyses, start by checking which of these operations you can
reuse or skip.

## Reusing solver state {#first-reuse}

Reuse one solver throughout a flight-condition sweep. Changes to angle of
attack, sideslip, body rates or dynamic pressure preserve the lattice, both
operators, the factorization and all six unit responses. See the cache
invalidation table in [Solver Workflow](./solver-workflow.md).

Limit the calculation to the outputs you need. `GradientCalculator` uses
`OutputSelection` to skip adjoint solves. [Selective
Analysis](./selective-analysis.md) can also skip matrix assembly stages.

## The three symmetry accelerations

All three require surfaces explicitly duplicated about a plane, and they are
independent of one another.

<Figure number={1} caption={<>Work counters for <i>C</i><sub>L</sub> and Trefftz <i>C</i><sub>Di</sub> on an 8 × 32 half-wing mesh mirrored about <i>y</i> = 0, relative to the full solve. Mirror reuse halves the kernel evaluations and nothing else. Half-wing mode also halves the unknowns and the Trefftz interactions and cuts operator storage to a quarter.</>}>
    <SymmetryWorkFigure />
</Figure>

### Mirror reuse

```rust
solver.set_mirror_reuse(true);
```

Influence assembly derives the mirrored half of **both** operators by
reflection instead of evaluating the kernel for it, roughly halving the kernel
evaluations. Results are **bit-identical** to having it off: the fast path is
taken only when assembly can prove the mesh satisfies the reflection identity
exactly, and the horseshoe kernel is reflection-equivariant in floating point by
construction, not merely in exact arithmetic.

A mesh that does not qualify — image planes in use, partially duplicated
geometry, or a mirror plane that is not a pure sign flip — evaluates every entry.
`InfluenceMatrixBuilder::mirror_reuse_applies` reports which happened.

Off by default. `Analysis::set_mirror_reuse` is the same setting on the request
interface.

### Symmetric factorization

```rust
solver.set_symmetric_factorization(true);
println!("{}", solver.symmetric_factorization_applies());
```

When the system matrix is exactly mirror-symmetric it has the block form
$\begin{pmatrix} P & Q \\ Q & P \end{pmatrix}$, whose eigenvalues are those of
$P + Q$ together with those of $P - Q$. Factoring those two half-size systems
costs a quarter of the full factorization, and neither half is worse conditioned
than the full matrix. The transpose has the same structure, so adjoint solves
benefit too.

<Figure number={2} caption={<>The mirror-symmetric system [<i>P</i> <i>Q</i>; <i>Q</i> <i>P</i>], its decoupling into <i>P</i> + <i>Q</i> and <i>P</i> − <i>Q</i> under the symmetric factorization, and the single symmetric block <i>P</i> + <i>Q</i> that half-wing mode keeps. The two half-size factorizations cost a quarter of the full one, and half-wing mode's single factorization costs an eighth.</>}>
    <SymmetricBlocksFigure />
</Figure>

This block structure holds for a mirrored lattice with either zero or
symmetric control deflections. Flight angles and rates affect only the
right-hand side. Antisymmetric deflections, partial duplication and half-wing
models prevent this factorization. The solver then follows the standard LU
path. Check `symmetric_factorization_applies()` to see which path ran.

The two smaller factorizations change the order of elimination. Results can
therefore differ from a full factorization by roundoff.

Off by default.

### Half-wing mode

`SolverMode::HalfWing` in `analysis::Analysis` goes further: it builds only one
semispan's panels and factors $A_{\text{same}} + A_{\text{reflected}}$, so there
is no second set of unknowns at all. Reflected sources still influence the
stored half, as images.

Half-wing mode requires zero sideslip, roll rate and yaw rate, with symmetric
deflections. It rejects requests for antisymmetric derivatives. See [Selective
Analysis](./selective-analysis.md) for the full requirements.

Neither mirror reuse nor symmetric factorization has any effect in half-wing
mode; there are no mirror pairs left to exploit.

A longitudinal trim can run in this mode too:
`MeshTrimSolver::solve_selective`, or the Philote discipline's `trim` option
with `analysis_mode` `half_wing`, keeps every Newton iteration and every
sensitivity on the half system. See [Trim](./trim.md#trim-on-one-semispan).

## The `parallel` feature

```bash
cargo add zephyr-vlm --features parallel
RAYON_NUM_THREADS=10 cargo run --release --example selective_analysis
```

`parallel` multithreads two things through `rayon`:

- influence assembly, over source panels,
- the geometry reverse sweep in the adjoints, over target rows.

Results are **independent of the thread count** and identical to the serial
build. Each source column writes a disjoint slice of the operators and reads
nothing another column writes; the reverse sweep splits rows into a fixed number
of chunks whose partial column sums are added back in chunk order. That is a
design constraint, not an accident — a derivative that changes with the size of
the thread pool is not usable in an optimizer.

Systems with fewer than 128 circulation unknowns use the serial loops: below
that, the coordination costs more than the work. The LU factorization is serial
either way.

The feature deliberately does **not** enable `faer/rayon`. The gemm
cache-blocking parameters differ between its sequential and parallel paths,
which changes the order in which partial panels accumulate in the LU — enough to
perturb the last unit in the last place, and so enough to break the
thread-independence property above.

Off by default, so a standard build is single-threaded.

## Work counters and benchmarks {#measuring-instead-of-guessing}

Use `AnalysisResult::work` to check which operations a request performed.
These counters measure work independently of wall-clock time.

| Field | Counts |
| --- | --- |
| `unknowns` | circulation unknowns solved |
| `operator_bytes` | stored AIC and velocity-operator bytes, excluding the LU |
| `influence_evaluations` | kernel evaluations |
| `factorizations`, `primal_solves`, `adjoint_solves` | linear-algebra calls |
| `velocity_products` | velocity-operator products |
| `near_field_panels`, `moment_panels`, `force_derivative_panels` | integration work |
| `trefftz_interactions` | far-field pair interactions |
| `mach_interactions`, `geometry_interactions` | derivative-stage work |
| `alpha_derivative_panels`, `beta_derivative_panels` | per-input derivative work |

To verify a cache hit, repeat a request with identical inputs. The work
counters should read zero.

```rust
let first = analysis.evaluate(condition, request)?;
let second = analysis.evaluate(condition, request)?;
println!("{:?}", first.work);
println!("{:?}", second.work); // zeros
```

For wall-clock scaling there is a Criterion benchmark that solves a
six-chordwise mesh at spanwise counts from 8 to 96 strips, measuring solver
construction, meshing, assembly, factorization, and the solve together:

```bash
cargo bench --bench analysis_scaling
```

`cargo run --release --example analysis_scaling` runs the same sweep as a plain
CSV-emitting program, mirroring the legacy harness iteration for iteration: one
untimed warm-up, then fifty timed repetitions, with mesh construction outside
the timed region.

Measure your own case. For run times against other vortex-lattice codes on one
reference wing, and how they were measured, see
[Verification & Validation: Performance](../verification/performance.mdx).

## Build settings

Release builds in this workspace use `lto = "fat"` and `codegen-units = 1`.
These settings help the compiler inline the influence kernel across module
boundaries. The assembly loop calls it $N^2$ times, so overlapping independent
operations can reduce the cost of divisions and square roots.

Cargo ignores a library's profile settings when it is consumed as a dependency,
so those settings govern only this workspace's own examples, benchmarks, and
tests. **If you depend on `zephyr-vlm` and care about assembly throughput, set
them in your own release profile.**

```toml
[profile.release]
lto = "fat"
codegen-units = 1
```

Benchmark release builds. Compiler optimizations can change the relative cost
of assembly and factorization.
