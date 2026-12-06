# Performance opportunities

An audit of where Zephyr spends its time and what could make it faster, with
each opportunity backed by a measurement or by an operation count taken from
the code. [Implementation status](#implementation-status) records what has
been built since, what it measured, and what was tried and dropped.

The goal it serves: the fastest vortex-lattice code available, in safe Rust,
in double precision, without giving up the reproducibility the crate already
promises.

## Summary

Three findings carry most of the available speed.

1. **The influence kernel is limited by divisions and square roots, and most
   of them can be removed or packed without changing a single bit.** One
   kernel evaluation performs 19 of them. A prototype that packs four targets
   per step and skips the square roots whose core-radius term is lost to
   rounding runs 2 to 2.9 times faster than the current assembly pass and
   reproduces every matrix entry bit for bit.
2. **Two of the three stored operators need not be stored for a single
   evaluation.** One is never read and the other is read once. Skipping them
   cuts memory at 8192 panels from 4.3 GB to 1.1 GB and removes about a fifth
   of the remaining assembly time.
3. **The factorization is the wall past about 2000 panels, and under threads
   well before that. It has three exits.** A Krylov solve on the stored matrix was 5.6 to 6.9 times faster
   than the serial LU for one right-hand side; the LU itself can run in
   parallel reproducibly if its degree is fixed; and trim can stop
   refactorizing on every control change.

The reverse (gradient) sweep costs more than the whole function evaluation and
has had the least kernel-level attention; the same three kernel techniques
apply to it.

Which of these matter depends on the problem size. Up to about 1000 panels,
the range aerostructural optimization usually runs in, only the kernel work
pays: the factorization is a few percent of the time and the direct solve is
already the right one. See [Small problems](#small-problems-up-to-about-1000-panels).

## Implementation status

The first pass was held to one rule: no result bit may change. The second
added shared reciprocals to the influence kernel, which changes rounding and
nothing else, under a bound that is tested. Everything below was timed by
alternating a build of the previous code with a build of the new code, or by
timing both in one process, so both saw the same machine state. That matters
on this machine, whose speed moves by about 40% between runs.

### Implemented: A1 and A2 for the influence kernel

`src/solver/lanes.rs` and `src/solver/kernel.rs` hold the kernel written once
for one lane or four, and the packed column fill. `InfluenceMatrixBuilder` and
the half-wing assembly in `analysis::operator` run on it, which covers the
solver, `Analysis` in both modes, image planes, mirror reuse and `parallel`.
The packed arithmetic is the `wide` crate, already in the dependency graph
through nalgebra.

Every operator entry is the bits it was. The tests check:

- the kernel against `horseshoe_vortex_velocity`, one lane and four, on
  randomized, degenerate and extreme-scale inputs, including lanes that share
  nothing and steps where every lane takes the shortcut together;
- both operators of both passes against the previous per-entry assembly, kept
  verbatim in the tests: panel counts that are not a multiple of four, three
  components, Mach 0 and compressible, mirror reuse on and off, and all nine
  combinations of y and z image planes, including the rule that drops a
  symmetric image's bound segment at a coincident bound centre;
- the identity `sqrt(fl(x·x)) == x` itself, on random values in every binade
  and on the values nearest each power of two and each `sqrt(2)·2^k`;
- all of it again under `-C target-cpu=native`, which exercises the 256-bit
  implementation.

Milliseconds, one thread, `Analysis::from_mesh` plus one `evaluate`, with
this step alone:

| Panels | Function before | after | ratio | Gradient before | after | ratio |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 24 | 0.233 | 0.139 | 1.68 | 0.790 | 0.702 | 1.13 |
| 80 | 2.74 | 1.39 | 1.97 | 8.00 | 6.89 | 1.16 |
| 160 | 11.5 | 6.08 | 1.89 | 21.9 | 18.4 | 1.19 |
| 300 | 29.8 | 16.0 | 1.86 | 77.8 | 66.1 | 1.18 |
| 512 | 93.5 | 52.8 | 1.77 | 236 | 200 | 1.18 |
| 1024 | 443 | 277 | 1.60 | 1003 | 838 | 1.20 |
| 2048 | 2215 | 1550 | 1.43 | 4596 | 3918 | 1.17 |

Half-wing mode gains the same: 1.6 to 2.1 times on a function evaluation and
1.14 to 1.20 on one with gradients. The gain on a function evaluation falls
with size because the factorization, which is untouched, takes a growing
share. The gain on a gradient evaluation is all from assembly: the reverse
sweep is unchanged.

### Implemented: B4 for the influence kernel

Shared reciprocals, with rounding-level changes approved on the condition
that the math is untouched and the rounding error is bounded.

Each quotient `x / d` is `x * r`, and the reciprocals of several denominators
come from one division of their product. Two divisions per kernel remain: one
for the bound segment, whose two quotients are put over their common
denominator, and one for the four denominators of the trailing legs. The
packed kernel runs 1.44 times faster at Mach 0 and 1.56 times faster in
compressible flow, timed against the divided form in one process, at every
size from 24 to 1024 panels.

With both steps, against the original code:

| Panels | Function before | after | ratio | Half-wing function ratio | Gradient ratio |
| --- | ---: | ---: | ---: | ---: | ---: |
| 24 | 0.233 | 0.119 | 1.96 | 1.88 | 1.16 |
| 80 | 2.75 | 1.18 | 2.34 | 2.74 | 1.21 |
| 160 | 11.5 | 5.13 | 2.24 | 2.50 | 1.23 |
| 300 | 29.8 | 13.7 | 2.18 | 2.61 | 1.22 |
| 512 | 93.7 | 46.0 | 2.04 | 2.55 | 1.22 |
| 1024 | 441 | 249 | 1.77 | 2.38 | 1.24 |
| 2048 | 2212 | 1439 | 1.54 | 2.12 | 1.21 |

**What is still exact.** A packed step returns the scalar kernel's bits. The
kernel is equivariant under a `y` reflection bit for bit, so mirror reuse
still returns the bits of full evaluation. The public
`horseshoe_vortex_velocity` is the same kernel, so everything that compares
assembly with it compares like with like.

**What changed, and by how much.** The divided kernel is kept in the tests,
and three independent measurements bound the change:

- *A certified bound.* Both kernels run through an arithmetic that carries a
  rigorous error bound with every value. Over twelve million components of
  randomized and degenerate inputs, at length scales from `1e-30` to `1e30`,
  the two kernels always agree to within their bounds. The shared-reciprocal
  kernel's bound is at most 35.7 units of roundoff (`2⁻⁵³`) of the terms
  summed, against 27.3 for the divided kernel. For any single component the
  ratio of the two bounds is at most 2.13; both are a few parts in 10¹⁶.
- *The bounds against the truth.* Each kernel's actual error, measured
  against the formula in twice the precision, lies within its certified
  bound, for every component checked.
- *Actual error on a lattice.* For every pair of a wing-and-tail lattice,
  both passes, Mach 0 and 0.8, relative to the pair's largest velocity
  component: largest error `1.82e-12` with shared reciprocals against
  `1.91e-12` with divisions; root mean square `8.92e-14` against `8.91e-14`.
  The two kernels differ by `8.2e-15` in the root mean square.

So the kernel is exactly as accurate as it was. The lattice numbers also show
something that was true before and is unchanged: an influence coefficient is
not good to sixteen digits. Far from a panel the bound segment's two quotients
nearly cancel, and that leaves the formula about eleven digits in its worst
far-field pair and thirteen on average, in either form.

**Two forms that were tried and rejected.** Sharing the reciprocal of each
denominator separately kept five divisions and gained only 1.12 to 1.21
times. Rewriting the trailing legs' `1 - cos` without its subtraction removed
a cancellation, but in the ordinary case it used more inexact quantities than
the subtraction does and raised the certified bound by a factor of four.

**Three tests were adjusted.** Each compares an exact derivative with a
centered finite difference whose true value is zero by symmetry or sits at the
difference quotient's rounding noise (about `1e-10` at steps of `1e-6` and
`1e-7`), with an absolute tolerance of `1e-12`. They passed only because the
divided kernel happened to round two nearly mirrored evaluations identically.
The two test points are not exact mirror images in floating point. Each
tolerance now includes the quotient's rounding noise explicitly.

Fat LTO no longer affects assembly. Function and gradient evaluations
measured the same with `lto = "fat"`, `codegen-units = 1` and with the release
defaults.

### Tried and dropped: A4

Two versions of A4 were built for the derivative kernel. Both were verified
bit-identical against a frozen copy of the original kernel and of the original
sweeps. Neither was kept.

- **Four sources per packed step.** The reverse sweep ran 1.5 times *slower*.
  The derivative kernel's left and right endpoint halves already fill two-lane
  instructions: the compiler pairs them, and the scalar constructor contains
  11 packed and 10 scalar divide and square-root instructions. Four lanes on a
  two-lane target therefore execute as many instructions as before, and add
  the cost of unpacking about 45 terms per kernel for the scalar contractions
  that follow. It would pay only where one instruction carries four lanes.
- **The exact reductions alone** (unit Prandtl–Glauert factor, core terms lost
  to rounding). Head to head on far-field geometry the kernel was 16 to 18%
  faster. In the sweep that was nothing measurable below 1000 panels and about
  6% at 1024 and 2048. On a small lattice most pairs are near-field, where the
  square-root shortcut does not apply, and removing the divisions by one
  bought only about 5%. That did not justify some 400 lines and a 770-line
  frozen oracle.

One lesson from it applies to any future shortcut. A branch around a *single*
division or square root does not survive compilation: the compiler turns it
into a selection and executes the operation regardless. The first version of
the reductions measured no gain at all for that reason. A shortcut has to
guard several such operations, as the packed kernel's do, or be compiled out
by a const generic.

### Open, and each a decision

Nothing further can be had from the reverse sweep without moving a last bit.

- **A5, halving the sweep on a mirrored lattice,** cannot be bit-identical
  after all. The derivative kernel is not reflection-equivariant in floating
  point (its left and right sums associate differently), and reflected
  contributions would be accumulated in a different order. It is exact
  mathematics under an exactly symmetric solution, and equal to rounding in
  results. Half-wing mode already gives this saving today where its
  restrictions are acceptable: 30 ms against 66 ms at 300 panels.
- **B1, unit induced velocities,** changes the last bits of the induced
  velocity on every path that reuses a solver.
- **B4 for the derivative kernel.** The influence kernel now shares
  reciprocals; the derivative kernel behind the reverse sweep does not. It is
  where the remaining gradient time is: sixteen of its divisions are in the
  trailing-leg terms and are built from two denominators each. It needs the
  same certification, which means writing its shared terms against the lane
  interface so the bound arithmetic can run on them.

Not started: A3 and A6.

## How to read this

Terms used throughout:

- **N** is the number of panels (circulation unknowns).
- A **kernel** is one evaluation of `horseshoe_vortex_velocity` for one field
  point and one source panel. Assembly makes 2N² of them: N² at control points
  for the normalwash matrix and N² at bound-vortex centres for the force
  velocities.
- A **divider operation** is a division or a square root. Both run on the
  CPU's divider unit, which is an order of magnitude slower than a multiply
  and is what the kernel waits on.

Every claim carries one of three labels:

- **Measured**: a prototype was built and timed for this audit.
- **Derived**: counted or reasoned from the source; not timed.
- **Not measured**: plausible, stated so it is not forgotten, no evidence yet.

Opportunities are grouped by what they do to results, because that decides how
much review each needs:

- **Group A, bit-identical.** Every output keeps its exact bits.
- **Group B, equal to rounding.** Results move in the last few units of the
  last place, as `set_symmetric_factorization` already does. Each needs the
  same kind of decision that option got: opt-in, or a deliberate one-time
  change.
- **Group C, a different method.** Tolerance-controlled approximations.

## Constraints that shape the options

- `unsafe_code` is forbidden in the crate. Dependencies may contain it, as
  `faer` does.
- Double precision throughout.
- Serial and `parallel` builds return identical bits, at every thread count.
- Mirror reuse returns the bits of full evaluation.
- The frozen v0.2.0 parity fixtures are compared with tolerances
  (`tests/solver_parity.rs` uses `1e-6`), and no test pins a result to a
  literal bit pattern. Tests that compare bits compare two code paths with
  each other. A Group B change to the kernel therefore keeps those tests
  meaningful as long as both paths use the changed kernel.

## Where the time goes

### Method

All timings are from one machine: a 2012 dual-socket Intel Xeon E5-2650
(Sandy Bridge, 2.0 GHz, AVX but no AVX2 or FMA), Linux, Rust 1.93.1,
`lto = "fat"`, `codegen-units = 1`, one thread unless stated. Each figure is
the fastest of one to three repetitions. The wing is the solver-comparison
wing from `benchmarks/solver-comparison` (tapered, 25° sweep, duplicated about
y = 0), at Mach 0 unless stated.

This is not the Apple M1 Pro that the published comparison uses. Ratios
between stages will differ there. This CPU's divider is slow by current
standards, so the kernel's share of the time is probably larger here than on
newer hardware. The operation counts and the
bit-identity results do not depend on the machine. Hardware performance
counters were not available, so attribution inside a stage comes from timing
prototypes rather than from sampling.

### Stages

Milliseconds, one thread.

| Panels (chordwise × spanwise per side) | 256 (8 × 16) | 1024 (8 × 64) | 2048 (16 × 64) |
| --- | ---: | ---: | ---: |
| Lattice generation | 0.03 | 0.12 | 0.50 |
| Control-point pass (normalwash + velocity operator) | 13.7 | 218 | 664 |
| Bound-centre pass (velocity operator) | 11.0 | 131 | 552 |
| LU factorization | 3.8 | 131 | 961 |
| Solve, six right-hand sides | 0.31 | 6.5 | 38 |
| Solve, one right-hand side | 0.07 | 0.64 | 4.2 |
| Velocity operator × circulation | 0.14 | 2.5 | 10.6 |
| Near-field forces and Trefftz plane | 0.04 | 0.42 | 0.44 |

The LU reached 7.4 s at 4096 panels, cubic as expected. One kernel costs 130
to 220 ns on this CPU depending on the lattice, which is consistent with a
divider whose latency depends on the operand values.

### Whole evaluations

`Analysis::from_mesh` plus one `evaluate`, as the benchmark adapter does it.
"Gradient" adds lift and near-field induced drag with respect to alpha and
every mesh node.

| Panels | 256 | 1024 | 2048 |
| --- | ---: | ---: | ---: |
| Function | 30.6 | 443 | 2228 |
| Function, mirror reuse + symmetric factorization | 17.2 | 230 | 1032 |
| Function, half-wing mode | 12.4 | 154 | 685 |
| Gradient | 108 | 1072 | 4670 |
| Gradient, mirror reuse + symmetric factorization | 95 | 845 | 3437 |
| Gradient, half-wing mode | 62 | 481 | 2035 |

Two things follow.

Assembly dominates a function evaluation up to about 2000 panels, and the LU
dominates beyond. At 2048 panels the split is 55% assembly, 43% LU.

The reverse sweep (gradient minus function) takes 2.4 s at 2048 panels, more
than the function evaluation it belongs to. It evaluates 2N² derivative
kernels at about 290 ns each. Mirror reuse does not touch it: the
opt-in settings save 1.2 s of function time and nothing in the sweep.

### Threads

The `parallel` feature at 2048 panels, milliseconds:

| Threads | 1 | 8 | 16 |
| --- | ---: | ---: | ---: |
| Function | 2264 | 1202 | 1133 |
| Function, mirror reuse + symmetric factorization | 1080 | 338 | 293 |
| Gradient | 4951 | 1839 | 1976 |

Assembly and the reverse sweep scale; the factorization does not, because it
is serial by design. At eight threads its 961 ms is 80% of a function
evaluation, and doubling the threads again saves 70 ms. The block
factorization, whose two halves run concurrently, is why the second row keeps
scaling. Under threads the solve stage is nearly all that is left to win.

## Group A: bit-identical

### A1. Remove the divider operations that cannot change the result

*Measured. Scalar: 1.25 to 1.4 times faster per kernel. Bit-identical on
every entry and on 20 million randomized kernel inputs.*

`horseshoe_vortex_velocity` (`src/solver/influence.rs`) performs nine square
roots and ten divisions. Two families of them are provably no-ops for most
pairs.

**Divisions by a unit Prandtl–Glauert factor.** Three divisions are by
`prandtl_glauert_factor`. At Mach 0 the factor is exactly 1.0, and `x / 1.0`
is `x` exactly, so the incompressible case can skip all three. The factor is
constant across an assembly pass, so the choice is made once outside the loop
(a const generic in the prototype), not per pair.

**Square roots of a core term lost to rounding.** Seven of the nine square
roots exist only to add the Leishman core radius:

```text
(a·a² + c⁴)^(1/4)            two endpoints, two square roots each
sqrt(|a×b|⁴ + L⁴ c⁴)         bound segment
sqrt((y² + z²)² + c⁴)        two trailing legs
```

When the core term is smaller than half a unit in the last place of the term
it is added to, the sum is the first term unchanged, and the root has a closed
form that needs no square root:

```rust
let a4 = a_sq * a_sq;
let sum = a4 + core_4;
// sqrt(sqrt(a4)) == sqrt(a_sq) == a_mag, which is already computed.
let exact = sum == a4 && a4 >= f64::MIN_POSITIVE;
let root_a = if exact { a_mag } else { sum.sqrt().sqrt() };

let c4 = cross_sq * cross_sq;
let sum = c4 + length_sq * length_sq * core_4;
let exact = sum == c4 && c4 >= f64::MIN_POSITIVE;
let den = if exact { cross_sq } else { sum.sqrt() };

let q = axis_sq * axis_sq;
let sum = q + core_4;
let exact = sum == q && q >= f64::MIN_POSITIVE;
let leg_den = if exact { axis_sq } else { sum.sqrt() };
```

The identity behind it is that in binary floating point `sqrt(x * x)` returns
`|x|` exactly whenever the square neither overflows nor underflows (S. Boldo,
"Stupid is as stupid does: taking the square root of the square of a
floating-point number", 2015). The `MIN_POSITIVE` guard excludes the underflow
case. The test is a comparison of two values the kernel already has.

A pair qualifies when the field point is farther than about 11 600 core radii
(2^13.5) from the feature in question: an endpoint, the bound line, or a
trailing leg. With the default radius of 10⁻⁴ panel widths that is 1.2 panel
widths. Nearly every pair qualifies for the endpoint roots. The bound-segment
root fails for targets near the line through the source's bound vortex, which
on a straight-swept wing is its own and adjacent chordwise rows. The
trailing-leg roots fail for targets in its own and neighbouring strips.

A far-field pair at Mach 0 then costs 2 square roots and 7 divisions instead
of 9 and 10.

### A2. Evaluate four targets per step

*Measured. With A1: 2.0 to 2.3 times faster per kernel, bit-identical, using
only two-wide SSE2 on this CPU. Wider vectors: not measured.*

For a fixed source panel the inner loop over targets is independent work, so
it can be packed. Packed IEEE division, square root, multiply and add round
each lane exactly as the scalar instruction does, and Rust never contracts a
multiply and an add into a fused operation unless asked. A packed kernel that
performs the scalar kernel's operations in the scalar kernel's order therefore
returns its bits. The prototype confirms this: zero differing entries in both
the velocity operator and the normalwash matrix at 1024, 2048 and 4096 panels
at Mach 0, and at 1024 panels at Mach 0.5.

Nanoseconds per kernel in the control-point pass, storing both outputs:

| Variant | 1024 panels | 2048 panels | 4096 panels |
| --- | ---: | ---: | ---: |
| Current assembly | 146–209 | 146–158 | 148–160 |
| A1 alone (scalar) | 105 | 117 | 118 |
| Packed, full kernel | 78 | 87 | 86 |
| Packed, A1 shortcut where a group of four qualifies | 65 | 70 | 75 |

What the implementation needs:

- **Targets in structure-of-arrays form.** Separate `x`, `y`, `z` slices
  replace the 56-byte `Target` records. Under a mirror plan the slices hold
  only the original rows.
- **Selects in place of branches.** The kernel's three guards (`a_sq > 0`,
  `b_sq > 0`, the collinearity test) become masks; the guarded value is
  computed in every lane and discarded where the scalar code would not have
  computed it. A discarded lane may hold an infinity or a NaN, which is
  harmless.
- **The A1 shortcut per group.** Test the five "core term lost" conditions for
  all four lanes; take the reduced kernel when all pass, the full kernel
  otherwise. On the benchmark wing 71 to 85% of groups pass, rising with N.
  Finer-grained selection (per root rather than per group) would raise that.
- **One scalar patch per column.** The bound-centre pass excludes the bound
  segment only where target and source are the same panel. Evaluate the column
  with the segment included and overwrite that one entry with the scalar
  kernel.
- **A constant core radius per batch.** The radius depends on whether target
  and source share a component. Panels of a component are contiguous, so
  batches can be cut at component boundaries.

**How to get the vector instructions in safe Rust.** Stable Rust has no
portable SIMD type, and auto-vectorization is not dependable here: LLVM
declined to vectorize the branch-free loop for baseline x86-64 and for this
CPU ("the cost-model indicates that vectorization is not beneficial") and
vectorized it four wide for `x86-64-v3`. Two crates give explicit vectors
behind a safe API:

- `pulp` is already in the dependency graph through `faer`, and selects the
  instruction set at run time, so one binary uses AVX2, AVX-512 (behind a
  feature) or NEON where present. Recommended. Its x86 tiers start at AVX2;
  check what an older x86 machine falls back to.
- `wide` picks the instruction set at compile time. The prototype used it; it
  is the smaller change and the right tool for a first proof.

On AVX2 and AVX-512 machines four or eight lanes share one divider pass, so
the gain should exceed what two SSE2 lanes show here. On Apple silicon NEON is
two lanes wide. None of these was available to measure. Building with
`-C target-cpu=native` gave no gain on this CPU, which executes a 256-bit
divide as two 128-bit halves.

### A3. Do not store operators that nothing reads

*Measured: assembling only the N × N normalwash matrix ran at 55 ns per kernel
against 70 with the 3N × N operator stored alongside, a further 1.27 times.
Memory: derived.*

Assembly always writes three operators. Their sizes at 8192 panels:

| Stored | Bytes | At 8192 panels |
| --- | --- | ---: |
| Normalwash matrix | 8 N² | 0.54 GB |
| Control-point velocity operator | 24 N² | 1.61 GB |
| Bound-centre velocity operator | 24 N² | 1.61 GB |
| LU factors | 8 N² | 0.54 GB |
| Total | 64 N² | 4.29 GB |

The performance guide already says memory is the first wall. The two velocity
operators are six-sevenths of what assembly allocates.

**The control-point velocity operator** is read in four places: recontracting
with rotated normals when a control is deflected (`matrix_for_normals`,
`contract_if_rotated`), control derivatives, the normal cotangent of the
geometry sweep, and the public `control_velocity_matrix()` accessor. A mesh
without control surfaces, evaluated without geometry gradients, writes 24 N²
bytes and never reads them.

The change is to contract with the normal as each column is produced and keep
only the normalwash matrix, building the full operator on first use, which
returns the same bits. `Analysis` can tell from its request whether anything
will read it. For `VortexLatticeSolver`, whose accessor returns a reference,
a `OnceLock` filled on first access keeps the signature.

The geometry sweep is the one reader that could avoid the operator
altogether. It evaluates the control-point kernel for every pair and holds
the terms the velocity is made of, though assembling the velocity from them
rounds differently from the primal kernel, so that variant belongs to
Group B.

**The bound-centre velocity operator** is read as `V Γ` (the induced velocity)
and as `Vᵀ s` (the adjoint's velocity seed). When a geometry is evaluated at
one flight condition, which is every optimizer iteration, both products can be
accumulated in one pass over the kernels after the circulation is known,
without storing the operator: the seed `s` depends on the circulation and the
geometry, not on the induced velocity. That costs the same N² kernels as
assembling it and saves the 24 N² bytes and the traffic of writing and
re-reading them.

The stored operator still wins when one geometry is evaluated at several
conditions: a product on the stored matrix takes 10.6 ms at 2048 panels
against roughly 250 ms to re-evaluate the kernels. So this is a choice by
workload, made from the request: store when the solver is reused, stream when
it is not.

Row sums accumulated in column order are the sums a column-major
matrix–vector product forms, the argument `gradients/mach.rs` already makes
and tests for the Mach derivative. The same test would establish bit-identity
here.

With neither operator stored, 8192 panels needs 1.07 GB instead of 4.29 GB,
and the same memory holds twice the panel count.

### A4. Give the derivative kernel the same treatment

*Derived from operation counts. Since built and measured: it does not pay on
two-lane hardware. See [Implementation status](#implementation-status).*

The reverse sweep spends about 290 ns per derivative kernel (measured as
gradient time minus function time, over 2N² kernels). One
`HorseshoeDerivatives::new` with one endpoint VJP and the core derivative
performs about 38 divider operations:

| Where | Square roots | Divisions |
| --- | ---: | ---: |
| `Geometry::new` | 2 | 2 |
| `BoundTerms::new` | 5 | 5 |
| `LegTerms::new`, two legs | 2 | 16 |
| `endpoint_vjp` (`effective_seed`, four `scale_x`) | 0 | 5 |
| `core_derivative` | 0 | 1 |

Three bit-identical reductions apply:

- **Unit Prandtl–Glauert factor.** Eight of the divisions are by the factor.
  At Mach 0 all eight are exact no-ops.
- **Core term lost to rounding.** Seven of the nine square roots are the
  regularized roots of A1 and take the same shortcut. Only the root itself is
  replaced; the derivative formulas keep their `core_4` terms, which are
  multiplications.
- **Packing.** The sweep fixes a target row and walks the sources, so the
  batch runs over sources, with source endpoints and radii in
  structure-of-arrays form.

Together the first two leave about 23 divider operations of 38 for a far-field
pair at Mach 0. A fourth reduction, sharing reciprocals in `LegTerms`, changes
rounding and is listed as B4.

### A5. Halve the reverse sweep on a mirrored lattice

*Derived. Not prototyped.*

Mirror reuse halves the kernels of assembly and nothing in the reverse sweep.
The sweep has the same symmetry: when the geometry is mirrored and the
circulation and an output's adjoint are each symmetric or antisymmetric, the
contributions of a mirrored target row are the reflections of its partner's.
Sweeping only original rows and reflecting halves the 2N² derivative kernels.

To stay bit-identical it needs the circulation and adjoint to be symmetric
*exactly*, checked as the mirror plan and the block factorization check their
preconditions. The block factorization provides that: a symmetric right-hand
side makes the difference system's right-hand side exactly zero, so both
halves of the solution are the same bits. Under the full LU the two halves
agree only to rounding, and the sweep would fall back to all rows.

Half-wing mode already avoids the mirrored half altogether (2035 ms against
3437 ms at 2048 panels). This would bring full mode with both opt-in settings
close to it, without half-wing mode's restrictions on sideslip and
antisymmetric outputs.

### A6. Smaller items

*Measured where a figure is given.*

- **A second pass to check finiteness.** `solve_selective`
  (`src/solver/vlm.rs`) scans the N × N matrix with `is_finite` after the
  builder has already accumulated that flag during assembly;
  `analysis::operator::assemble` discards it. Returning the flag, and
  accumulating it in the half-wing and recontraction paths, removes the scan.
- **Row-wise reads of a column-major operator.** The `Input::Control` branch
  of `evaluate_implicit` (`src/analysis/derivatives.rs`) forms
  `control_velocity_matrix().rows(3 * i, 3) * circulation` for each panel, and
  repeats it for every output and control requested. Each is a strided walk
  across every column: 62.9 ms at 2048 panels against 10.8 ms for one product
  over the whole operator. `geometry_reverse` already forms that product once,
  and `control_residual_derivative` forms it once per control name. Computing
  it once per solution and sharing it serves all three.
- **`matrix_for_normals`** (`src/solver/vlm.rs`) builds the deflected matrix
  through `MatX::from_fn` with three bounds-checked lookups per entry.
  `contract_if_rotated` in `src/analysis/operator.rs` does the same
  contraction over slices in the same order. Small next to the factorization
  that follows it.
- **Buffer reuse across geometry updates.** `rebuild_aic` allocates fresh
  operators for every new geometry and frees the old ones. Zero-filling costs
  about 2% of a pass (4.5 ms of 218 at 1024 panels); writing into the existing
  buffers when the size is unchanged removes it. Smaller still after A3.

## Group B: equal to rounding

### B1. Unit induced velocities

*Measured: 10.8 ms per condition becomes 0.10 ms at 2048 panels, after a
one-time 43 ms.*

`VortexLatticeSolver::solve` on a cached factorization spends nearly all of
its time in one product, the 3N × N velocity operator times the circulation. Without
deflections the circulation is a combination of the six unit responses, so the
induced velocity is the same combination of six precomputed vectors:

```text
V (Σ c_k Γ_k) = Σ c_k (V Γ_k)
```

Forming `V [Γ_u … Γ_r]` once when the unit responses are solved turns every
later condition into six scaled vector additions. The deflected system has its
own six units (`solution_units`) and takes the same treatment.

This helps exactly the workloads that reuse a solver: alpha, beta and rate
sweeps, polars, trim iterations that move only angles and rates, and
`StabilityDerivativeCalculator`. It also makes the stored bound-centre
operator redundant for those workloads once the six vectors exist, which
combines with A3.

The two sides of the identity round differently, so the induced velocity
changes in its last bits.

### B2. Update, rather than refactorize, for a control deflection

*Derived. Not prototyped.*

`TrimSolver::solve` calls `VortexLatticeSolver::solve` once per Newton
iteration. Whenever a control deflection has changed, that rebuilds the
deflected matrix, factorizes it at O(N³), and solves six unit responses.

A deflection rotates the normals of the panels on that control and nothing
else, so it changes only those rows of the matrix. With `k` such panels, `E`
the N × k matrix selecting them and `D` the k × N change in their rows,

```text
A' = A + E D
A'⁻¹ b = y − Z (I + D Z)⁻¹ D y,     y = A⁻¹ b,     Z = A⁻¹ E
```

`Z` depends only on which panels a control can move, so it is computed once
per lattice with `k` solves on the existing factorization. Each new deflection
then costs O(k N) to form `D` from the control-point velocity operator,
O(k² N) for `D Z`, O(k³) to factorize the k × k system, and one ordinary solve
per right-hand side. Transposed solves for the adjoints follow from the
transposed identity.

At 2048 panels with a tenth of them on controls that replaces a 961 ms
factorization with tens of milliseconds. The saving shrinks as `k` grows and
is gone by the time about half the panels sit on moving controls.

### B3. Factorize in parallel at a fixed degree

*Measured: reproducible across thread-pool sizes; 1.9 times faster at degree
8 and 3.3 times at degree 32 on this machine at 2048 panels.*

The `parallel` feature leaves the LU serial because `faer`'s parallel path
changes the last bit. That was confirmed: the sequential path and parallel
degrees 1, 2, 3, 4, 8, 16 and 32 gave eight different sets of bits.

But the bits depend on the *degree passed to faer*, not on the number of
threads that run it. `Par::rayon(4)` returned the same checksum under thread
pools of 3, 11 and 32 threads, and `Par::rayon(8)` likewise. Factorizing at a
fixed degree chosen by the crate, rather than at the pool size, therefore
keeps "independent of the thread count" intact.

What it gives up is "identical to the serial build" for the factorization: a
build without `rayon` cannot take the parallel path. Two ways to handle that,
both a project decision:

- make the fixed-degree factorization an opt-in setting beside
  `set_symmetric_factorization`, documented the same way; or
- accept one deliberate change of the `parallel` build's last bits.

Caveats. The test ran on `faer`'s generic matmul backend; machines with AVX2
and FMA use a different backend (`private-gemm-x86`) and the check must be
repeated there. `faer` already picks that backend from the CPU's features at
run time, so the factorization's bits can differ between machines today.
Scaling on this two-socket machine was poor and says little about others.

The block factorization already runs its two halves concurrently under
`parallel`, which is reproducible and worth 2 on top of its 4.

### B4. Share reciprocals in the kernels

*Measured as a throughput bound only: 33 to 41 ns per kernel, 3.6 to 4.4 times
the current rate. Accuracy of the rewrite: not validated.*

After A1 a far-field kernel still performs seven divisions. Algebra can fold
them:

```text
(n_b / |b| + n_a / |a|) / |a×b|²     three divisions   →   one
(1 − a_x / |a|) / (a_y² + a_z²)      two per leg       →   shared reciprocals
```

A prototype with three square roots and two divisions per kernel reached 33
to 41 ns. It applied the core-free form everywhere, including the near field
where the core matters, so its figure shows what the operation count buys and
nothing about accuracy. A real version would use it only where A1's
conditions hold.

`LegTerms::new` in `src/gradients/biot_savart.rs` has the same opening on a
larger scale: its eight divisions per leg are all built from two quantities,
the endpoint distance and the regularized distance from the leg's axis.

Every influence entry moves by a rounding error. The paths that must agree
with each other still would, since they share the kernel.

Related and not prototyped: adjacent panels of a strip share a bound-vortex
endpoint, bit for bit on generated lattices, so the endpoint's distance and
its direction cosine could be computed once per node rather than once per
panel. That one is bit-identical but complicates the packed layout.

### B5. Solve with a Krylov method on the stored matrix

*Measured: 5.6 to 6.9 times faster than the serial LU for one right-hand
side at 1024 panels and above. Below that it does not pay; see
[Small problems](#small-problems-up-to-about-1000-panels).*

Restarted GMRES on the dense normalwash matrix, preconditioned by the exact
inverse of each strip's own chordwise block (one nc × nc factorization per
strip), converged to a relative residual of 10⁻¹³:

| Panels | LU (ms) | GMRES (ms) | Iterations | Largest relative difference from LU |
| --- | ---: | ---: | ---: | ---: |
| 1024 | 187 | 30 | 49 | 7 × 10⁻¹⁴ |
| 2048 | 991 | 178 | 49 | 5 × 10⁻¹⁴ |
| 4096 | 7423 | 1083 | 71 | 5 × 10⁻¹⁴ |

Without a preconditioner it took 113 to 173 iterations, and diagonal scaling
did not help. The strip block captures the chordwise coupling, which is the
strong one. The prototype is unoptimized: each iteration is one dense product
plus orthogonalization.

Where it fits and where it does not:

- It fits `Analysis`, which solves one circulation and one adjoint per
  requested output.
- It does not fit `VortexLatticeSolver::solve` as written, which always
  solves six unit responses. Six separate solves cost about what the LU does
  at 2048 panels. A block method, or solving only the responses a caller
  reads, would change that.
- The answer depends on a tolerance. It would be an opt-in solver choice with
  the tolerance exposed, not a replacement for the direct solve.

Not measured, and likely the best use in a design loop: preconditioning with
the factorization of the previous iterate's geometry, which differs from the
current one by a small step.

### B6. Mixed-precision factorization

*Measured: 1.1 to 1.5 times faster on this machine. Not worth pursuing on
this evidence.*

A single-precision LU with double-precision iterative refinement recovered a
residual of 2 to 5 × 10⁻¹⁵ in 4 to 10 corrections, but the factorization
itself took only 9 to 36% less time (880 against 991 ms at 2048 panels). The
expected factor of two depends on the matmul backend's single-precision path,
which was not competitive here. Worth one measurement on an AVX2 or Apple
machine before discarding.

### B7. One product in the legacy geometry sweep

*Measured: 58 ms against 10.8 ms at 2048 panels, about 2% of the sweep.*

`sweep_row_range` in `src/gradients/geometry_adjoint.rs` reads the stored
control-point operator once per pair, striding across every column, to
accumulate the normal's cotangent. `geometry_reverse` on the `Analysis` path
already replaced that with one product of the operator and the circulation.
Doing the same here changes the order of two multiplications per term.

## Group C: a different method

*Not measured.*

Dense assembly is O(N²) in time and memory and the direct solve is O(N³). The
project's own comparison shows where that leads: at 8192 panels VSPAERO's
converged solve is within a factor of 2.6 of Zephyr and its time grows with an
exponent of 1.6 to 1.9 against Zephyr's 2.7.

- **A hierarchical far field.** Clustering distant panels and replacing their
  influence with a low-rank or multipole expansion makes a product
  O(N log N), and with B5 removes both the N² memory and the N³ time. It is
  the only route to tens of thousands of panels. A3's streaming evaluation and
  B5's Krylov solve are its prerequisites, so neither is wasted work.
- **Recycling across optimizer iterations.** Reusing a factorization, or a
  Krylov subspace, from a nearby geometry.

Both give up exact reproducibility for a controlled tolerance, and belong
behind an explicit mode.

## Checked and not worth changing

- **Trefftz plane.** It is quadratic in strips, not panels: 256 strips at 4096
  panels is 65 000 pair evaluations against 16.8 million kernels.
- **Lattice generation and force integration.** Half a millisecond each at
  2048 panels.
- **The clones in `solve`.** All O(N), invisible beside the O(N²) product B1
  removes.
- **`-C target-cpu=native`.** No change here: the kernel is scalar, and `faer`
  already selects its instruction set at run time.

## Small problems: up to about 1000 panels

Aerostructural optimization in the style of OpenAeroStruct runs lattices of
tens to a few hundred panels and evaluates gradients at every iteration. The
large-problem picture above does not carry over.

### The solve is a small share

Milliseconds, one thread; the factorization's share of each evaluation.

| Panels (chordwise × spanwise per side) | 24 (2 × 6) | 80 (4 × 10) | 160 (4 × 20) | 300 (6 × 25) | 512 (8 × 32) | 1024 (8 × 64) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Function | 0.25 | 2.8 | 11.5 | 29.8 | 133 | 441 |
| Function + gradient | 0.81 | 8.3 | 31.3 | 78.5 | 238 | 1005 |
| LU share of function | 4% | 6% | 8% | 13% | 13% | 28% |
| LU share of function + gradient | 1% | 2% | 3% | 5% | 7% | 12% |

Below 500 panels a solver that cost nothing would save at most 13% of a
function evaluation and 7% of an evaluation with gradients. Up to 300 panels
about two thirds of an evaluation with gradients is the reverse sweep, about
half above that, and most of the rest is assembly. Kernels dominate even at
24 panels, where fixed overhead is about a tenth of the time.

### The direct solve is the right one here

Milliseconds. GMRES is B5's prototype: strip-block preconditioner, relative
residual 10⁻¹³, one right-hand side.

| Panels | LU factorization | One LU solve | Block LU (two half-size factorizations) | GMRES | Iterations |
| --- | ---: | ---: | ---: | ---: | ---: |
| 24 | 0.010 | 0.002 | 0.006 | 0.03 | 12 |
| 80 | 0.15 | 0.008 | 0.06 | 0.18 | 17 |
| 160 | 0.93 | 0.03 | 0.31 | 0.83 | 26 |
| 300 | 3.9 | 0.07 | 1.1 | 2.0 | 30 |
| 512 | 16.7 | 0.18 | 4.8 | 5.8 | 34 |
| 1024 | 123 | 0.64 | 33 | 30 | 49 |

- **One right-hand side, against the plain LU.** GMRES loses below about 160
  panels, ties there, and wins by 1.9 times at 300, 2.9 at 512 and 4.1 at
  1024.
- **With gradients.** An evaluation with two output gradients needs three
  solves. The LU pays once and its further solves are nearly free; GMRES pays
  in full for each. It loses up to about 500 panels, ties at 512 and wins by
  1.4 times at 1024.
- **Against the block factorization that already exists.** On a mirrored
  wing, `set_symmetric_factorization` beats GMRES up to 512 panels and is
  within about 10% of it at 1024 for a single right-hand side. It is far
  ahead at every size once there are adjoints to solve.

So B5 is not worth building for this range, nor are B3 and B6, which speed up
the same few percent. B2 has little to save for the same reason: at 300
panels a full refactorization costs 4 ms.

### What does pay

Nanoseconds per kernel in the control-point pass, as in A2's table.

| Panels | 24 | 80 | 160 | 300 | 512 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Current assembly | 183–194 | 180–196 | 179–196 | 130–143 | 133–145 |
| Packed, full kernel | 99 | 97 | 70 | 73 | 87 |
| Packed, with the A1 shortcut | 93 | 90 | 64 | 65 | 64 |
| Packed, A1 shortcut, 3N × N operator not stored | 89 | 86 | 60 | 58 | 55 |

- **A2, packing, is the gain:** 1.5 to 2.8 times at these sizes, bit for bit.
  The packed figures already include A1's unit Prandtl–Glauert case.
- **A1's square-root shortcut adds less than at large sizes,** 6 to 11% up to
  300 panels, because on a small lattice most groups of four contain a
  near-field target.
- **A3 saves 4 to 6% of assembly up to 160 panels,** where the operators fit
  in cache, rising to 14% at 512. Its memory saving is irrelevant at these
  sizes.
- **A5 addresses the largest share,** the reverse sweep, and halves it for
  the symmetric cases aerostructural optimization runs. A4 was expected to
  help here too and, once built, did not.
- **B1** still helps wherever one geometry is evaluated at several conditions.

For this range the order is A2 with A1 (done), then A5, then B1, and nothing
from the solve stage.

## Suggested order

For the full range of sizes. Up to about 1000 panels, see the order at the end
of [Small problems](#small-problems-up-to-about-1000-panels) instead; steps 5
and 6 do not pay there.

1. **A1 and A2 on the primal kernel**, behind the existing bit-equality tests.
   The largest gain that changes no result. Done.
2. **A3**, lazy and streamed operators. Removes the memory wall and a fifth of
   what is left of assembly.
3. **A5** on the reverse sweep, which is the larger half of a gradient
   evaluation. A4 was built and dropped.
4. **B1.** A few lines, and two orders of magnitude for sweeps.
5. **Decide the solve stage:** B3, B5, or both. This matters most under
   threads, where the factorization is what remains.
6. **B2** for trim.
7. **B4**, then Group C.

Arithmetic on the measured components, for one function evaluation at 2048
panels on one thread of this machine. These are sums of stage timings, not
end-to-end measurements.

| Configuration | Assembly | Solve | Other | Total (ms) |
| --- | ---: | ---: | ---: | ---: |
| Today | 1216 | 961 | 50 | 2228 |
| Today, mirror reuse + symmetric factorization | 744 | 240 | 50 | 1032 |
| Steps 1–2 | 520 | 961 | 50 | 1530 |
| Steps 1–2 with B5 | 520 | 178 | 50 | 750 |
| Steps 1–2 with B5 and mirror reuse | 260 | 178 | 50 | 490 |

## Reproducing the measurements

The prototypes were a standalone crate depending on this checkout by path,
with the same release profile. It is not part of the repository. The pieces
that matter are small:

- the far-field shortcut is the three snippets under A1;
- the packed kernel is the scalar kernel written over `wide::f64x4`, with
  `cmp_gt` and `blend` for the three guards;
- bit-identity was checked by comparing every entry of the prototype's
  operators with `VortexLatticeSolver::control_velocity_matrix()` and
  `InfluenceMatrixBuilder::normalwash_and_velocity()` through `to_bits`, and
  by comparing the scalar shortcut with `horseshoe_vortex_velocity` on
  20 million random inputs spanning nine decades of length scale, coincident
  and collinear points, core radii from zero to the panel scale, and
  Prandtl–Glauert factors from 0.05 to 1;
- the LU experiment set `faer::set_global_parallelism` to each degree in turn
  and compared a solve's bits, repeated under `RAYON_NUM_THREADS` of 3, 11 and
  32;
- the Krylov experiment is textbook right-preconditioned GMRES(80).

Any implementation should repeat the bit comparisons as tests, as
`tests/mirror_reuse.rs` and `src/analysis/operator.rs` already do for the
optimizations in place.
