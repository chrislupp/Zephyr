---
sidebar_position: 1
---

import Tabs from "@theme/Tabs";
import TabItem from "@theme/TabItem";

# Installation

Zephyr is a Rust library. There is no interactive shell and no input-file front
end: an analysis is a program that builds geometry, solves it, and reads the
result. That program can be Python, talking to Zephyr's Philote-MDO discipline
over gRPC, or Rust, calling the library directly. Either way, Zephyr itself is
built with a Rust toolchain.

## Python and Philote

From Python, Zephyr runs as a server: a small Rust program that serves the
vortex-lattice discipline over gRPC, which any
[Philote-MDO](https://github.com/MDO-Standards/Philote-Python) client can
drive — a plain script, or OpenMDAO through Philote's component wrapper. Build
and start the server from a checkout:

```bash
git clone https://github.com/chrislupp/Zephyr.git
cd Zephyr
cargo run --release --features philote --example philote_vlm_server
```

It listens on `127.0.0.1:50051`; pass another address as its argument. A second
server, `philote_mesh_server`, turns section parameters into a node mesh, on
`127.0.0.1:50052`.

Then, in another terminal, install the client and run an example:

```bash
pip install philote-mdo numpy
python examples/basic_analysis.py
```

A discipline is configured by the first client that connects to it — its
surfaces, outputs, controls and trim are fixed when that client calls setup —
so give each example a freshly started server. Every page under Examples shows
both the Python script and its Rust equivalent; the two solve the same case and
print the same numbers. [MDO Integration](../guide/mdo-integration.md)
documents every discipline option, input and output.

## Rust

### Toolchain

Rust 1.93.1 or newer. A source checkout pins it in `rust-toolchain.toml`, so a
`cargo` command run inside the repository selects the right compiler on its own.

The crate is `zephyr-vlm` on crates.io and is imported as `zephyr_vlm`.

```bash
cargo add zephyr-vlm
```

There is no C, C++, Fortran, or Python runtime dependency, no CMake step, and no
system VTK or BLAS to locate. The source forbids `unsafe`.

### Features

| Feature | Default | What it adds |
| --- | --- | --- |
| `vtk` | on | VTK XML export through the pure-Rust `vtkio` crate |
| `parallel` | off | Multithreaded influence assembly and geometry reverse sweeps, through `rayon` |
| `philote` | off | Philote-MDO gRPC disciplines, pulling in `tonic` and a `tokio` runtime |
| `bora` | off | Lift-matched strip profile drag from the `bora-foil` crate (NeuralFoil with analytic gradients), with adjoints |

A minimal build drops `vtkio`:

```bash
cargo add zephyr-vlm --no-default-features
```

With `vtk` off, the functions in `zephyr_vlm::visualization` return
`ZephyrError::FeatureDisabled` and `visualization::is_available()` returns
`false`. Nothing else changes.

`philote` is off by default on purpose. The gRPC stack and async runtime it
needs are not dependencies of the solver, and leaving the feature off keeps them
out of the dependency graph of every consumer that does not want MDO transport.
Nothing outside `zephyr_vlm::philote` and its example servers refers to it.

`parallel` is also off by default, so a standard build is single-threaded.
Results do not depend on the thread count: each source column writes a disjoint
slice of the influence operators, and the geometry reverse sweep splits rows
into a fixed number of chunks whose partial sums are accumulated in chunk order.
Thread count comes from `RAYON_NUM_THREADS`. Systems with fewer than 128
circulation unknowns stay on the serial loops, and the LU factorization is
serial either way.

```bash
cargo add zephyr-vlm --features parallel
```

`bora` is off by default as well. It adds the `zephyr_vlm::viscous` module,
which reads each strip's profile drag from
[`bora-foil`](https://crates.io/crates/bora-foil) at the strip's own lift
coefficient, and lets `StripLoadAdjoint` carry it. The network weights and HDF5
reader it brings are not needed by the inviscid solver.

```bash
cargo add zephyr-vlm --features bora
```

### Following unreleased work

```toml
[dependencies]
zephyr-vlm = { git = "https://github.com/chrislupp/Zephyr.git" }
```

## Building a checkout

```bash
git clone https://github.com/chrislupp/Zephyr.git
cd Zephyr
cargo test --all-features
cargo test --no-default-features
```

The second command matters: it is what proves the library still builds and
passes without `vtkio`, `rayon`, and the Philote stack.

The checks the project runs before any change lands are:

```bash
cargo fmt --check
cargo clippy --all-targets --all-features -- -D warnings
cargo test --all-features
cargo test --release --all-features
cargo test --no-default-features
RUSTDOCFLAGS="-D warnings" cargo doc --all-features --no-deps
cargo package
```

Line coverage is enforced in CI with `cargo llvm-cov --fail-under-lines 92`.

## Running the examples

Every example in `examples/` is a complete program, as a Python script, a Rust
program, or both.

<Tabs groupId="language" queryString>
<TabItem value="python" label="Python">

With a server running, each script connects to `localhost:50051`, or to the
address given with `--server`:

```bash
python examples/basic_analysis.py
python examples/selective_analysis.py --server localhost:50053
```

</TabItem>
<TabItem value="rust" label="Rust">

The examples that need a feature declare it, and Cargo refuses to build them
without it.

```bash
cargo run --example basic_analysis
cargo run --release --example selective_analysis
cargo run --features philote --example philote_vlm_server
```

</TabItem>
</Tabs>

## Item-level reference

This site covers conventions, workflows, and the parts of the API where the
semantics matter more than the signature. Generated per-item documentation lives
on [docs.rs](https://docs.rs/zephyr-vlm), and `cargo doc --open` builds the same
pages for a checkout.
