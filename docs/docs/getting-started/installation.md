---
sidebar_position: 1
---

import Tabs from "@theme/Tabs";
import TabItem from "@theme/TabItem";

# Installation

You can call Zephyr directly from Rust or connect a Python script to a Zephyr
server over gRPC. Both workflows use Rust to build the solver.

## Python and Philote

The VLM server accepts requests from any
[Philote-MDO](https://github.com/MDO-Standards/Philote-Python) client,
including a Python script or an OpenMDAO model using Philote's component
wrapper. To build and start the server, run the following commands.

```bash
git clone https://github.com/chrislupp/Zephyr.git
cd Zephyr
cargo run --release --features philote --example philote_vlm_server
```

The server listens on `127.0.0.1:50051` by default. To change the address,
pass it as a command-line argument. A second server, `philote_mesh_server`,
converts section parameters to mesh nodes and defaults to `127.0.0.1:50052`.

In a second terminal, install the Python client and run the first example.

```bash
pip install philote-mdo numpy
python examples/basic_analysis.py
```

**Restart the server before each example.** The first client to run setup
fixes the surfaces, outputs, controls and trim settings for the life of the
server. See [MDO Integration](../guide/mdo-integration.md) for the available
options, inputs and outputs.

## Rust

### Toolchain

Use Rust 1.93.1 or newer. In a source checkout, `rust-toolchain.toml` selects
the pinned compiler when you run Cargo through rustup.

Add `zephyr-vlm` to your project and import it as `zephyr_vlm`.

```bash
cargo add zephyr-vlm
```

Zephyr forbids `unsafe` code and has no C, C++, Fortran or Python runtime
dependencies. The build requires neither CMake nor system installations of VTK
or BLAS.

### Features

| Feature | Default | What it adds |
| --- | --- | --- |
| `vtk` | on | VTK XML export through the pure-Rust `vtkio` crate |
| `parallel` | off | Multithreaded influence assembly and geometry reverse sweeps with `rayon` |
| `geometry-products` | off | Forward and reverse products with mesh-node directions for aeroelastic coupling |
| `philote` | off | Philote-MDO gRPC disciplines, pulling in `tonic` and a `tokio` runtime |
| `bora` | off | Lift-matched strip profile drag from the `bora-foil` crate (NeuralFoil with analytic gradients), with adjoints |

To omit VTK support, disable the default features.

```bash
cargo add zephyr-vlm --no-default-features
```

Without `vtk`, export functions in `zephyr_vlm::visualization` return
`ZephyrError::FeatureDisabled` and `visualization::is_available()` returns
`false`.

Enable `philote` to build the gRPC servers. Only this feature pulls in the
gRPC stack and async runtime.

Enable `parallel` to distribute influence assembly and geometry reverse sweeps
across threads. Set `RAYON_NUM_THREADS` to control the thread count. Systems
with fewer than 128 circulation unknowns run serially, as does LU
factorization at any size.

Results are independent of thread count. Threads write to separate columns of
the influence matrices, and the reverse sweep accumulates partial sums in a
fixed order.

```bash
cargo add zephyr-vlm --features parallel
```

Enable `bora` to include profile drag. The `zephyr_vlm::viscous` module
evaluates [`bora-foil`](https://crates.io/crates/bora-foil) at each strip's
lift coefficient. `StripLoadAdjoint` propagates the resulting drag
sensitivities. Only this feature requires the network weights and HDF5 reader.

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

The last command tests the core solver without the optional dependencies.

Before submitting a change, run the full set of checks.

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

The `examples/` directory contains standalone Python scripts and Rust
programs.

<Tabs groupId="language" queryString>
<TabItem value="python" label="Python">

The Python client connects to `localhost:50051` by default. Use `--server` to
select another address.

```bash
python examples/basic_analysis.py
python examples/selective_analysis.py --server localhost:50053
```

</TabItem>
<TabItem value="rust" label="Rust">

Use `--features` to enable any features the example requires.

```bash
cargo run --example basic_analysis
cargo run --release --example selective_analysis
cargo run --features philote --example philote_vlm_server
```

</TabItem>
</Tabs>

## Item-level reference

For individual types, functions and methods, see
[docs.rs](https://docs.rs/zephyr-vlm). To build and open the reference for
your checkout, run `cargo doc --open`.
