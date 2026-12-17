---
sidebar_position: 1
---

import Tabs from "@theme/Tabs";
import TabItem from "@theme/TabItem";

# Installation

For Python or OpenMDAO, run the Zephyr VLM server with Docker or Cargo.
To call Zephyr directly from Rust, [add the crate](#rust) to your project.

## Python and Philote

The VLM server accepts requests from any
[Philote](https://github.com/MDO-Standards/Philote-Python) client,
including a Python script or an OpenMDAO model using Philote's component
wrapper. Choose Docker or Cargo to start the server, then
[run the Python client](#run-the-python-client).

### Run the server with Docker

With Docker, you can run the VLM server on `localhost:50051` without
cloning Zephyr or installing Rust. Docker selects the image for your
platform, Linux on AMD64 or ARM64.

```bash
docker run --pull=always --rm --init -p 127.0.0.1:50051:50051 chrislupp/zephyr:0.9
```

The [Python example](#run-the-python-client) supplies its own mesh.
If your model needs to generate mesh nodes from section parameters, start
the mesh server in another terminal.

```bash
docker run --pull=always --rm --init -p 127.0.0.1:50052:50052 chrislupp/zephyr-mesh:0.9
```

To restart either server, press Ctrl+C and repeat its `docker run` command.

The VLM image includes [Bora profile drag](../guide/mdo-integration.md#profile-drag)
and parallel execution. Set `strip_loads` and `profile_drag` in your client to
compute profile drag. Existing inviscid analyses need no changes. To limit
the number of worker threads, pass `-e RAYON_NUM_THREADS=4` to `docker run`
before the image name.

Both images use the same tags. The tag in the commands above names a minor
release series and follows its patch releases. `latest` tracks the newest
stable release. For reproducible runs, use the full release tag without the
leading `v` on both images. Prereleases keep their `-alpha.N`, `-beta.N` or
`-rc.N` suffix. `next` tracks tested builds of `develop`, ahead of the latest
release.

<details>
<summary>Build the images locally</summary>

From the root of a Zephyr checkout, build either image and run it locally.

```bash
docker build -t zephyr:dev .
docker run --rm --init -p 127.0.0.1:50051:50051 zephyr:dev
```

```bash
docker build --target mesh-server -t zephyr-mesh:dev .
docker run --rm --init -p 127.0.0.1:50052:50052 zephyr-mesh:dev
```

To omit Bora and its model weights, build the VLM image with
`--build-arg BORA=false`.

```bash
docker build --build-arg BORA=false -t zephyr:inviscid .
```

</details>

### Build the server with Rust

With the [Rust toolchain](#toolchain) installed, run the VLM server directly.

```bash
git clone --branch v0.9.0 https://github.com/chrislupp/Zephyr.git
cd Zephyr
cargo run --release --features philote,parallel --example philote_vlm_server
```

The server listens on `127.0.0.1:50051` by default. To change the address,
pass it as a command-line argument. A second server, `philote_mesh_server`,
converts section parameters to mesh nodes and defaults to `127.0.0.1:50052`.

### Run the Python client

Leave the server running. In another terminal, install the Python client
and NumPy.

```bash
python -m pip install philote-mdo numpy
```

Run the Python snippet in the [Quick Start](./quickstart.md) for a single
analysis. If you have a checkout, you can also run an angle-of-attack
sweep from the repository root.

```bash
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
| `vtk` | on | VTK XML export in pure Rust |
| `bora` | on | Lift-matched strip profile drag from the `bora-foil` crate (NeuralFoil with analytic gradients), with adjoints |
| `parallel` | off | Multithreaded influence assembly and geometry reverse sweeps with `rayon` |
| `geometry-products` | off | Forward and reverse products with mesh-node directions for aeroelastic coupling |
| `philote` | off | Philote gRPC disciplines, pulling in `tonic` and a `tokio` runtime |

To omit Bora and its HDF5 reader while keeping VTK export, enable only `vtk`.

```bash
cargo add zephyr-vlm --no-default-features --features vtk
```

To omit both Bora and VTK, disable all default features.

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

The default `bora` feature makes profile drag available. You choose when
to apply it to the strip loads. The `zephyr_vlm::viscous` module
evaluates [`bora-foil`](https://crates.io/crates/bora-foil) at each strip's
lift coefficient. `StripLoadAdjoint` propagates the resulting drag
sensitivities.

When deploying a Rust binary that uses profile drag away from the build
machine, copy the `data/` directory from the matching `bora-foil` crate and
set `BORA_DATA_DIR` to the directory containing the `.h5` files. The VLM
Docker image already includes these files.

### Following unreleased work

Unreleased work is on the `develop` branch. The default branch, `main`, holds
the latest release.

```toml
[dependencies]
zephyr-vlm = { git = "https://github.com/chrislupp/Zephyr.git", branch = "develop" }
```

## Building a checkout

Changes start from `develop`.

```bash
git clone --branch develop https://github.com/chrislupp/Zephyr.git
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
[`CONTRIBUTING.md`](https://github.com/chrislupp/Zephyr/blob/develop/CONTRIBUTING.md)
covers pull requests, the changelog and the documentation build.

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
