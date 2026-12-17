# Contributing to Zephyr

Bug reports, questions and pull requests are welcome. Use the
[issue tracker](https://github.com/chrislupp/Zephyr/issues) for all three.

## Reporting a problem

Include the Zephyr version, the Cargo features you enabled, and the smallest
geometry and flight condition that reproduce the result. If you are comparing
against another code, say which one and attach its input file.

## Making a change

Unreleased work is on `develop`. Branch from it and open your pull request
against it. `main` holds releases only.

```bash
git clone --branch develop https://github.com/chrislupp/Zephyr.git
cd Zephyr
```

`rust-toolchain.toml` selects the pinned compiler when you run Cargo through
rustup. Before opening a pull request, run the checks CI runs.

```bash
cargo fmt --check
cargo clippy --all-targets --all-features -- -D warnings
cargo test --all-features
cargo test --release --all-features
cargo test --no-default-features
RUSTDOCFLAGS="-D warnings" cargo doc --all-features --no-deps
cargo package
```

CI also requires 92% line coverage, measured with `cargo llvm-cov`, so a new
code path needs a test.

A change should keep to the following.

- **No `unsafe` code.** The crate forbids it.
- **Double precision, panel ordering and sign conventions stay as they are.**
  Geometry incidence and twist are degrees. Flight angles, rates, controls,
  trim and derivatives are radians.
- **The `philote` feature stays optional.** Nothing outside `src/philote/` and
  its example servers and client may depend on it.

## Changelog

Add an entry to the Unreleased section of `CHANGELOG.md` for every change a
user can see. Do not edit the version in `Cargo.toml`, add a dated changelog
heading or create a tag. The release workflow does all three.

## Documentation

The documentation site is in `docs/`. Build it before submitting a change to
it.

```bash
cd docs
npm ci
npm run build
```

Every example has a Python script and a Rust program that print the same
numbers, and each example page shows both. If you change one, change the
other and the page. The figures are drawn from solver output: after changing
a documented case, regenerate their data with
`cd docs/figure-data && cargo run --release`.

## License

Zephyr is licensed under GPL-3.0-or-later. By submitting a contribution you
agree to license it under the same terms.
