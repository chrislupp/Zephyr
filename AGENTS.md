# AI Agent Guidelines for Project Zephyr

Zephyr is a safe Rust 2024 vortex-lattice-method library. The crate package is
`zephyr-vlm`, its import name is `zephyr_vlm`, and the pinned toolchain is
Rust 1.93.1.

## Required checks

Run these before handing off code changes:

```bash
cargo fmt --check
cargo clippy --all-targets --all-features -- -D warnings
cargo test --all-features
cargo test --release --all-features
cargo test --no-default-features
RUSTDOCFLAGS="-D warnings" cargo doc --all-features --no-deps
cargo package
```

Coverage is enforced in CI with `cargo llvm-cov --fail-under-lines 92`.
Docusaurus changes should additionally pass `npm ci && npm run build` from
`docs/`.

## Layout

```text
src/
  geometry/       aircraft, sections, airfoils, bodies, direct meshes
  solver/         lattice generation, Biot-Savart, AIC, cached solutions
  aero/           near/far-field loads and stability derivatives
  gradients/      safe analytical kernels, adjoints, geometry sensitivities
  trim/           constraints, presets, Newton solver
  dynamics/       mass properties and eigenmode analysis
  io/             AVL geometry and mass readers
  visualization/  feature-gated VTK XML exports
tests/            feature tests and frozen v0.2.0 parity fixtures
examples/         native Rust workflows and CSV scaling runner
benches/          Criterion benchmark
docs/             Docusaurus site
```

Documentation figures are inline SVG components in
`docs/src/components/figures/`, drawn from data in `docs/src/data/figures/`.
That data is generated, not hand-written: `docs/figure-data` is a small
standalone crate, outside the published package, that rebuilds each page's
case with the library and rewrites those files
(`cd docs/figure-data && cargo run --release`). When an example or a
documented case changes, change its case there and re-run it.

The model diagrams on the optimization example pages are N2 diagrams, not
box-and-arrow flow figures. Each is a [Prelude](https://chrislupp.github.io/Prelude/)
file in `docs/src/data/n2/`, edited in Prelude or by hand. `npm run n2` in
`docs/` renders them all with `mdo-n2` into `docs/src/data/n2/rendered.json`,
which is committed, and `<N2 name="…" alt="…" />` draws one inline with the
variables of each coupling on hover, focus or tap. Keep a diagram in step with
its script in `examples/`, and re-render after any edit.

The documentation leads with Python: every example under `examples/` is a
Python script driving the Philote VLM discipline, with a Rust program that
solves the same case and prints the same numbers. The section-based Rust
examples use uniform panel spacing for that reason, since the scripts send
uniform node meshes. Each example page shows both inline, in `Tabs` with
`groupId="language"` and Python first, so a change to an example's source
means the same change to its page and, if its numbers move, to its figure case.

The source forbids unsafe code. Preserve double precision, panel ordering,
coordinate/sign conventions, and the deliberate unit split: geometry
incidence and twist are degrees; flight angles, rates, controls, trim, and
derivatives are radians.

The legacy behavioral oracle is tag `v0.2.0`, commit `556b0ea`. C++ and CMake
do not belong in the 0.3 tree.

Philote lives behind the non-default `philote` feature in `src/philote/`, built
on the `philote-mdo` crate. Nothing outside that module and its example
servers and client may reference it, and the feature must stay off by default: the gRPC
stack and async runtime it pulls in are not dependencies of the library itself.
`cargo clippy --all-targets` and `cargo test` with the feature off must stay
clean, which is what keeps the core crate's dependency graph unchanged for
consumers who do not want MDO transport.

## Pull requests

Feature work targets `develop`; only release pull requests (`develop` into
`main`) target `main`. Both branches are protected: they need the `format` and
`build` checks (`develop` also needs `docs`, the Docusaurus build) and refuse
force-pushes and deletion, but need no reviewer — the project has a single
maintainer. Merged branches are deleted automatically.

Dependabot (`.github/dependabot.yml`) opens npm updates for `docs/` against
`develop`. `dependabot-automerge.yml` merges minor and patch bumps once the
required checks pass; major bumps wait for review. Security updates are left
off because Dependabot can only open them against `main`. When a vulnerable
transitive package is pinned by Docusaurus, patch it with an entry in the
`overrides` field of `docs/package.json`, and remove that entry once Docusaurus
ships the fix itself.

Label every pull request when you open it. A pull request into `develop` takes
the labels that describe its change, one or more of:

- `bug` — fixes incorrect behaviour or results
- `enhancement` — adds or speeds up functionality
- `documentation` — changes only documentation, the docs site or agent guidance

A pull request into `main` takes the release labels described below instead.
Check with `gh label list` that a label exists before relying on it, and create
a missing one with `gh label create` rather than leaving the pull request
unlabelled.

## Versioning and releases

`CHANGELOG.md` follows Keep a Changelog. Every user-visible change must update
its Unreleased section.

The release workflow owns the version. Do not hand-edit `version` in
`Cargo.toml`, do not add a dated heading to `CHANGELOG.md`, and do not create a
`v*` tag by hand — `.github/workflows/release.yml` does all three.

For the same reason, no document outside `CHANGELOG.md` states the crate's
version. `README.md` and `docs/docs/getting-started/installation.md` install
with `cargo add zephyr-vlm`, which resolves the current release on its own, so
a bump leaves them correct and nothing has to be edited alongside it. Do not
introduce a pinned version into prose, install snippets or examples.

The one exception is the server section of
`docs/docs/getting-started/installation.md`, which has to name something that
exists on Docker Hub and in git: its `docker run` commands use the minor-series
tag (`chrislupp/zephyr:<major>.<minor>`) and its `git clone` the release tag.
They are not hand-edited either. `release-prepare.yml` rewrites both on every
stable release, and fails if it cannot find them, so keep each `docker run`
command ending in the image tag and the clone in the form
`git clone --branch v<version> `.

A release runs when a pull request into `main` merges carrying a `release` or
`prerelease` label plus exactly one of `major`, `minor`, or `patch`; a
`prerelease` additionally needs exactly one of `alpha`, `beta`, or `rc`. The
version comes from the highest stable `v*` git tag, not from `Cargo.toml` —
the manifest is only a fallback used when no tag exists, so a stale version
there is harmless and self-correcting.

The project is pre-1.0: a breaking change takes a `minor` bump.

The release is built and checked before anything is pushed, in five workflows:

- `release-prepare.yml` (reusable) does the work. Its `prepare` job validates
  the labels, computes the version, refuses one that is already tagged or on
  crates.io, writes it via `scripts/update_copyright.py` and into `Cargo.lock`,
  rewrites `## [Unreleased]` into a dated heading with compare links, points
  the install page at the release's Docker series and git tag, snapshots the
  stable Docusaurus docs, and makes a signed commit and tag that
  stay local and travel as a git bundle. Its `crate` job checks out that
  commit, confirms the tag matches the manifest, runs the release and
  no-default-features tests, `cargo publish --dry-run --locked`, and the docs
  build. The `images` job calls `docker.yml` to test both servers from the
  same bundle on Linux AMD64 and ARM64. The required `verify` check needs
  both jobs to pass and both public `:next` images to cover both platforms.
- `release-check.yml` runs it on every pull request into `main`, and again
  when a label changes. `release-check / prepare` and `release-check / verify`
  are required checks on `main`, so a release that would fail cannot be
  merged.
- `release.yml` runs it again on the merge commit and, only if both jobs pass,
  pushes the release commit and tag to `main` in one atomic push (refused if
  `main` moved), creates the GitHub release with the tested `.crate`
  attached, and merges `main` back into `develop`.
- `publish.yml` runs when that GitHub release is published, or by hand with a
  tag for a retry. It checks the tag against `Cargo.toml` and runs
  `cargo publish --locked`, authenticating with crates.io trusted publishing
  and falling back to the `CARGO_REGISTRY_TOKEN` secret. It authenticates even
  when the upload is skipped, so a manual run for an existing tag with
  `require_trusted_publishing` checks the trusted publisher without
  publishing. Prereleases publish too, keeping their
  `-alpha.N`/`-beta.N`/`-rc.N` qualifier.
- `docker.yml` tests both Philote images on pull requests to `develop`.
  Pushes to `develop` publish `:next` and published GitHub releases publish
  version tags. Only stable releases advance `:latest`. The workflow needs
  `DOCKERHUB_TOKEN` with write access to
  `chrislupp/zephyr` and `chrislupp/zephyr-mesh`. Set `DOCKERHUB_USERNAME`
  if the Docker Hub account differs from the repository owner. VLM builds include
  Bora by default. Pass `--build-arg BORA=false` to omit it.

A published version number can never be reused or overwritten, only yanked, so
`publish.yml` first asks crates.io whether that exact version exists and skips
when it does, which keeps a re-run safe.
