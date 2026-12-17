<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/chrislupp/Zephyr/main/docs/static/img/logo/zephyr-logo-dark.svg">
    <img alt="Zephyr" width="360" src="https://raw.githubusercontent.com/chrislupp/Zephyr/main/docs/static/img/logo/zephyr-logo-light.svg">
  </picture>
</p>

# Zephyr VLM

Zephyr is a vortex lattice solver for aircraft design. It computes aerodynamic
loads, trim states and stability derivatives, with analytical gradients for
optimization.

**[Documentation](https://chrislupp.github.io/Zephyr/)** ·
[Quick start](https://chrislupp.github.io/Zephyr/docs/getting-started/quickstart/) ·
[API reference](https://chrislupp.github.io/Zephyr/docs/api/)

Use [Philote](https://chrislupp.github.io/Zephyr/docs/guide/mdo-integration/)
to call Zephyr’s VLM discipline from Python or OpenMDAO. Send a surface mesh
and flight condition to get forces, moments and their derivatives.

For direct use in Rust, install the crate with `cargo add zephyr-vlm`.
The default build includes VTK export and Bora profile drag. To keep VTK
and omit Bora, use `cargo add zephyr-vlm --no-default-features --features vtk`.

---

[GPL-3.0-or-later](https://github.com/chrislupp/Zephyr/blob/main/LICENSE) ·
[Origins and copyright](https://chrislupp.github.io/Zephyr/public-release/)

<details>
<summary>Public release</summary>

This work has been cleared for public release, distribution unlimited, case
number: AFRL-2026-2198.

The views expressed are those of the authors and do not reflect the official
guidance or position of the United States Government, the Department of
Defense or of the United States Air Force.

Statement from DoD: The Appearance of external hyperlinks does not constitute
endorsement by the United States Department of Defense (DoD) of the linked
websites, of the information, products, or services contained therein. The
DoD does not exercise any editorial, security, or other control over the
information you may find at these locations.

</details>
