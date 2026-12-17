"""Check the two local Zephyr images together using the Quick Start wing."""

import subprocess
from contextlib import contextmanager

import grpc
import numpy as np
import philote_mdo.general as pm


@contextmanager
def server(kind, port, options):
    container = subprocess.check_output(
        ["docker", "run", "--rm", "--init", "-d", "-p", f"127.0.0.1::{port}",
         f"zephyr-ci:{kind}"],
        text=True,
    ).strip()
    try:
        address = subprocess.check_output(
            ["docker", "port", container, f"{port}/tcp"], text=True
        ).strip()
        with grpc.insecure_channel(address) as channel:
            grpc.channel_ready_future(channel).result(timeout=30)
            client = pm.ExplicitClient(channel=channel)
            client.send_options(options)
            client.run_setup()
            client.get_variable_definitions()
            yield client
    finally:
        subprocess.run(["docker", "logs", container], check=False)
        subprocess.run(["docker", "stop", container], check=False)


def main():
    nx, ny = 4, 16
    with server("mesh", 50052, {"nx": nx, "ny": ny}) as mesh:
        wing = mesh.run_compute({
            "chord": np.ones(ny + 1),
            "twist": np.zeros(ny + 1),
            "xle": np.zeros(ny + 1),
            "zle": np.zeros(ny + 1),
            "eta": np.linspace(0.0, 1.0, ny + 1),
            "halfspan": np.array([10.0]),
        })
    np.testing.assert_allclose(wing["reference_area"], [10.0])
    np.testing.assert_allclose(wing["reference_span"], [10.0])
    np.testing.assert_allclose(wing["reference_chord"], [1.0])

    surface = {
        "surface_names": "Wing",
        "surface_nx": str(nx),
        "surface_ny": str(ny),
    }
    with server("vlm", 50051, {**surface, "analysis_outputs": "CL,CDi"}) as vlm:
        inputs = {name: np.zeros(1) for name in (
            "moment_ref_x", "moment_ref_y", "moment_ref_z", "beta",
            "roll_rate", "pitch_rate", "yaw_rate", "mach",
        )}
        for name in ("reference_area", "reference_span", "reference_chord"):
            inputs[name] = wing[name]
        inputs["Wing"] = wing["mesh"]
        inputs["alpha"] = np.radians([5.0])
        inputs["dynamic_pressure"] = np.ones(1)
        loads = vlm.run_compute(inputs)
    np.testing.assert_allclose(loads["CL"], [0.435425], atol=1e-6)
    np.testing.assert_allclose(loads["CDi"], [0.005925], atol=1e-6)

    # Strip loads use the ordinary discipline. Start a fresh server because
    # the first setup fixed the previous server's selective outputs.
    options = {
        **surface,
        "outputs": "CL",
        "strip_loads": True,
        "fixed_inputs": "roll_rate,pitch_rate,yaw_rate",
        "profile_drag": {"model_size": "xxsmall"},
    }
    with server("vlm", 50051, options) as vlm:
        viscous = vlm.run_compute({
            **inputs,
            "airspeed": np.array([35.0]),
            "kinematic_viscosity": np.array([1.5e-5]),
        })
    np.testing.assert_allclose(viscous["CL"], loads["CL"], atol=1e-6)
    cdp = viscous["CDp"].item()
    if not 0.003 < cdp < 0.03:
        raise AssertionError(f"Unexpected Bora profile drag coefficient {cdp}")


if __name__ == "__main__":
    main()
