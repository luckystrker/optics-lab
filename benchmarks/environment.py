"""Empirical residuals are reported separately from analytical regression checks."""

import json
from pathlib import Path

import numpy as np

from opticslab.jobs import simulate

ROOT = Path(__file__).resolve().parents[1] / "examples"


def request(name):
    return json.loads((ROOT / f"{name}.json").read_text())


def beam_test(label, length, width, height, young, mass, observed):
    assembly = request("thermomechanical")["assembly"]
    mount = assembly["mounts"][0]
    mount["pivot_mm"] = [0, 0, 50]
    mount["cantilever"].update(
        length_mm=length, young_gpa=young, inertia_mm4=width * height**3 / 12
    )
    return dict(
        operation="measurement_check",
        assembly=assembly,
        target="stage",
        observable="tip_mm",
        dataset=dict(
            citation="Carter and Siahpush, JUASAL (2018), pp. 89-94, Tables 1-3",
            source="https://www.utahacademy.org/wp-content/uploads/2019/03/JUASAL-2018-full-text-final.pdf",
            sha256="c02786eb116d43829a0dbd5dde61ae4b003b54c21bfefcadb1fcf563e96a6a81",
            license="Numerical facts only. No rights to article text or figures included.",
            calibration="No fit. Printed dimensions, rectangular section and tabulated E. Load = mass times 9.81 m/s^2.",
            uncertainty="Mean reported without per-reading standard uncertainty.",
        ),
        readings=[
            dict(
                label=label,
                measured=observed,
                state=dict(
                    temperature_c=20, poses=dict(stage=dict(force_n=mass * 9.81))
                ),
            )
        ],
    )


def loads():
    rows = {}
    for case in [
        ("aluminum", 302, 24.9, 3.3, 69, 0.621, 12.7),
        ("copper", 301, 25.4, 3.2, 115, 0.98, 12.7),
        ("brass", 301, 47, 3.3, 95, 0.632, 12.7),
        ("steel", 290, 2.6, 3, 200, 2, 13.46),
    ]:
        job = beam_test(*case)
        try:
            row = simulate(job)["rows"][0]
            rows[case[0]] = {k: row[k] for k in ("predicted", "measured", "residual")}
        except ValueError as exc:
            if case[0] != "steel" or "Small-slope" not in str(exc):
                raise
            rows[case[0]] = dict(
                excluded="Outside small-slope model using printed dimensions"
            )
    assert "excluded" in rows["steel"]
    return rows


def exposure():
    job = request("transient")
    out = simulate(job)
    screen = out["detectors"]["screen"]
    np.testing.assert_allclose(screen["pixel_energy_j"], [[0.001] * 8], atol=1e-14)
    tau = 0.002
    expected = (1 - np.exp(-0.008 / tau)) * np.exp(-0.004 / tau)
    assert abs(screen["end_response_w"] - expected) < 1e-13
    assert abs(screen["response_integral_j"] + screen["tail_j"] - 0.008) < 1e-14
    # Unit-duration linear input ramp with normalized time constant 1.
    # dy/dt = t - y, y(0)=0 gives y(1)=exp(-1).
    job.update(response_s=1, save_frames=False)
    job["intervals"] = [
        dict(duration_s=1, start=dict(temperature_c=20), gain_start=0, gain_end=1)
    ]
    errors = []
    for n in (4, 8, 16, 32):
        job["intervals"][0]["steps"] = n
        end = simulate(job)["detectors"]["screen"]["end_response_w"]
        errors.append(float(abs(end - np.exp(-1))))
    assert np.all(np.array(errors[:-1]) / errors[1:] > 3.98)
    return dict(ramp_errors_w=errors, tail_j=screen["tail_j"])


def measure():
    copper = simulate(request("measurement_check"))
    silica = request("studies/silica")
    quadratic = simulate(silica)
    silica["assembly"]["materials"][0].pop("d2n_per_k2")
    linear = simulate(silica)
    assert quadratic["held_out"]["count"] == 2
    assert copper["held_out"]["count"] == 7
    return dict(
        copper_ppm=copper["held_out"],
        silica_quadratic=quadratic["held_out"],
        silica_linear=linear["held_out"],
        beam_mm=loads(),
        transient=exposure(),
    )


if __name__ == "__main__":
    print(json.dumps(measure(), indent=2))
