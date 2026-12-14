import json
from pathlib import Path

import numpy as np
import pytest

from opticslab import wave
from opticslab.geometry3d import frame
from opticslab.jobs import simulate


def request():
    return json.loads(
        (Path(__file__).parents[1] / "examples/wave_scene.json").read_text()
    )


@pytest.mark.parametrize("delay", [0, 10, 75, 125, 236, 250, 375, 500, 700])
def test_interference_and_energy(delay):
    job = request()
    job["elements"][2]["delay_nm"] = delay
    result = simulate(job)
    a = np.sin(np.pi * delay / 500) ** 2
    assert result["detectors"]["A"]["power_w"] == pytest.approx(a, abs=1e-10)
    assert result["detectors"]["B"]["power_w"] == pytest.approx(1 - a, abs=1e-10)
    assert abs(result["ledger_residual_w"]) < 1e-13


def test_complex_asymmetric_input_and_rotated_interferometer():
    job = request()
    job["elements"][2]["delay_nm"] = 0
    rng = np.random.default_rng(42)
    f = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4))
    job["source"]["field"] = dict(
        field_real=f.real.tolist(), field_imag=f.imag.tolist()
    )
    expected = -1j * wave.propagate(f / np.linalg.norm(f), 10, 500, 30).field
    rotate = frame([3, -2, 7], [1, 1, 0])
    for step in (0, 1):
        output = simulate(job)
        screen = output["detectors"]["B"]
        field = np.array(screen["field_real"]) + 1j * np.array(screen["field_imag"])
        np.testing.assert_allclose(field, expected, atol=2e-10)
        assert output["detectors"]["A"]["power_w"] < 1e-19
        if not step:
            for obj in [job["source"], *job["elements"]]:
                obj["x_axis"] = (frame(obj["normal"])[0] @ rotate).tolist()
                obj["normal"] = (obj["normal"] @ rotate).tolist()
                obj["center_mm"] = (obj["center_mm"] @ rotate + [1, -5, 9]).tolist()
            job["elements"].reverse()


def test_single_fold_transposes_and_reflects():
    job = request()
    job["source"]["field"]["field_real"][0][1] = 3
    fold = job["elements"][1]
    sensor = job["elements"][-2]
    # +x becomes +z on reflection. Detector axes +y,+z swap the samples.
    job["elements"] = [fold, sensor]
    f = np.array(job["source"]["field"]["field_real"])
    f = -wave.propagate(f / np.linalg.norm(f), 10, 500, 30).field.T
    result = simulate(job)["detectors"]["A"]
    np.testing.assert_allclose(
        np.array(result["field_real"]) + 1j * np.array(result["field_imag"]),
        f,
        atol=1e-10,
    )
    sensor["x_axis"] = [0, -1, 0]
    reverse = simulate(job)["detectors"]["A"]
    np.testing.assert_allclose(
        reverse["field_real"], f.real[[0, 3, 2, 1]][:, [0, 3, 2, 1]], atol=1e-10
    )


def test_dark_arm_and_stop_budget():
    job = request()
    job["elements"][2] = dict(
        name="block", kind="stop", center_mm=[5, 0, 0], normal=[1, 0, 0], size_mm=[1, 1]
    )
    out = simulate(job)
    assert out["blocked_w"]["block"] == pytest.approx(0.5)
    for screen in out["detectors"].values():
        assert screen["power_w"] == pytest.approx(0.25)


def test_thin_lens_aperture_and_excess_path():
    job = request()
    sensor = job["elements"][-1]
    sensor["center_mm"] = [0, 0, 5]
    lens = dict(
        kind="lens",
        name="phase",
        center_mm=[0, 0, 0],
        normal=[0, 0, 1],
        radius_mm=0.011,
        faces=[dict(z_mm=-0.001), dict(z_mm=0.001, curvature_per_mm=-0.5, conic=-1)],
        indices=[1.5],
    )
    job["elements"] = [lens, sensor]
    out = simulate(job)
    assert out["blocked_w"]["phase"] == pytest.approx(11 / 16)
    screen = out["detectors"]["B"]
    assert screen["power_w"] == pytest.approx(5 / 16)
    q = np.arange(-2, 2) ** 2
    q = q[:, None] + q[None, :]
    phase = 2 * np.pi * (0.001 - 0.125 * q * 1e-4) / 0.0005
    expected = wave.propagate(0.25 * (q <= 1) * np.exp(1j * phase), 10, 500, 5).field
    np.testing.assert_allclose(screen["field_real"], expected.real, atol=1e-10)
    lens["faces"][1].update(curvature_per_mm=-20)
    with pytest.raises(ValueError, match="undersampled"):
        simulate(job)


@pytest.mark.parametrize(
    "bad",
    [
        "missing",
        "short",
        "tilted",
        "dark",
        "pitch",
        "sampling",
        "unreachable",
        "axis",
        "cycle",
        "shape",
    ],
)
def test_reject_incomplete_network(bad):
    job = request()
    nodes = job["elements"]
    if bad == "missing":
        nodes.pop()
    elif bad == "short":
        nodes[0]["size_mm"] = [0.01, 0.01]
    elif bad == "tilted":
        nodes[-1]["normal"] = [1, 1, 1]
    elif bad == "dark":
        job["source"]["field"]["field_real"] = np.zeros((4, 4)).tolist()
    elif bad == "pitch":
        job["pitch_um"] = 0.1
    elif bad == "sampling":
        nodes[-1]["pixels_xy"] = [2, 2]
    elif bad == "unreachable":
        nodes.append(nodes[-1] | dict(name="stray", center_mm=[1, 2, 3]))
    elif bad == "axis":
        nodes[-1]["x_axis"] = [1, 1, 0]
    elif bad == "cycle":
        job["elements"] = [
            nodes[1] | dict(normal=[0, 0, 1]),
            nodes[3] | dict(normal=[0, 0, 1], center_mm=[0, 0, -10]),
        ]
    else:
        job["source"]["field"]["field_real"].pop()
    with pytest.raises(ValueError):
        simulate(job)


def test_phase_map_and_sampling():
    job = request()
    delay = job["elements"][2]
    delay.update(delay_nm=0, delay_map_nm=np.tile(np.arange(4) * 125, (4, 1)).tolist())
    out = simulate(job)
    # A linear ramp is one Fourier mode. Both outputs have complementary fringes.
    a, b = (np.array(out["detectors"][k]["irradiance_w_m2"]) for k in ("A", "B"))
    assert out["detectors"]["A"]["power_w"] == pytest.approx(0.5)
    np.testing.assert_allclose(a + b.T, 1 / 16 / 1e-10, rtol=1e-10)
    assert np.ptp(a) > 0.5 / 16 / 1e-10
    delay["delay_map_nm"][1][1] = 1000
    with pytest.raises(ValueError, match="undersampled"):
        simulate(job)
    delay["delay_map_nm"].pop()
    with pytest.raises(ValueError, match="match"):
        simulate(job)
