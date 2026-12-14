import json
from pathlib import Path

import numpy as np
import pytest

from opticslab import hybrid
from opticslab.jobs import simulate


def request(name="hybrid"):
    return json.loads(Path(f"examples/{name}.json").read_text())


@pytest.mark.parametrize("win", [None, 4, 6, 12])
def test_local_spectra_keep_spatial_power(win):
    rng = np.random.default_rng(42)
    a = rng.normal(size=(12, 12)) + 1j * rng.normal(size=(12, 12))
    space, angles, idx = hybrid.tiles(a, win)
    summed = np.bincount(idx.flatten(), weights=space.flatten())
    np.testing.assert_allclose(summed, (abs(a) ** 2).flatten(), atol=1e-14)
    np.testing.assert_allclose(angles.sum((1, 2)), space.sum((1, 2)))


@pytest.mark.parametrize("back", [True, False])
@pytest.mark.parametrize("sign", [1, -1])
def test_blazed_grating(back, sign):
    q = request()
    if back:
        q["wave"]["elements"][0]["normal"] = [0, 0, -1]
    field = q["wave"]["source"]["field"]
    field["field_imag"] = (sign * np.array(field["field_imag"])).tolist()
    q["rays"]["elements"][0]["center_mm"][0] *= sign
    a = simulate(q)
    assert a["angular"]["mean_uv"] == pytest.approx([sign * 0.025, 0])
    assert a["detectors"]["screen"]["power_w"] == pytest.approx(1)
    assert abs(a["ledger_residual_w"]) < 1e-14
    q["window"] = 4
    b = simulate(q)
    assert b["angular"]["rms_sine"] > 0.025
    assert 0 < b["power_w"]["detected"] < 1


@pytest.mark.parametrize("delay,power", [(0, 0), (125, 0.5), (250, 1)])
def test_interference_before_handoff(delay, power):
    q = request()
    q["wave"] = request("tolerances")["scene"]
    q["wave"]["elements"][2]["delay_nm"] = delay
    q.update(port="A")
    q["rays"]["elements"][0].update(center_mm=[18, 0, 10], normal=[1, 0, 0])
    out = simulate(q)
    assert out["handoff_w"] == pytest.approx(power)
    assert out["power_w"]["other_wave_ports"] == pytest.approx(1 - power)
    assert out["detectors"]["screen"]["power_w"] == pytest.approx(power)
    assert abs(out["ledger_residual_w"]) < 1e-14
    if not power:
        assert out["angular"]["mean_uv"] is None


def test_invalid_port():
    q = request()
    for change in (
        dict(port="input"),
        dict(window=5),
        dict(rays=dict(q["rays"], wavelength_nm=499)),
        dict(rays=request("spectral_scene")["scene"] | {"wavelength_nm": 500}),
    ):
        with pytest.raises(ValueError):
            simulate(q | change)
    q["rays"]["elements"][0]["center_mm"] = [0, 0, 0]
    with pytest.raises(ValueError, match="handoff"):
        simulate(q)


def test_direct_branch_plate():
    q = request("studies/exit_pupil")
    for face in q["source"]["lens"]["faces"]:
        face["curvature_per_mm"] = 0
    a = simulate(q)
    assert a["ray_pupil"]["edge_opd_mm"] == pytest.approx(0)
    assert a["ray_pupil"]["exit_radius_mm"] == pytest.approx(0.12)
    assert a["detectors"]["sensor"]["power_w"] == pytest.approx(0.96**2)
    assert a["pupil_rejected_w"] == pytest.approx(1 - 0.96**2)
    assert abs(a["ledger_residual_w"]) < 1e-14


def test_singlet_and_caustic():
    q = request("studies/exit_pupil")
    a = simulate(q)
    assert a["ray_pupil"]["edge_opd_mm"] < 0
    image = np.asarray(a["detectors"]["sensor"]["irradiance_w_m2"])
    assert np.argmax(image) == 64 * 128 + 64
    q["source"]["center_mm"][2] = 5
    with pytest.raises(ValueError, match="caustic"):
        simulate(q)
    q["source"]["center_mm"][2] = 1
    q["source"]["lens"]["faces"][0]["rough_alpha"] = 0.2
    with pytest.raises(ValueError, match="smooth"):
        simulate(q)
