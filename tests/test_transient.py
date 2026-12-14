import json
from pathlib import Path

import numpy as np
import pytest

from opticslab import __version__
from opticslab.jobs import simulate
from opticslab.transient import response


def load(name="transient"):
    return json.loads(Path(f"examples/{name}.json").read_text())


def test_pixel_trail_and_dark_decay():
    q = load()
    a = simulate(q)
    assert simulate(q) == a
    assert a["duration_s"] == pytest.approx(0.012)
    assert abs(a["ledger_residual_j"]) < 1e-14
    d = a["detectors"]["screen"]
    np.testing.assert_allclose(d["pixel_energy_j"], [[0.001] * 8])
    assert np.all(np.diff(d["pixel_response_integral_j"][0]) < 0)
    for i, f in enumerate(a["frames"]):
        assert f["time_s"] == pytest.approx((i + 0.5) * 0.001)
        r = f["detectors"]["screen"]
        assert r["power_w"] == pytest.approx(float(i < 8))
        if i < 8:
            assert np.argmax(r["pixel_w"]) == i
    assert d["end_response_w"] == pytest.approx((1 - np.exp(-4)) * np.exp(-2))
    assert d["response_integral_j"] + d["tail_j"] == pytest.approx(0.008)


@pytest.mark.parametrize("tau", [0, 1e-15, 1e-3, 1.0, 1e12])
def test_response_conserves_area(tau):
    y, e = response(0.0, 2.0, 0.003, tau)
    assert e >= 0 and y >= 0
    assert e + y * tau == pytest.approx(0.006)
    if tau == 1e12:
        assert e == pytest.approx(9e-18, abs=1e-30)
    if not tau:
        assert e == 0.006 and y == 2.0


def test_impulse_limit_and_order():
    values = []
    for dt in [0.01, 0.001, 0.0001]:
        q = load()
        flash = dict(start=dict(temperature_c=20), duration_s=dt, gain_start=1 / dt)
        wait = dict(start=dict(temperature_c=20), duration_s=0.25, gain_start=0)
        q.update(intervals=[flash, wait], response_s=1)
        a = simulate(q)["detectors"]["screen"]
        assert a["energy_j"] == pytest.approx(1)
        values.append(a["end_response_w"])
        q["intervals"].reverse()
        assert simulate(q)["detectors"]["screen"]["end_response_w"] > values[-1]
    assert values[0] < values[1] < values[2] < np.exp(-0.25)
    assert values[-1] == pytest.approx(np.exp(-0.25), rel=0.000051)


def test_spectral_charge_and_drift():
    scene = load("spectral_scene")
    scene["scene"]["elements"].pop(0)
    scene["dispersion"] = []
    d = simulate(scene)["detectors"]["screen"]
    q = load()
    q["assembly"] = dict(
        scene=scene, materials=[dict(component="screen", cte_ppm_k=45)]
    )
    q.update(
        intervals=[
            dict(
                start=dict(temperature_c=20),
                end=dict(temperature_c=60),
                duration_s=2,
                gain_start=0,
                gain_end=1,
                steps=4,
            )
        ],
        response_s=0,
        save_frames=False,
    )
    out = simulate(q)
    assert [r["delta_k"] for r in out["frames"]] == [5, 15, 25, 35]
    b = out["detectors"]["screen"]
    assert b["charge_c"]["sensor"] == pytest.approx(
        d["channels"]["sensor"]["current_a"]
    )
    assert b["energy_j"] == pytest.approx(0.01)
    assert b["tail_j"] == 0
    assert "pixel_w" not in out["frames"][0]["detectors"]["screen"]


def test_wave_interference_during_exposure():
    q = load()
    q["assembly"] = dict(scene=load("wave_scene"))
    q["intervals"] = [dict(start=dict(temperature_c=20), duration_s=2)]
    out = simulate(q)
    assert sum(r["energy_j"] for r in out["detectors"].values()) == pytest.approx(
        out["launched_j"]
    )


@pytest.mark.parametrize(
    "mutate",
    [
        dict(duration_s=0),
        dict(steps=0),
        dict(gain_end=-1),
        dict(end=dict(temperature_c=20, poses={"unknown": {}})),
    ],
)
def test_reject_bad_intervals(mutate):
    q = load()
    q["intervals"][0].update(mutate)
    with pytest.raises(ValueError):
        simulate(q)


def test_reject_crossing_at_sample():
    q = load()
    i = q["intervals"][0]
    i["steps"] = 1
    i["end"]["poses"]["slider"]["shift_mm"] = [4, 0, 20]
    with pytest.raises(ValueError, match="support"):
        simulate(q)


def test_reference_rows_excluded():
    q = load("measurement_check")
    q["readings"][3]["measured"] = 1e6
    q["readings"][0]["standard_uncertainty"] = 3
    a = simulate(q | dict(max_abs_error=10))
    assert a["model_version"] == __version__
    assert a["held_out"]["count"] == 7
    assert a["held_out"]["max_abs_error"] == pytest.approx(50.52)
    assert not a["held_out"]["within_limit"]
    assert a["rows"][0]["residual_over_u"] == pytest.approx((16.64 * (-53) + 865) / 3)
    assert a["rows"][1]["residual_over_u"] is None


def test_independent_glass_data():
    a = simulate(load("studies/silica"))
    assert a["rows"][0]["predicted"] == pytest.approx(-0.001201856)
    assert a["held_out"]["within_limit"] is None


def test_sensor_comparison():
    q = load("measurement_check")
    q.update(
        observable="detector_w",
        index=0,
        target="screen",
        readings=[dict(label="unit", state=dict(temperature_c=20), measured=1)],
    )
    assert simulate(q)["held_out"]["max_abs_error"] == pytest.approx(0)


@pytest.mark.parametrize("case", ["no_test", "label", "target", "dimension", "digest"])
def test_bad_provenance_or_target(case):
    q = load("measurement_check")
    if case == "no_test":
        q["readings"] = [q["readings"][3]]
    if case == "label":
        q["readings"] *= 2
    if case == "target":
        q.update(target="invalid")
    if case == "dimension":
        q.update(index=3)
    if case == "digest":
        q["dataset"]["sha256"] = "invalid"
    with pytest.raises(ValueError):
        simulate(q)


def test_dynamic_hybrid_and_visibility():
    q = load()
    q["assembly"] = dict(
        scene=load("hybrid"),
        mounts=[dict(name="stage", members=["screen"], pivot_mm=[0.5, 0, 20])],
    )
    q["intervals"] = [
        dict(start=dict(temperature_c=20), duration_s=0.001),
        dict(
            start=dict(temperature_c=20, poses=dict(stage=dict(shift_mm=[1, 0, 0]))),
            duration_s=0.003,
        ),
    ]
    out = simulate(q)
    assert out["energy_j"]["detected"] == pytest.approx(0.001)
    assert out["energy_j"]["escaped"] == pytest.approx(0.003)
    assert abs(out["ledger_residual_j"]) < 1e-14


def test_dynamic_force_and_thermal_motion():
    q = load()
    q["assembly"] = load("thermomechanical")["assembly"]
    q["intervals"] = [
        dict(
            start=dict(temperature_c=20),
            end=dict(temperature_c=60, poses=dict(stage=dict(force_n=1))),
            duration_s=0.01,
            steps=4,
        )
    ]
    out = simulate(q)
    for i, f in enumerate(out["frames"]):
        frac = (i + 0.5) / 4
        model = dict(
            operation="thermomechanical",
            assembly=q["assembly"],
            state=dict(
                temperature_c=20 + 40 * frac, poses=dict(stage=dict(force_n=frac))
            ),
        )
        d = simulate(model)["optical"]["detectors"]["screen"]
        np.testing.assert_allclose(
            f["detectors"]["screen"]["pixel_w"],
            d["pixel_area_m2"] * np.array(d["irradiance_w_m2"]),
        )
