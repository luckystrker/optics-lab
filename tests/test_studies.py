import json
from pathlib import Path

import numpy as np
import pytest

from opticslab import spectral, tolerances
from opticslab.jobs import ADAPTER, simulate


def load(name="tolerances"):
    return json.loads(Path(f"examples/{name}.json").read_text())


def light():
    return dict(
        operation="spectral_scene",
        scene=load("hybrid")["wave"],
        wavelength_nm=[400, 450, 600],
        weights=[1, 1, 1],
        mode="density",
        save_cube=True,
    )


def test_density_qe_and_photometry():
    q = light() | dict(
        cmf_xyz=[[1, 0, 0], [0, 1, 0], [0, 0, 1]], quantum_efficiency={"q": [0, 0.5, 0]}
    )
    out = simulate(q)
    d = out["detectors"]["handoff"]
    assert d["power_w"] == pytest.approx(1)
    assert d["XYZ"] == pytest.approx(683 * np.array([0.125, 0.5, 0.375]))
    assert d["xy"] == pytest.approx([0.125, 0.5])
    assert np.asarray(d["XYZ_per_m2"])[..., 1].sum() * d[
        "pixel_area_m2"
    ] == pytest.approx(341.5)
    assert d["luminous_flux_lm"] == pytest.approx(341.5)
    assert d["channels"]["q"]["current_a"] == pytest.approx(0.25 * 450 / 1239.841984)
    np.testing.assert_allclose(
        np.sum([r["irradiance_w_m2"]["handoff"] for r in out["samples"]], axis=0),
        d["irradiance_w_m2"],
    )
    assert abs(out["ledger_residual_w"]) < 1e-14


def test_independent_source_spectra_and_empty_bin():
    scene = load("spectral_scene")["scene"]
    scene["beams"].append(dict(scene["beams"][0], name="aux", power_w=0.02))
    scene["elements"].pop(0)
    q = light() | dict(
        scene=scene, mode="lines", weights=[1, 0, 0], source_weights={"aux": [0, 0, 1]}
    )
    a = simulate(q)
    assert [r["detector_w"]["screen"] for r in a["samples"]] == pytest.approx(
        [0.01, 0, 0.02]
    )
    assert a["launched_w"] == pytest.approx(0.03)
    assert a["samples"][1]["irradiance_w_m2"]["screen"] == [[0]]


def test_spectral_parameters():
    q = load("spectral_scene")
    q["dispersion"].append(
        dict(
            kind="offset",
            path=["elements", 0, "absorption_per_m"],
            values=[0, 1.0, 2.0, 3.0, 4.0],
        )
    )
    bs = list(spectral.bands(ADAPTER.validate_python(q)))
    assert bs[0].elements[0].n > bs[-1].elements[0].n
    assert bs[-1].elements[0].absorption_per_m == 4
    assert len({b.seed for b in bs}) == 5
    assert q["scene"]["elements"][0]["n"] == 1.46


@pytest.mark.parametrize(
    "change",
    [
        dict(mode="density", wavelength_nm=[500], weights=[1]),
        dict(weights=[0] * 3),
        dict(wavelength_nm=[400, 400, 600]),
        dict(source_weights={"bad": [1] * 3}),
        dict(quantum_efficiency={"q": [1, 2, 0]}),
        dict(cmf_xyz=[[0, 1, 0]]),
        dict(
            dispersion=[dict(kind="values", path=["source", "power_w"], values=[1] * 3)]
        ),
        dict(wavelength_nm=[400, 450, 6000]),
        dict(save_cube="False"),
    ],
)
def test_bad_bands(change):
    with pytest.raises(ValueError):
        simulate(light() | change)


def test_digest(tmp_path):
    p = tmp_path / "table"
    p.write_text("555,1,1,1")
    with pytest.raises(ValueError, match="digest"):
        spectral.cie1931(p, [555])
    with pytest.raises(ValueError, match="digest"):
        spectral.d65(p, [555])


def test_table_interpolation(tmp_path, monkeypatch):
    import hashlib

    p = tmp_path / "test.csv"
    p.write_text("500,4\n510,6\n")
    monkeypatch.setattr(
        spectral, "D65_SHA256", hashlib.sha256(p.read_bytes()).hexdigest()
    )
    assert spectral.d65(p, [500, 505, 510]) == [4, 5, 6]
    with pytest.raises(ValueError, match="covers"):
        spectral.d65(p, [490.0])
    p.write_text("500,1,2,3\n510,3,4,5\n")
    monkeypatch.setattr(
        spectral, "CIE_SHA256", hashlib.sha256(p.read_bytes()).hexdigest()
    )
    assert spectral.cie1931(p, [505]) == [[2, 3, 4]]


def study():
    return load() | dict(
        variables=[
            dict(
                name="source",
                path=["source", "power_w"],
                sigma=0.05,
                distribution="uniform",
            )
        ],
        correlation=None,
        scene=load("hybrid")["wave"],
        detector="handoff",
        minimum=0.9,
        maximum=1.1,
    )


def test_uniform_and_derivative():
    q = study()
    a = simulate(q)
    assert a == simulate(q)
    assert a["counts"]["pass"] == 32
    assert a["pass_fraction_bounds"] == [1, 1]
    assert a["pass_wilson95"] is not None
    assert a["statistics"]["rms_sampling_stderr"] == 0
    assert a["sensitivities"]["source"]["derivative"] == pytest.approx(1)
    for row in a["trials"]:
        assert abs(row["offsets"][0]) < 0.05 * np.sqrt(3)
        assert row["value"] == pytest.approx(1 + row["offsets"][0])


def test_correlated_inputs():
    q = ADAPTER.validate_python(load())
    vals = tolerances.samples(
        q.variables, q.correlation, 60000, np.random.default_rng(42)
    )
    np.testing.assert_allclose(
        np.cov(vals.T), [[144, 0.072], [0.072, 0.0004]], rtol=0.025
    )
    with pytest.raises(ValueError, match="positive semidefinite"):
        simulate(load() | dict(correlation=[[1, 1.1], [1.1, 1]]))


@pytest.mark.parametrize(
    "metric,value",
    [
        ("centroid_x_mm", -0.0025),
        ("centroid_y_mm", -0.0025),
        ("rms_radius_mm", 0.005 * np.sqrt(2.5)),
        ("roi_power_w", 0.25),
    ],
)
def test_wave_grid_metrics(metric, value):
    q = study() | dict(metric=metric, samples=2)
    if metric == "roi_power_w":
        q["roi_xywh"] = [2, 2, 2, 2]
    assert simulate(q)["nominal"]["value"] == pytest.approx(value)


def test_invalid_builds_do_not_disappear():
    q = study()
    q["variables"][0]["sigma"] = 2
    a = simulate(q)
    assert a["counts"]["invalid"] > 0
    assert a["statistics"]["resolved"] + a["counts"]["invalid"] == 32
    assert a["sensitivities"]["source"]["derivative"] is None
    assert a["pass_wilson95"] is None
    assert np.diff(a["pass_fraction_bounds"])[0] == pytest.approx(
        a["counts"]["invalid"] / 32
    )


def test_dark_and_unresolved():
    q = study() | dict(
        scene=load()["scene"], detector="A", metric="centroid_x_mm", samples=2
    )
    q["scene"]["elements"][2]["delay_nm"] = 0
    assert simulate(q)["counts"]["dark"] == 2
    q["scene"] = load("spectral_scene")["scene"] | dict(max_events=1, paths=64)
    q["variables"][0]["path"] = ["beams", 0, "power_w"]
    q["variables"][0]["sigma"] = 0.001
    out = simulate(q | dict(detector="screen"))
    assert out["counts"]["unresolved"] == 2
    assert out["statistics"] is None


def test_study_across_hybrid_bands():
    q = load("studies/production")
    q["samples"] = 2
    q["scene"]["scene"]["rays"]["paths"] = 64
    q["scene"]["quantum_efficiency"] = {"test": [1] * 9}
    q.update(metric="current_a", channel="test", roi_xywh=None)
    out = simulate(q)
    assert out["statistics"]["resolved"] == 2
    assert out["statistics"]["rms_sampling_stderr"] > 0
    assert out["nominal"]["value"] > 0
    assert out == simulate(q)
    q["variables"][0]["path"] = ["scene", *q["scene"]["dispersion"][0]["path"]]
    with pytest.raises(ValueError, match="masks"):
        simulate(q)


@pytest.mark.parametrize(
    "path",
    [
        ["elements", 0, "pixels_xy", 1],
        ["elements", -1, "power_w"],
        ["seed"],
        ["pitch_um"],
        ["bad"],
    ],
)
def test_path_restrictions(path):
    q = study()
    q["variables"][0]["path"] = path
    with pytest.raises(ValueError):
        simulate(q)
