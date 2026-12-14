import hashlib
import json
from pathlib import Path

import numpy as np
import pytest

from opticslab import __version__
from opticslab.jobs import simulate
from opticslab.validation import REFERENCE, compare, glass, objective, slits


def data(name):
    return json.loads(REFERENCE.read_text())[name]


@pytest.mark.parametrize(
    "bad", [dict(case="alloy"), dict(refine="false"), dict(case="glass", n=1.5)]
)
def test_fixed_protocol(bad):
    with pytest.raises(ValueError):
        simulate(dict(operation="optical_validation", **bad))


def test_fixture_metadata():
    q = json.loads(Path("examples/optical_validation.json").read_text())
    r = simulate(q | dict(case="slits"))
    assert set(r["cases"]) == {"slits"}
    assert r["model_version"] == __version__
    assert r["data_sha256"] == hashlib.sha256(REFERENCE.read_bytes()).hexdigest()
    for source in json.loads(REFERENCE.read_text()).values():
        assert len(bytes.fromhex(source["sha256"])) == 32
        assert (
            source["rights"]
            and source["citation"]
            and source["url"].startswith("https://")
        )


def test_no_validation_from_exclusions():
    with pytest.raises(ValueError, match="held-out"):
        compare([dict(split="calibration", observed=2, predicted=2)])


def test_glass_observations_do_not_leak(monkeypatch):
    # The actual packet sweep runs in the CLI example and the benchmark.
    monkeypatch.setattr(
        glass, "packet_run", lambda n, a, *args: glass.reflectance(n, a)
    )
    d = data("glass")
    a = glass.run(d, False)
    assert a["held_out"]["count"] == 12
    assert a["effective_index"] == pytest.approx(1.524954295)
    assert a["rows"][0]["split"] == "calibration"
    d["plot_y_px"][-1] += 10
    b = glass.run(d, False)
    assert b["effective_index"] == a["effective_index"]
    assert a["rows"][-1]["predicted"] == b["rows"][-1]["predicted"]
    assert a["held_out"] != b["held_out"]
    for row in a["rows"]:
        assert row["bare_stack"] == pytest.approx(row["predicted"])
        low, high = row["calibration_pixel_range"]
        assert low < row["predicted"] < high
    assert a["rows"][-1]["observed"] > a["rows"][-1]["calibration_pixel_range"][1]


def test_index_calibration_inversion():
    assert glass.fit_index(7.5, glass.reflectance(1.57, 7.5)) == pytest.approx(1.57)
    with pytest.raises(ValueError):
        glass.fit_index(7.5, -1)


def test_fringe_positions_and_duplicate_labels():
    r = slits.run(data("slits"), False)
    assert r["maxima"]["held_out"]["count"] == 4
    assert r["minima"]["held_out"]["count"] == 6
    assert r["origin_mm"] == 70.89
    assert [
        row["observed"] for row in r["maxima"]["rows"] if row["split"] == "ambiguous"
    ] == [73.29, 74.42]
    assert r["minima"]["held_out"]["rmse"] == pytest.approx(0.77578, abs=1e-4)
    for name in ("maxima", "minima"):
        for row in r[name]["rows"]:
            assert row["residual"] == pytest.approx(row["predicted"] - row["observed"])


def test_no_aperture_rounding_or_clipped_extrema():
    with pytest.raises(ValueError, match="width"):
        slits.features(data("slits"), 3, 10)
    x = np.arange(10)
    assert slits.extremum(x, -((x - 4.25) ** 2), 4, 3, True) == pytest.approx(4.25)
    for width in (0.5, 3):
        with pytest.raises(ArithmeticError):
            slits.extremum(x, x, 4, width, True)


def test_objective_is_conditional_not_a_fit():
    d = data("objective")
    d["square_modulation"] = 0.1
    r = objective.run(d, False)
    assert r["observed"] == 0.1
    wave = r["wave"]
    primary = wave["full_aperture"]
    assert primary["square_ctf"] == pytest.approx(0.03305, abs=0.0002)
    assert primary["residual"] == pytest.approx(primary["square_ctf"] - 0.1)
    assert primary["signed_bar_center"] < 0
    assert primary["curve_rmse"] > 0.4
    assert wave["dispersion_control"]["minimum_rms"]["square_ctf"] == pytest.approx(
        0.283, abs=0.001
    )
    stop = wave["acceptance"][2]
    assert stop["collection_na"] == 0.15
    a, b, c = stop["fixed_plane"], stop["minimum_rms"], stop["minimum_opd"]
    assert a["focus_from_last_mm"] == primary["focus_from_last_mm"]
    assert a["detected_otf"] < 0 and b["detected_otf"] > 0
    assert a["collected_fraction"] < a["direct_fraction"] * 0.5
    assert b["rms_radius_um"] < c["rms_radius_um"]
    assert b["rms_waves"] > c["rms_waves"]
    assert b["square_ctf"] == pytest.approx(0.674, abs=0.001)
    assert c["curve_rmse"] == pytest.approx(0.057, abs=0.001)
    assert c["slit"][-1]["square_ctf"] < c["square_ctf"]
    assert r["bench"]["modulation"] == pytest.approx(0.02994, abs=0.0001)
    assert r["collimated_control"]["modulation"] > 0.85
    assert r["ray_reference"]["effective_focal_mm"]["predicted_mm"] == pytest.approx(
        147.58401
    )
    assert r["residual"] == pytest.approx(r["bench"]["modulation"] - 0.1)
    assert r["object_distance_mm"] == pytest.approx(1127.858, rel=1e-5)


def test_azimuthal_contrast_extremes():
    w = np.ones(1)
    assert objective.modulation(np.array([0.01]), w, 1) == pytest.approx(1)
    # A uniform circle diameter of one full period projects more weight at
    # its edges. A bright bar covers 1/3 or 2/3 of the ring at the extrema.
    assert objective.modulation(np.array([0.5]), w, 1) == pytest.approx(1 / 3)
    with pytest.raises(ArithmeticError):
        objective.rays(data("objective"), np.array([40.0]))
