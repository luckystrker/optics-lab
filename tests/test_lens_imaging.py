"""Independent imaging limits and checks of the public job contract."""

import json
from pathlib import Path

import numpy as np
import pytest

from opticslab import axial, response
from opticslab.jobs import ADAPTER, simulate
from opticslab.validation import REFERENCE, imaging, objective


def clear(**kwargs):
    return (
        dict(
            operation="lens_imaging",
            pupil=dict(kind="circular", na=0.20),
            bands=[dict(wavelength_nm=500, weight=1)],
            cycles_per_mm=[30, 100, 200, 300, 800, 900],
            samples=256,
        )
        | kwargs
    )


def exact(**kwargs):
    # For index n the back conic of radius -f*(n-1), K=-n² satisfies
    # n*z + sqrt((f-z)²+r²) = f, with z relative to its vertex.
    lens = dict(
        kind="lens",
        name="asphere",
        center_mm=[2, 2, 2],
        normal=[2, 3, 4],
        radius_mm=6,
        faces=[dict(z_mm=0), dict(z_mm=4, curvature_per_mm=-0.08, conic=-2.25)],
        indices=[1.5],
    )
    return clear(
        pupil=dict(kind="traced", lenses=[lens], radius_mm=5, **kwargs), samples=128
    )


def test_clear_psf_and_signed_otf():
    r = simulate(clear())
    assert r["focus_from_last_mm"] is None
    assert r["planes"][0]["bands"][0]["cutoff_per_mm"] == pytest.approx(800)
    p = r["planes"][0]
    assert p["bands"][0]["parseval_error"] < 1e-12
    psf = p["optical_psf"]
    assert psf["axial_relative_to_flat"] == pytest.approx(1)
    assert psf["fwhm_um"] == pytest.approx(0.514496 * 0.5 / 0.2, rel=6e-4)
    assert psf["radial_density_per_mm2"][0] == pytest.approx(np.pi * 400**2, rel=5e-4)
    rows = p["contrast"]
    for row in rows:
        t = min(1.0, row["cycles_per_mm"] / 800)
        expected = 2 / np.pi * (np.arccos(t) - t * np.sqrt(1 - t * t))
        assert row["optical_otf"] == pytest.approx(expected, abs=4e-4)
    # Only the fundamental survives above a third of cutoff.
    assert rows[3]["square_ctf"] == pytest.approx(rows[3]["detected_mtf"] * 4 / np.pi)
    assert rows[-1]["square_ctf"] == rows[-2]["square_ctf"] == 0


@pytest.mark.parametrize("focus", ["minimum_rms", "minimum_opd", 25.0])
def test_exact_focus_in_a_rotated_lens(focus):
    r = simulate(exact(focus=focus))
    assert r["focus_from_last_mm"] == pytest.approx(25, abs=1e-10)
    p = r["planes"][0]
    assert p["bands"][0]["rms_radius_um"] < 1e-9
    assert p["bands"][0]["pv_waves"] < 1e-8
    assert p["optical_psf"]["axial_relative_to_flat"] == pytest.approx(1)
    assert 0.9 < r["collected_fraction"] < 0.93


def test_aperture_cuts_power_before_normalization():
    r = simulate(clear(collection_na=0.1))
    b = r["bands"][0]
    assert b["direct_fraction"] == 1
    assert b["collected_fraction"] == pytest.approx(0.25)
    assert r["planes"][0]["bands"][0]["cutoff_per_mm"] == pytest.approx(400)
    assert r["planes"][0]["optical_psf"]["fwhm_um"] == pytest.approx(2.5725, abs=0.002)
    j = exact()
    full = simulate(j)
    clipped = simulate(j | dict(collection_na=0.12))
    assert clipped["bands"][0]["direct_fraction"] == full["collected_fraction"]
    assert 0 < clipped["collected_fraction"] < full["collected_fraction"]
    assert clipped["focus_from_last_mm"] == pytest.approx(25, abs=1e-10)
    assert clipped["planes"][0]["bands"][0]["pv_waves"] < 1e-8


def test_defocus_inversion_slit_zero_and_ambiguous_width():
    rows = simulate(clear(offsets_mm=[-0.05, 0, 0.05]))["planes"]
    assert rows[0]["contrast"][1]["optical_otf"] < -0.09
    assert rows[0]["contrast"][1]["signed_bar_center"] < 0
    assert rows[0]["contrast"][1]["square_ctf"] > 0
    assert rows[0]["optical_psf"]["fwhm_um"] is None
    for a, b in zip(rows[0]["contrast"], rows[2]["contrast"], strict=True):
        assert a == pytest.approx(b, abs=1e-12)
    out = simulate(clear(slit_um=10))["planes"][0]["contrast"][1]
    assert out["optical_mtf"] > 0.8
    assert out["detected_mtf"] < 1e-14
    assert out["square_ctf"] < 1e-14


def test_signed_harmonics_have_moving_extrema():
    # 3*cos(t) - cos(3*t) has a maximum away from the bar centre.
    center, peak = response.square(np.array([1, 3]), np.array([0.3, 0.3]))
    assert center == pytest.approx(0.8 / np.pi)
    assert peak == pytest.approx(1.6 / np.pi / np.sqrt(2), abs=1e-6)


def test_polychromatic_signed_sum_precedes_magnitude():
    request = clear(offsets_mm=[0.04], cycles_per_mm=[100])
    bands = [dict(wavelength_nm=500, weight=3), dict(wavelength_nm=1350, weight=1)]

    def row(spectrum):
        return simulate(request | dict(bands=spectrum))["planes"][0]["contrast"][0]

    first, second = row(bands[:1]), row(bands[1:])
    combined = row(bands)
    assert first["optical_otf"] < 0 < second["optical_otf"]
    assert combined["optical_mtf"] == pytest.approx(
        abs(0.75 * first["optical_otf"] + 0.25 * second["optical_otf"])
    )
    assert (
        combined["optical_mtf"]
        < 0.75 * first["optical_mtf"] + 0.25 * second["optical_mtf"]
    )


def test_common_plane_and_power_weighted_spectral_dispersion():
    q = json.loads(Path("examples/lens_imaging.json").read_text())
    r = simulate(q)
    single = [simulate(q | dict(bands=[b])) for b in q["bands"]]
    planes = [b["focus_from_last_mm"] for b in single]
    assert min(planes) < r["focus_from_last_mm"] < max(planes)
    assert max(planes) - min(planes) > 0.25
    assert r["collected_fraction"] == pytest.approx(
        (single[0]["collected_fraction"] + 2 * single[1]["collected_fraction"]) / 3
    )
    assert sum(b["detected_weight"] for b in r["bands"]) == pytest.approx(1.0)
    assert all(
        r["planes"][1]["bands"][i]["rms_radius_um"]
        > b["planes"][1]["bands"][0]["rms_radius_um"]
        for i, b in enumerate(single)
    )


@pytest.mark.parametrize(
    "bad,reason",
    [
        (dict(samples=71), "even"),
        (dict(samples=4096, offsets_mm=[0.0] * 5), "smaller batches"),
        (dict(samples=128, offsets_mm=[1.0]), "Undersampled"),
        (dict(cycles_per_mm=[1]), "one target period"),
        (dict(cycles_per_mm=[0]), "greater than"),
        (dict(pupil=dict(kind="circular", na=1)), "less than"),
        (dict(slit_um=-1), "greater than"),
        (dict(collection_na=0), "greater than"),
        (
            dict(bands=[dict(weight=1, wavelength_nm=500, indices={"lens": [1.5]})]),
            "no refractive regions",
        ),
    ],
)
def test_bad_request_rejected_before_fourier_sweep(bad, reason):
    with pytest.raises(ValueError, match=reason):
        ADAPTER.validate_python(clear(**bad))


@pytest.mark.parametrize(
    "change,reason",
    [
        ("tilt", "coaxial"),
        ("duplicate", "distinct"),
        ("overlap", "gap"),
        ("coating", "smooth"),
        ("miss", "intersection|Invalid path"),
        ("diverging", "converging"),
        ("tiny_stop", "unresolved"),
        ("detector", "beyond"),
        ("override", "Unknown group"),
        ("region", "adjacent"),
    ],
)
def test_invalid_lens_train(change, reason):
    j = exact()
    p = j["pupil"]
    lens = p["lenses"][0]
    if change in {"tilt", "overlap", "duplicate"}:
        new = lens.copy()
        p["lenses"].append(new)
        if change != "duplicate":
            new["name"] = "second"
        if change == "tilt":
            new["normal"] = [0, 0, 1]
    if change == "coating":
        lens["faces"][0]["rough_alpha"] = 0.3
    if change == "miss":
        p["radius_mm"] = 6.5
    if change == "diverging":
        lens["faces"][1]["curvature_per_mm"] = 0.08
    if change == "tiny_stop":
        j["collection_na"] = 0.001
    if change == "detector":
        j["offsets_mm"] = [-26]
    if change == "override":
        j["bands"][0]["indices"] = {"unknown": [1.5]}
    if change == "region":
        lens["indices"] = [1.5, 1.4]
    with pytest.raises((ValueError, ArithmeticError), match=reason):
        ADAPTER.validate_python(j)


def test_axial_eikonal_derivative_is_ray_intercept():
    data = json.loads(REFERENCE.read_text())["objective"]
    f = axial.trace(objective.prescription(data), np.linspace(0, 35, 1025), 1127.858)
    q = f.sine
    b = 96.8
    phi = f.opd - q * q / (1 + np.sqrt(1 - q * q)) * b
    gradient = np.gradient(phi, q, edge_order=2)
    assert np.max(abs(gradient - f.x - b * f.slope)) < 6e-7


def test_external_imaging_rows_and_no_observation_leakage():
    sources = json.loads(REFERENCE.read_text())
    data = sources["point_spread"]
    data["fwhm_um"][0] = 20.0
    data["mtf"][0][0] = 0.1
    r = imaging.point_spread(data, False)
    assert r["fwhm_um"]["held_out"]["count"] == 4
    assert r["mtf"]["held_out"]["count"] == 16
    assert r["fwhm_um"]["rows"][0]["predicted"] == pytest.approx(1.369, abs=0.001)
    assert r["mtf"]["rows"][0]["predicted"] == pytest.approx(0.747, abs=0.001)
    data = sources["star"]
    data["contrast"][-2] = 1.0
    s = imaging.star(data, False)
    assert s["contrast"]["held_out"]["count"] == 11
    row = s["contrast"]["rows"][-2]
    assert row["optical_square"] > row["predicted"] > row["optical_mtf"]
    assert row["predicted"] == pytest.approx(0.5921, abs=0.0005)
    data["cycles_per_mm"][-1] = data["target_limit_per_mm"]
    with pytest.raises(ValueError, match="target limit"):
        imaging.star(data, False)


@pytest.mark.parametrize(
    "exit,reason",
    [
        (25.1, "exit plane"),
        (24.99999, "Subwavelength"),
    ],
)
def test_exit_plane_limit(exit, reason):
    with pytest.raises(ValueError, match=reason):
        simulate(exact(exit_plane_mm=exit))


def test_exit_plane_cannot_be_beyond_a_caustic():
    with pytest.raises(ValueError, match="caustic"):
        simulate(exact(exit_plane_mm=26.0, focus=27.0))
