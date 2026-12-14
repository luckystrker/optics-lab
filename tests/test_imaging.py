import numpy as np
import pytest
from pydantic import ValidationError

from opticslab import eye, films, imaging
from opticslab.jobs import simulate

CLEAR = (imaging.Zone(1),)


def focus(zones=CLEAR, bands=((500, 1),), n=128):
    return imaging.through_focus(
        3, n, 400, [2.0, 2.5, 3.0], [0, 0.25, 1, 3, 7], bands, zones=zones
    )


def test_matched_focus_and_geometric_control():
    a, b, c = focus()["samples"]
    assert b["clear_geometric_rms_mrad"] == 0
    assert b["relative_axial_intensity"] == pytest.approx(1)
    assert b["wave_mtf"][3] == pytest.approx(
        2 / np.pi * (np.pi / 3 - np.sqrt(3) / 4), abs=0.001
    )
    assert b["wave_mtf"][-1] == 0
    np.testing.assert_allclose(a["wave_mtf"], c["wave_mtf"], atol=1e-13)
    xy, w = eye.pupil(3, 24, 128)
    _, rms, m = eye.point(xy, w, 400, 2.0, [0, 0.25, 1, 3, 7])
    assert a["clear_geometric_rms_mrad"] == pytest.approx(rms)
    np.testing.assert_allclose(a["clear_geometric_mtf"], m, atol=1e-12)


def test_uniform_film_preserves_normalized_mtf_but_loses_light():
    layer = films.Layer(1.4 + 0.1j, 100)
    s, _ = films.stack([layer], 500)
    coated = focus([imaging.Zone(1, (layer,))])
    assert coated["throughput"] == pytest.approx(s.T)
    for a, b in zip(focus()["samples"], coated["samples"], strict=True):
        np.testing.assert_allclose(a["wave_mtf"], b["wave_mtf"], atol=1e-13)
        assert b["relative_axial_intensity"] == pytest.approx(
            a["relative_axial_intensity"] * s.T
        )


def test_zone_phase_is_relative_to_displaced_air():
    def zone(n):
        return [imaging.Zone(2**-0.5, (films.Layer(n, 500),)), imaging.Zone(1)]

    # 500 nm of index 1.5 is three half-waves. The air path is one wave.
    # This phase step cancels the on-axis amplitude for equal areas.
    a = focus(zone(1.5))
    assert a["throughput"] == pytest.approx(1)
    assert a["samples"][1]["relative_axial_intensity"] < 1e-4
    empty = focus(bands=[(430, 1), (620, 1)])
    air = focus(zone(1), bands=[(430, 1), (620, 1)])
    np.testing.assert_allclose(
        air["samples"][1]["wave_mtf"], empty["samples"][1]["wave_mtf"], atol=1e-13
    )


def test_incoherent_bands_weight_complex_otf_before_modulus():
    # Confirm signed transfer using direct shifted pupil products at a
    # frequency coinciding with integer shifts in both spectral bands.
    zone = (imaging.Zone(1, (films.Layer(1.8 + 0.02j, 120),)),)
    bands = [(400, 1), (600, 2)]
    numerator = denominator = 0.0
    # pitch 20 um, frequency 1 cycle/mrad -> shift 20 or 30 samples.
    products = []
    for wavelength, weight in bands:
        field, pitch = imaging.pupil_field(3, 152, wavelength, 400, 2, zones=zone)
        shift = int(wavelength / pitch)
        value = np.sum(field[:, :-shift] * field[:, shift:].conj()).real
        products.append(value)
        numerator += weight * value
        denominator += weight * np.sum(abs(field) ** 2)
    assert products[0] * products[1] < 0
    row = focus(zone, bands, 152)["samples"][0]
    assert row["wave_mtf"][2] == pytest.approx(abs(numerator) / denominator, abs=1e-13)


def test_geometric_limit_at_short_wavelengths():
    errors = []
    for w in [600, 300, 150]:
        row = imaging.through_focus(2, 256, 250, [4.5], [0.25], [(w, 1)])["samples"][0]
        errors.append(abs(row["wave_mtf"][0] - row["clear_geometric_mtf"][0]))
    assert errors[0] > errors[1] > errors[2]
    assert errors[2] < 0.02


def test_dark_pupil_and_validation():
    zone = imaging.Zone(1, (films.Layer(1 + 2j, 1e6),))
    r = focus([zone])
    assert r["throughput"] == 0 and r["samples"][0]["wave_mtf"] is None
    job = dict(
        operation="wave_focus",
        bands=[dict(wavelength_nm=500, weight=1)],
        focus_dpt=[2.5],
        pupil_mm=3,
        distance_mm=400,
        cycles_per_mrad=[0],
    )
    assert simulate(job)["throughput"] == 1
    for patch in (
        {"zones": [dict(outer_radius=0.8, layers=[])]},
        {"samples": 8, "focus_dpt": [8]},
        {"samples": True},
        {"zones": [dict(outer_radius=0.5, layers=[])] * 2},
    ):
        with pytest.raises(ValidationError):
            simulate(job | patch)
