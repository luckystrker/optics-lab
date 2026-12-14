"""Physical limits of the optional angular source in lens_imaging."""

import json
from pathlib import Path

import numpy as np
import pytest

from opticslab import grating
from opticslab.jobs import ADAPTER, simulate


def clear(sigma=0, directions=1024, **kwargs):
    return (
        dict(
            operation="lens_imaging",
            bar_source=dict(sigma=sigma, samples=directions),
            pupil=dict(kind="circular", na=0.1),
            bands=[dict(wavelength_nm=500, weight=1)],
            cycles_per_mm=[150.0],
            samples=256,
        )
        | kwargs
    )


def illuminated(**kwargs):
    return simulate(clear(**kwargs))["planes"][0]["illuminated_bars"]


def test_point_source_grating_in_focus():
    result = illuminated()
    assert result["source_samples"] == 1
    row = result["contrast"][0]
    b = 2 / np.pi
    assert row["cosine_relative_to_blank"] == pytest.approx(
        [0.25 + 0.5 * b**2, b, 0.5 * b**2], abs=1e-14
    )
    assert row["max_relative_to_blank"] == pytest.approx((0.5 + b) ** 2)
    assert row["min_relative_to_blank"] == pytest.approx(0, abs=1e-10)
    assert row["square_ctf"] == pytest.approx(1, abs=1e-9)
    assert 0.96 < row["signed_bar_center"] < 0.98


def test_quadrature_erases_odd_harmonic_but_even_contrast_survives():
    ds = 1 - np.sqrt(1 - (0.0005 * 150) ** 2)
    quarter = 0.0005 / (4 * ds)
    r = simulate(clear(offsets_mm=[-quarter, 0, quarter, 2 * quarter]))
    left, direct, right, rev = [
        row["illuminated_bars"]["contrast"][0] for row in r["planes"]
    ]
    assert left["cosine_relative_to_blank"] == pytest.approx(
        right["cosine_relative_to_blank"]
    )
    assert abs(right["signed_bar_center"]) < 1e-10
    assert right["min_relative_to_blank"] == pytest.approx(0.25)
    assert right["square_ctf"] == pytest.approx(4 / (0.5 * np.pi**2 + 4))
    assert rev["signed_bar_center"] == pytest.approx(-direct["signed_bar_center"])
    assert rev["square_ctf"] == pytest.approx(direct["square_ctf"])


def test_coherent_cutoff_includes_edge_and_blocks_larger_orders():
    edge, lost = illuminated(cycles_per_mm=[200, 200.01])["contrast"]
    assert edge["square_ctf"] > 0.999
    assert lost["square_ctf"] == 0
    assert lost["mean_relative_to_blank"] == 0.25
    assert lost["signed_bar_center"] == 0
    # Tilting illumination admits an order outside the axial coherent cutoff.
    row = illuminated(sigma=0.5, cycles_per_mm=[250])["contrast"][0]
    assert 0 < row["square_ctf"] < 1


def test_slit_average_and_spectral_weights_precede_contrast():
    blank = illuminated(sigma=0.5, slit_um=1000 / 150)["contrast"][0]
    assert blank["square_ctf"] == pytest.approx(0, abs=1e-14)
    assert blank["min_relative_to_blank"] == pytest.approx(
        blank["mean_relative_to_blank"]
    )
    b = [dict(wavelength_nm=500, weight=1), dict(wavelength_nm=800, weight=3)]
    both = illuminated(bands=b)["contrast"][0]
    first = illuminated(bands=b[:1])["contrast"][0]
    # The second band has no nonzero diffraction order, but adds a DC term.
    want = 0.25 * np.array(first["cosine_relative_to_blank"])
    want[0] += 0.75 * 0.25
    assert both["cosine_relative_to_blank"] == pytest.approx(want)
    assert both["square_ctf"] != pytest.approx(0.25 * first["square_ctf"])


def test_matched_disk_first_cosine_is_incoherent_otf_times_two_over_pi():
    request = clear(
        sigma=1,
        directions=16384,
        cycles_per_mm=[75, 120, 250, 300, 410],
        offsets_mm=[0, 0.073],
    )
    for plane in simulate(request)["planes"]:
        for finite, ref in zip(
            plane["illuminated_bars"]["contrast"], plane["contrast"], strict=True
        ):
            series = finite["cosine_relative_to_blank"]
            first = series[1] if len(series) > 1 else 0
            assert np.pi * first / 2 == pytest.approx(ref["optical_otf"], abs=0.0015)


def test_direct_spectral_lens_grating_and_incoherent_reference():
    request = json.loads(Path("examples/lens_imaging.json").read_text())
    both = simulate(request)
    basic = simulate(request | dict(bar_source=None))
    for plane, original in zip(both["planes"], basic["planes"], strict=True):
        partial = plane.pop("illuminated_bars")
        assert plane == original
        assert sum(b["blank_weight"] for b in partial["bands"]) == pytest.approx(1)
        for out in partial["contrast"]:
            assert 0 <= out["square_ctf"] <= 1
            assert abs(out["signed_bar_center"]) <= out["square_ctf"] + 1e-9
            assert out["min_relative_to_blank"] >= 0


@pytest.mark.parametrize(
    "source",
    [
        dict(sigma=-0.1),
        dict(sigma=1.1),
        dict(sigma=True),
        dict(sigma=0.5, samples=0),
        dict(sigma=0.5, samples=65537),
        dict(sigma=0.1, angle=2),
        {},
    ],
)
def test_bad_sources(source):
    with pytest.raises(ValueError):
        ADAPTER.validate_python(clear(bar_source=source))


def test_work_bound_before_allocating_orders():
    with pytest.raises(ValueError, match="grating sweep"):
        ADAPTER.validate_python(clear(sigma=1, directions=65536, cycles_per_mm=[2] * 4))


def test_extrema_of_a_multiharmonic_series_against_direct_summation():
    c = np.array([0.75, -0.1, 0.07, 0.07, -0.04, 0.02])
    z = grating.measure(c, 30, 0.004)
    phi = np.linspace(0, 2 * np.pi, 50001)
    image = sum(b * np.sinc(i * 0.12) * np.cos(i * phi) for i, b in enumerate(c))
    assert z["min_relative_to_blank"] == pytest.approx(image.min(), abs=1e-8)
    assert z["max_relative_to_blank"] == pytest.approx(image.max(), abs=1e-8)
