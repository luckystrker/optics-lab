import numpy as np
import pytest
from pydantic import ValidationError

from opticslab.jobs import simulate
from opticslab.wave import circular_pupil, diffraction, propagate


@pytest.mark.parametrize("shape", [(3, 6), (4, 5), (9, 9)])
@pytest.mark.parametrize("padding", [1, 2, 3])
def test_identity_and_crop_alignment(shape, padding):
    rng = np.random.default_rng(16)
    a = rng.normal(size=shape) + 1j * rng.normal(size=shape)
    result = propagate(a, 0.12, 540, 0, padding=padding)
    np.testing.assert_allclose(result.field, a, atol=1e-14)
    assert result.input_norm2 == pytest.approx(result.cropped_norm2)


def test_tilt_phase_and_flux():
    # 3-4-5 triangle: pitch = lambda/3, a single bin on a five-column grid.
    a = np.broadcast_to(np.exp(2j * np.pi * np.arange(5) / 5), (7, 5))
    r = propagate(a, 0.2, 600, 0.00015)
    np.testing.assert_allclose(r.field, a * np.exp(2j * np.pi * 0.25 * 0.8), atol=1e-14)
    assert r.input_axial_flux == pytest.approx(35 * 0.8)
    assert r.output_axial_flux == pytest.approx(r.input_axial_flux)
    assert r.evanescent_norm2 < 1e-26
    assert r.output_norm2 == pytest.approx(35)


def test_evanescent_decay_and_grazing():
    field = np.tile([1, -1] * 4, (4, 1))
    # At exactly two samples per wavelength the Nyquist mode is grazing.
    r = propagate(field, 0.25, 500, 0.5)
    np.testing.assert_allclose(r.field, field, atol=1e-14)
    assert r.input_axial_flux == 0
    # With half that pitch the same mode decays over a quarter wavelength.
    r = propagate(field, 0.125, 500, 0.000125)
    np.testing.assert_allclose(
        r.field, field * np.exp(-np.pi * np.sqrt(3) / 2), atol=1e-14
    )
    assert r.evanescent_norm2 == pytest.approx(field.size)
    assert r.output_norm2 < r.input_norm2
    assert r.output_axial_flux == 0


def test_composition_without_crop_and_mixed_modes():
    rng = np.random.default_rng(5)
    a = rng.normal(size=(11, 12))
    full = propagate(a, 0.15, 470, 0.001)
    half = propagate(a, 0.15, 470, 0.0005)
    again = propagate(half.field, 0.15, 470, 0.0005)
    np.testing.assert_allclose(full.field, again.field, atol=1e-14)
    assert 0 < full.evanescent_norm2 < full.input_norm2
    assert full.output_norm2 < full.input_norm2
    assert full.output_axial_flux == pytest.approx(full.input_axial_flux, rel=1e-13)


def test_light_outside_returned_window_is_accounted_for():
    a = np.zeros((15, 18))
    a[7, 9] = 1
    r = propagate(a, 1, 500, 0.06, padding=4)
    assert 0 < r.cropped_norm2 < 0.5 * r.output_norm2
    assert r.output_norm2 == pytest.approx(1)
    assert r.output_axial_flux == pytest.approx(r.input_axial_flux)


def test_gaussian_reference_and_padding():
    # In the small-angle regime the second moment approaches the paraxial waist.
    x = (np.arange(128) - 64) * 600 / 128
    a = np.exp(-(x[:, None] ** 2 + x[None, :] ** 2) / 30**2)
    field = propagate(a, 600 / 128, 500, 10, padding=2).field
    np.testing.assert_allclose(
        field, propagate(a, 600 / 128, 500, 10, padding=3).field, atol=2e-10
    )
    i = abs(field) ** 2
    radius = 2 * np.sqrt((i * x[None, :] ** 2).sum() / i.sum())
    assert radius == pytest.approx(
        30 * np.hypot(1, 10000 * 0.5 / (np.pi * 30**2)), rel=2e-5
    )


def test_rectangular_pupil_transfer_and_complex_phase_ramp():
    a = np.ones((5, 8))
    r = diffraction(a, 10, 500, 40, padding=3)
    assert r.image_pitch_um == pytest.approx((2000 / 15, 2000 / 24))
    assert r.frequency_step_per_mm == 0.5
    assert r.parseval_ratio == pytest.approx(1)
    assert r.psf.sum() == pytest.approx(1)
    np.testing.assert_allclose(
        r.mtf[7, 12:], np.maximum(0, 1 - np.arange(12) / 8), atol=1e-14
    )
    np.testing.assert_allclose(
        r.mtf[7:, 12], np.maximum(0, 1 - np.arange(8) / 5), atol=1e-14
    )
    shifted = diffraction(
        a * np.exp(2j * np.pi * np.arange(8) / 8), 10, 500, 40, padding=3
    )
    np.testing.assert_allclose(shifted.psf, np.roll(r.psf, 3, axis=1), atol=1e-14)
    np.testing.assert_allclose(shifted.mtf, r.mtf, atol=1e-14)
    assert not np.allclose(shifted.otf, r.otf)


def test_circular_mtf_converges_to_overlap_of_disks():
    errors = []
    for n in (64, 128, 256, 512):
        pitch = 1200 / n
        result = diffraction(circular_pupil(n, pitch, 0.96), pitch, 500, 40)
        u = np.minimum(1, np.arange(n) * result.frequency_step_per_mm / 48)
        reference = 2 / np.pi * (np.arccos(u) - u * np.sqrt(1 - u**2))
        errors.append(np.max(abs(result.mtf[n, n:] - reference)))
    assert errors[-1] < 1.1e-4
    assert np.all(np.diff(errors) < 0)


@pytest.mark.parametrize(
    "patch",
    [
        {"field_imag": [[1, 2], [3, 4], [5, 6]]},
        {"field_real": [[1, 2], [1, 2, 3]]},
        {"distance_mm": -1},
        {"padding": True},
        {"padding": 1024},
        {"pitch_um": 0},
        {"wavelength_nm": float("inf")},
    ],
)
def test_bad_propagation_request(patch):
    request = dict(
        operation="propagate",
        field_real=[[1, 0], [0, 1]],
        pitch_um=1,
        wavelength_nm=500,
        distance_mm=0,
    )
    with pytest.raises(ValidationError):
        simulate(request | patch)


def test_dark_pupil_and_complex_json():
    grid = dict(field_real=[[0, 0], [0, 0]], pitch_um=1, wavelength_nm=500)
    with pytest.raises(ValidationError):
        simulate(dict(operation="diffraction", **grid, focal_mm=100))
    imaginary = [[1, 0], [0, -1]]
    r = simulate(
        dict(operation="propagate", **grid, field_imag=imaginary, distance_mm=0)
    )
    np.testing.assert_allclose(r["field_imag"], imaginary, atol=1e-14)
    with pytest.raises(ValueError):
        diffraction(imaginary, 1, 500, 100, padding=1)
    with pytest.raises(ValueError):
        circular_pupil(8, 10, 0.5)
