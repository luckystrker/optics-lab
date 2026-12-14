import numpy as np
import pytest

from opticslab import coherence, wave


def fields():
    rng = np.random.default_rng(42)
    return rng.normal(size=(3, 5, 4)) + 1j * rng.normal(size=(3, 5, 4))


@pytest.mark.parametrize("distance", [0, 0.003, 1])
def test_direct_mutual_intensity_sum(distance):
    f = fields()
    # Complex correlation, unequal powers and a non-orthogonal basis.
    a = np.array([[1, 0.5j], [0.2j, 0.3], [0.4, 1]])
    c = a @ a.conj().T
    out = coherence.propagate(f, c, 0.2, 520, distance_mm=distance, padding=3)
    propagated = np.stack(
        [wave.propagate(x, 0.2, 520, distance, padding=3).field for x in f]
    )

    def intensity(samples):
        return np.einsum("ij,iyx,jyx->yx", c, samples, samples.conj()).real

    np.testing.assert_allclose(out.intensity, intensity(propagated), atol=1e-12)
    assert out.input_norm2 == pytest.approx(intensity(f).sum())
    assert out.window_norm2 <= out.output_norm2 + 1e-12
    if distance:
        assert out.output_norm2 < out.input_norm2


def test_incoherent_unequal_powers_focal():
    f = fields()
    weights = [0.1, 2, 0]
    out = coherence.propagate(f, np.diag(weights), 10, 500, focal_mm=50)
    expected = 0
    for w, u in zip(weights, f, strict=True):
        image = wave.diffraction(u, 10, 500, 50)
        expected += w * image.psf * np.sum(abs(u) ** 2)
        assert image.image_pitch_um == out.pitch_yx_um
    np.testing.assert_allclose(out.intensity, expected)
    assert out.output_norm2 == pytest.approx(out.input_norm2)


@pytest.mark.parametrize("gamma", [0, 1, -1, 0.3 + 0.4j, 0.8j, -0.2j])
def test_two_pinhole_interference(gamma):
    u = np.zeros((2, 2, 4))
    u[0, 1, 1] = u[1, 1, 2] = 1
    c = np.array([[1, gamma], [np.conj(gamma), 1]])
    out = coherence.propagate(u, c, 10, 500, focal_mm=40)
    expected = (1 + np.real(gamma * np.exp(1j * np.arange(-4, 4) * 2 * np.pi / 8))) / 16
    np.testing.assert_allclose(out.intensity[2], expected, atol=1e-14)
    assert out.pitch_yx_um == (500, 250)


def test_dark_and_cancelled():
    f = np.ones((2, 2, 2))
    for c in (np.zeros((2, 2)), [[1, -1], [-1, 1]]):
        out = coherence.propagate(f, c, 5, 500, focal_mm=10)
        assert out.output_norm2 == pytest.approx(0, abs=1e-25)
        assert out.intensity.shape == (4, 4)
        assert out.input_norm2 == pytest.approx(0, abs=1e-25)


@pytest.mark.parametrize(
    "c",
    [
        np.eye(3),
        [[1, 1], [0, 1]],
        [[1, 2], [2, 1]],
        -1e-22 * np.eye(2),
        np.full((2, 2), np.nan),
    ],
)
def test_bad_covariance(c):
    with pytest.raises(ValueError):
        coherence.factor(c, 2)


@pytest.mark.parametrize(
    "kw",
    [
        {},
        {"distance_mm": 1, "focal_mm": 1},
        {"distance_mm": -1},
        {"padding": 1, "focal_mm": 1},
    ],
)
def test_bad_plane(kw):
    with pytest.raises(ValueError):
        coherence.propagate(fields(), np.eye(3), 10, 500, **kw)


@pytest.mark.parametrize("scale", [1e-315, 1e-50, 1, 1e250])
def test_covariance_relative_scale(scale):
    c = np.eye(2) * scale
    b = coherence.factor(c, 2)
    np.testing.assert_allclose(b @ b.conj().T, c, atol=0, rtol=1e-8)
