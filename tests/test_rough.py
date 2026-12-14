import numpy as np
import pytest

from opticslab import rough
from opticslab.interface import boundary


@pytest.mark.parametrize(
    "theta,n1,n2", [(0, 1, 1.5), (35, 1, 1.5), (40, 1.5, 1), (60, 1.5, 1), (80, 1, 1)]
)
def test_smooth_limit(theta, n1, n2):
    b = boundary(n1, n2, np.sin(np.deg2rad(theta)))
    spec = 1 - (b.ts + b.tp) / 2
    assert rough.reflectance(theta, 1e-6, n1, n2) == pytest.approx(spec, abs=2e-8)


def test_normal_brdf_and_reciprocity():
    w = rough.direction(0)
    assert rough.brdf(w, w, 0.25) == pytest.approx(0.04 / (4 * np.pi * 0.25**2))
    wi = rough.direction(67, 40)
    wo = [rough.direction(t, p) for t, p in [(12, 30), (45, 38), (85, 190), (89, 350)]]
    for alpha in (1e-4, 0.3, 1):
        a, b = rough.brdf(wi, wo, alpha), rough.brdf(wo, wi, alpha)
        np.testing.assert_allclose(a, b)
        assert np.all(a >= 0)
        np.testing.assert_array_equal(rough.brdf(wi, wo, alpha, 1.5, 1.5), 0)


def test_hemisphere_bounds_and_known_limit():
    for alpha in (0.005, 0.2, 1):
        for theta in (0, 30, 60, 89.999):
            for n in (0.7, 1.5):
                assert (
                    0 <= rough.reflectance(theta, alpha, 1, n, samples=64) <= 1 + 1e-12
                )
    # alpha=1, normal incidence and F approaching 1 gives integral of u/(1+u).
    assert rough.reflectance(0, 1, 1, 1e14, samples=256) == pytest.approx(
        1 - np.log(2), abs=3e-6
    )


@pytest.mark.parametrize(
    "bad", [[0, 0, 0], [0, 0, -1], [0, 0, 2], [0, 0], [0, 0, np.inf]]
)
def test_bad_direction(bad):
    with pytest.raises(ValueError):
        rough.brdf(bad, [0, 0, 1], 0.5)


@pytest.mark.parametrize(
    "args", [(90, 0.5), (0, 0), (0, 1.1), (0, 0.5, -1), (0, 0.5, 1, np.nan)]
)
def test_bad_parameters(args):
    with pytest.raises(ValueError):
        rough.reflectance(*args)
