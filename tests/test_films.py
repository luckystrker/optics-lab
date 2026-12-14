import math

import numpy as np
import pytest
from pydantic import ValidationError

from opticslab import polarization
from opticslab.films import Dispersion, Layer, silica, stack
from opticslab.jobs import simulate


def test_silica_and_linear_table():
    assert silica(632.8) == pytest.approx(1.457018, abs=1e-6)
    table = Dispersion((400, 600), (1.6 + 0.1j, 1.4 + 0.3j))
    assert table(500) == pytest.approx(1.5 + 0.2j)
    assert table(400) == 1.6 + 0.1j
    assert Layer(table, 10).at(600) == 1.4 + 0.3j
    for f, w in [(table, 399), (table, 601), (silica, 209), (silica, 3711)]:
        with pytest.raises(ValueError):
            f(w)


@pytest.mark.parametrize("theta", [-60, 0, 45, 75])
@pytest.mark.parametrize("n1,n2", [(1, 1.5), (1.5, 1), (1.3, 1.3)])
def test_empty_and_zero_thickness_reduce_to_interface(theta, n1, n2):
    ref = polarization.split([1, 1], n1, n2, math.sin(math.radians(theta)))
    for layers in ([], [Layer(2 + 0.1j, 0)]):
        result = stack(layers, 532, theta, n_in=n1, n_out=n2)
        np.testing.assert_allclose([r.r for r in result], ref.reflected, atol=1e-14)
        np.testing.assert_allclose([r.t for r in result], ref.transmitted, atol=1e-14)
        for r in result:
            assert len(r.absorption_by_layer) == len(layers)
            assert r.A < 1e-14


def test_quarter_wave_and_half_wave():
    for r in stack([Layer(1.5, 100)], 600, n_out=2.25):
        assert r.R < 1e-28
        assert r.t == pytest.approx(1j)
    for r in stack([Layer(1.5, 200)], 600, n_out=2.25):
        assert r.R == pytest.approx((1.25 / 3.25) ** 2)
        assert r.t.real < 0


def test_frustrated_total_internal_reflection_and_critical_limit():
    def gap(d, n=1):
        return stack([Layer(n, d)], 500, 60, n_in=1.5, n_out=1.5)

    for a, b, c in zip(gap(10), gap(100), gap(10000), strict=True):
        assert 1 > a.T > b.T > c.T >= 0
        assert c.T < 1e-40
        assert b.R + b.T == pytest.approx(1)
    critical = 1.5 * math.sin(math.radians(60))
    for sign in (-1, 1):
        for a, b in zip(
            gap(100, critical), gap(100, critical + sign * 1e-10), strict=True
        ):
            assert a.t == pytest.approx(b.t, abs=1e-8)


def test_absorption_in_layers_and_thick_limit():
    layers = [Layer(1.1 + 0.05j, 100), Layer(1.4, 80), Layer(1.4 + 0.2j, 300)]
    for r in stack(layers, 550, 48, n_out=1.6):
        a, b, c = r.absorption_by_layer
        assert a > 0 and b < 1e-13 and c > 0
        assert a + b + c == pytest.approx(r.A, abs=1e-13)
        assert r.R + r.T + a + b + c == pytest.approx(1)
    n = 2 + 3j
    for r in stack([Layer(n, 1e8)], 500):
        assert r.R == pytest.approx(abs((1 - n) / (1 + n)) ** 2)
        assert r.T == 0
        assert r.A == pytest.approx(1 - r.R)


def test_reciprocity_and_splitting_a_uniform_layer():
    angle = 37.0
    reverse = np.rad2deg(np.arcsin(np.sin(np.deg2rad(angle)) / 1.4))
    a = 1.6 + 0.07j
    layers = [Layer(a, 70), Layer(1.2, 80)]
    left = stack(layers, 540, angle, n_out=1.4)
    right = stack(layers[::-1], 540, reverse, n_in=1.4)
    split = stack([Layer(a, 30), Layer(a, 40), layers[-1]], 540, angle, n_out=1.4)
    for forward, r, s in zip(left, right, split, strict=True):
        assert forward.t == pytest.approx(r.t)
        assert forward.t == pytest.approx(s.t)
        assert forward.absorption_by_layer[0] == pytest.approx(
            sum(s.absorption_by_layer[:2])
        )


def test_table_json_and_validation():
    material = dict(kind="table", wavelength_nm=[450, 650], n=[1.6, 1.4], k=[0, 0.2])
    req = dict(
        operation="coating",
        layers=[dict(thickness_nm=90, material=material)],
        angles_deg=[0, 55],
        wavelength_nm=[550],
        n_in=1,
        n_out=1.5,
    )
    result = simulate(req)["samples"][1]
    expected = stack([Layer(1.5 + 0.1j, 90)], 550, 55, n_out=1.5)
    assert result["unpolarized"]["A"] == pytest.approx(sum(r.A for r in expected) / 2)
    assert result["p"]["absorption_by_layer"][0] == pytest.approx(expected[1].A)
    for patch in (
        {"k": [0]},
        {"k": [0, -1]},
        {"wavelength_nm": [600, 650]},
        {"wavelength_nm": [650, 450]},
    ):
        with pytest.raises(ValidationError):
            simulate(
                req | {"layers": [dict(thickness_nm=90, material=material | patch)]}
            )
    for n in (1 - 0.1j, -1, np.nan):
        with pytest.raises(ValueError):
            Layer(n, 1)


def test_rounded_critical_angle_matches_the_single_interface():
    for index, sine in [(1.6, 0.625), (1.5, 2 / 3)]:
        angle = math.degrees(math.asin(sine))
        actual = math.sin(math.radians(angle))
        ref = polarization.split([1, 1], index, 1, actual)
        responses = stack([], 500, angle, n_in=index)
        np.testing.assert_allclose(
            [r.r for r in responses], ref.reflected, atol=1e-14, rtol=0
        )
        np.testing.assert_allclose(
            [r.t for r in responses], ref.transmitted, atol=1e-14, rtol=0
        )
