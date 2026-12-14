import numpy as np
import pytest
from pydantic import ValidationError

from opticslab.interface import boundary
from opticslab.jobs import simulate
from opticslab.polarization import element, split, stokes


def test_malus_and_half_wave():
    for deg in np.arange(0, 181, 5):
        e = element([1, 0], deg)
        assert stokes(e)[0] == pytest.approx(np.cos(np.deg2rad(deg)) ** 2)
    np.testing.assert_allclose(element([1, 0], 45, 180), [0, 1], atol=1e-14)
    np.testing.assert_allclose(element([1, 0], 90), [0, 0], atol=1e-14)


def test_quarter_wave_and_round_trip():
    e = element([1, 0], 45, 90)
    np.testing.assert_allclose(stokes(e), [1, 0, 0, -1], atol=1e-14)
    np.testing.assert_allclose(element(e, 45, -90), [1, 0], atol=1e-14)
    np.testing.assert_allclose(stokes(e * np.exp(1j * 0.3)), stokes(e), atol=1e-14)


def test_brewster_and_normal_signs():
    assert abs(split([0, 1], 1, 1.5, np.sin(np.arctan(1.5))).reflected[1]) < 1e-14
    np.testing.assert_allclose(split([1, 1], 1, 1.5, 0).reflected, [-0.2, 0.2])
    np.testing.assert_allclose(split([1, 1], 1, 1, 0.75).transmitted, [1, 1])


def test_tir_includes_relative_phase_and_critical_branch():
    r = split([1, 1], 1.5, 1, np.sin(np.pi / 4))
    assert r.branch == "tir"
    assert stokes(r.reflected)[0] == pytest.approx(2)
    assert abs(stokes(r.reflected)[3]) > 0.1
    np.testing.assert_array_equal(r.transmitted, [0, 0])
    assert split([1, 0], 2, 1, 0.5).branch == "critical"
    # The product rounds to one but its exact value exceeds one.
    assert split([1, 0], 1.6, 1, 0.625).reflected[0].imag < 0


def test_flux_balance_against_scalar_coefficients():
    v = np.array([0.4 - 0.2j, 0.3 + 0.8j])
    for n1, n2 in ((1.0, 1.5), (1.5, 1.0), (1.0, 1.0)):
        for s in np.linspace(-0.999, 0.999, 103):
            item = split(v, n1, n2, s)
            b = boundary(n1, n2, s)
            np.testing.assert_allclose(
                abs(item.transmitted) ** 2, abs(v) ** 2 * [b.ts, b.tp], atol=1e-14
            )
            np.testing.assert_allclose(
                abs(item.transmitted) ** 2 + abs(item.reflected) ** 2,
                abs(v) ** 2,
                atol=1e-14,
            )
            i, q, u, w = stokes(item.reflected)
            assert i * i == pytest.approx(q * q + u * u + w * w, abs=1e-14)


def test_branch_selection_and_invalid_inputs():
    surface = dict(
        kind="interface", n_in=1.5, n_out=1, angle_deg=50, follow="reflected"
    )
    req = dict(operation="polarization", field_real=[1, 0], elements=[surface])
    assert simulate(req)["output"]["stokes"][0] == pytest.approx(1)
    surface["follow"] = "transmitted"
    assert simulate(req)["output"]["stokes"][0] == 0
    surface["angle_deg"] = 90
    with pytest.raises(ValidationError):
        simulate(req)
    with pytest.raises(ValueError):
        split([0, 1], 1, 1, 1)
    with pytest.raises(ValueError):
        element([1], 0)
