import math

import numpy as np
import pytest

from opticslab import volume


@pytest.mark.parametrize("g", [-0.85, -0.1, 0, 1e-10, 0.6, 0.85])
def test_phase_integral_and_sampler_moments(g):
    c, w = np.polynomial.legendre.leggauss(128)
    prob = volume.phase(c, g) * w * 2 * np.pi
    samples = volume._deflection((np.arange(100000) + 0.5) / 100000, g)
    for k, target in enumerate((1, g, (1 + 2 * g**2) / 3)):
        assert prob @ c**k == pytest.approx(target, abs=1e-11)
        assert np.mean(samples**k) == pytest.approx(target, abs=1e-8)


def test_uniform_limits():
    ray = volume.uniform_path
    assert ray(0, 30, 10, 5, 50)["uncollided_w_m2_sr"] == 5
    assert ray(200, 0, 0, 5, 50)["uncollided_w_m2_sr"] == 15
    assert ray(200, 1e-18, 0, 5, 50)["emitted_w_m2_sr"] == pytest.approx(10)
    assert ray(1e6, 8, 2, 5, 50)["uncollided_w_m2_sr"] == 5
    assert ray(100, 10, 0, 2, 10)["uncollided_w_m2_sr"] == pytest.approx(
        1 + math.exp(-1)
    )
    with pytest.raises(ValueError):
        ray(1, 1, 1, 1, -1)


def test_open_faces_and_zero_thickness():
    s = volume.slab(0, 100, 200, incident_w_m2=2, emission_w_m3=7)
    assert s["incident"]["flux_w_m2"]["back"] == 2
    assert s["emitted"] is None
    s = volume.slab(5, 0, 0, incident_w_m2=0, emission_w_m3=200)
    assert s["incident"] is None
    assert s["emitted"]["launched_w_m2"] == 1
    assert s["emitted"]["unscattered_escape_fraction"] == 1
    assert s["emitted"]["fraction"]["front"] == pytest.approx(0.5, abs=0.01)


def test_pure_absorption_oblique_beam_and_isotropic_emitter():
    s = volume.slab(100, 10, 0, cosine_in=0.5, emission_w_m3=10)
    assert s["exact_direct_back_w_m2"] == pytest.approx(np.exp(-2))
    assert s["incident"]["fraction"]["back"] == pytest.approx(np.exp(-2), abs=0.007)
    assert s["incident"]["counts"]["front"] == 0
    # Integrate over the emitting depth analytically, then quadrature over angle.
    mu = (np.arange(4096) + 0.5) / 4096
    half = 0.5 * np.mean(mu * (1 - np.exp(-1 / mu)))
    for face in ("front", "back"):
        assert s["emitted"]["flux_w_m2"][face] == pytest.approx(half, abs=0.006)


@pytest.mark.parametrize("limit", [0, 1, 32, 256])
def test_counts_preserve_unresolved_and_angular_totals(limit):
    s = volume.slab(
        10, 0, 200, g=-0.4, max_scatter=limit, emission_w_m3=100, paths=8192
    )
    for name in ("incident", "emitted"):
        row = s[name]
        assert sum(row["counts"].values()) == 8192
        assert row["counts"]["absorbed"] == 0
        for face in ("front", "back"):
            assert sum(row[f"{face}_counts_by_mu"]) == row["counts"][face]
        if limit == 0:
            assert (
                row["fraction"]["unresolved"] == 1 - row["unscattered_escape_fraction"]
            )
        if limit == 256:
            assert row["counts"]["unresolved"] == 0


def test_replay_and_anisotropy():
    def run(g, emission=0):
        return volume.slab(
            10, 0, 300, g=g, paths=16384, seed=982, emission_w_m3=emission
        )["incident"]

    assert run(0.7) == run(0.7, 12)
    assert (
        run(0.7)["fraction"]["back"]
        > run(0)["fraction"]["back"]
        > run(-0.7)["fraction"]["back"]
    )
    thick = volume.slab(1000, 0, 1e4, max_scatter=1)
    assert thick["incident"]["fraction"]["unresolved"] > 0.5


@pytest.mark.parametrize(
    "params",
    [
        {"g": 1},
        {"g": -1},
        {"g": np.nan},
        {"max_scatter": -1},
        {"seed": -1},
        {"paths": 1},
        {"bins": 0},
        {"cosine_in": 0},
        {"emission_w_m3": -1},
    ],
)
def test_invalid(params):
    with pytest.raises(ValueError):
        volume.slab(3, 0, 1, **params)
    with pytest.raises(ValueError):
        volume.phase(1.1, 0)


def test_zero_counts_have_finite_sampling_uncertainty():
    sample = volume.slab(10, 0, 0, paths=100)["incident"]
    bounds = sample["fraction_wilson95"]
    assert bounds["front"] == pytest.approx([0, 0.0369935], abs=1e-7)
    assert bounds["back"] == pytest.approx([0.9630065, 1], abs=1e-7)
