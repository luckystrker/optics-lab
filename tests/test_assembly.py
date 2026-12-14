import json
from pathlib import Path

import numpy as np
import pytest

from opticslab import microsurface, packet, rough
from opticslab.asphere import LensShape, sag
from opticslab.geometry3d import frame
from opticslab.jobs import Lens, LensFace, simulate


def example(name="doublet"):
    return json.loads(
        (Path(__file__).parents[1] / f"examples/assemblies/{name}.json").read_text()
    )


@pytest.mark.parametrize("conic", [-3, -1, 0, 1])
def test_sag_and_derivative(conic):
    face = LensFace(
        z_mm=2,
        curvature_per_mm=0.1,
        conic=conic,
        a4_per_mm3=0.0001,
        a6_per_mm5=-2e-6,
        a8_per_mm7=1e-8,
    )
    r = np.linspace(0.1, 3, 33)
    q = r**2
    z, s = sag(face, q)
    ref = z - 2 - 0.0001 * q**2 + 2e-6 * q**3 - 1e-8 * q**4
    np.testing.assert_allclose(q, 20 * ref - (1 + conic) * ref**2)
    diff = (sag(face, (r + 1e-5) ** 2)[0] - sag(face, (r - 1e-5) ** 2)[0]) / 2e-5
    np.testing.assert_allclose(r * s, diff, atol=1e-9)


def test_two_roots_concave_reentry_and_barrel():
    lens = example()["elements"][0]
    lens.update(
        faces=[dict(z_mm=-1, curvature_per_mm=-0.2, conic=-1), dict(z_mm=2)],
        indices=[1.5],
    )
    s = LensShape(Lens.model_validate(lens))
    d = np.array([[1.0, 0, 0]])
    # Start on the concave face at x=-2, directed through air to x=+2.
    assert s.distance([[-2.0, 0, -1.4]], d, False)[0] == pytest.approx(4.0)
    assert s.distance([[0.0, 0, -1.4]], d, False)[0] == pytest.approx(2.0)
    assert s.distance([[0.0, 0, 0]], d, True)[0] == pytest.approx(4.0)
    assert np.isinf(s.distance([[0.0, 0, -4]], d, False)[0])


def test_lens_rotation_and_reverse():
    job = example()
    job.update(paths=512)
    data = simulate(job)
    assert data["sources"]["probe"]["events"]["doublet"]["refracted"] > 0
    assert data["power_w"]["geometry_unresolved"] == 0
    rot = frame([1, -3, 7], [1, 1, 1])
    for obj in [*job["elements"], *job["beams"]]:
        obj["x_axis"] = rot[0].tolist()
        obj["normal"] = rot[2].tolist()
        obj["center_mm"] = (obj["center_mm"] @ rot + [8, -3, 4]).tolist()
    moved = simulate(job)
    assert data["power_w"] == moved["power_w"]
    assert data["detectors"] == moved["detectors"]
    job = example()
    job["beams"][0].update(center_mm=[0, 0, 10], normal=[0, 0, -1], radius_mm=0)
    job["elements"][1]["center_mm"] = [0, 0, -10]
    out = simulate(job)
    assert out["routes"]["joined"]["power_w"] > 0.88


def test_barrel_and_missed_beam():
    job = example()
    job.update(paths=128)
    job["beams"][0].update(center_mm=[-10, 0, 0], normal=[1, 0, 0], radius_mm=0)
    assert simulate(job)["power_w"]["barrel_absorbed"] == 1
    job["beams"][0].update(center_mm=[-10, 0, -5])
    assert simulate(job)["power_w"]["escaped"] == 1


@pytest.mark.parametrize("bad", ["size", "count", "crossing", "inflection", "film"])
def test_profile_domain(bad):
    job = example()
    lens = job["elements"][0]
    if bad == "size":
        lens["faces"][1]["curvature_per_mm"] = 0.25
    elif bad == "count":
        lens["indices"].pop()
    elif bad == "crossing":
        lens["faces"][1]["z_mm"] = -1.98
    elif bad == "inflection":
        lens["faces"][0]["a4_per_mm3"] = -0.01
    else:
        lens["faces"][0].update(
            rough_alpha=0.1,
            layers=[dict(thickness_nm=90, material=dict(kind="silica"))],
        )
    with pytest.raises(ValueError):
        simulate(job)


def test_rough_volume_conservation_replay_and_limits():
    job = example("rough_window")
    job["paths"] = 4096
    out = simulate(job)
    assert out == simulate(job)
    assert out["power_w"]["facet_limit"] == out["power_w"]["geometry_unresolved"] == 0
    assert out["sources"]["probe"]["events"]["window"]["multiple_hits"] > 0
    assert out["power_w"]["rough_untracked"] == 0
    assert out["detectors"]["back"]["power_w"] > 0.7
    assert out["detectors"]["front"]["power_w"] > 0.05
    limited = simulate(job | dict(max_facet_hits=1))
    assert limited["power_w"]["facet_limit"] > 0
    assert limited["power_w"]["bulk_absorbed"] == 0
    assert abs(limited["ledger_residual_w"]) < 1e-14
    job["elements"][0]["n"] = 1
    assert simulate(job)["detectors"]["back"]["power_w"] == 1


def test_lens_with_rough_internal_join():
    job = example()
    job["paths"] = 1024
    job["elements"][0]["faces"][1]["rough_alpha"] = 0.3
    result = simulate(job)
    assert result["power_w"]["geometry_unresolved"] == 0
    assert result["sources"]["probe"]["events"]["doublet"]["facet_hits"] > 700


@pytest.mark.parametrize(
    "angle,n1,n2,alpha",
    [
        (0, 1.0, 1.5, 0.4),
        (65, 1.5, 1.0, 0.6),
        (85, 1.0, 1.5, 0.8),
        (60, 1.5, 1.0, 1e-5),
    ],
)
def test_walk_side_field_and_single_return(angle, n1, n2, alpha):
    size = 16384
    d = np.tile(-rough.direction(angle), (size, 1))
    rng = np.random.default_rng(16)
    e = packet.unpolarized(d, rng)
    y, v, t, count, incomplete = microsurface.walk(
        d, e, np.tile([0.0, 0.0, 1.0], (size, 1)), n1, n2, alpha, 128, rng
    )
    assert not incomplete.any()
    np.testing.assert_array_equal(t, y[:, 2] < 0)
    np.testing.assert_allclose(np.linalg.norm(v, axis=1), 1)
    np.testing.assert_allclose((y * v).sum(axis=1), 0, atol=1e-12)
    expected = rough.reflectance(angle, alpha, n1, n2, samples=256)
    assert np.mean((count == 1) & ~t) == pytest.approx(expected, abs=0.015)
