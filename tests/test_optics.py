from fractions import Fraction

import numpy as np
import pytest

from opticslab.eye import point, pupil, refocus, stereo_point
from opticslab.interface import boundary, reflect
from opticslab.photometry import detector_interval, incoherent_plate, plate, xyz
from opticslab.scene import Solid, unit
from opticslab.transport import aperture, ideal_mask, trace, transfer


def test_round_trip():
    for s in np.linspace(-0.9, 0.9, 31):
        a = boundary(1, 1.4, s)
        b = boundary(1.4, 1, a.sine)
        np.testing.assert_allclose([s, a.ts, a.tp], [b.sine, b.ts, b.tp], atol=1e-14)
    v = unit([1.0, 2.0, -3.0])
    n = unit([0.0, -1.0, 2.0])
    np.testing.assert_allclose(reflect(reflect(v, n), n), v)


def test_critical():
    assert boundary(2, 1, 0.5).branch == "critical"
    assert boundary(2, 1, np.nextafter(0.5, 0)).branch == "forward"
    assert boundary(2, 1, np.nextafter(0.5, 1)).branch == "tir"
    assert boundary(1, 1, 1).branch == "grazing"
    assert boundary(1.5, 1, 2 / 3).cosine > 0
    assert boundary(1.6, 1, 0.625).branch == "tir"


def test_power_and_brewster():
    theta = np.arctan(1.4)
    t = boundary(1, 1.4, np.sin(theta))
    assert t.tp == pytest.approx(1)
    direct, front, internal = plate([1.0, 1.4], np.rad2deg(theta))
    np.testing.assert_allclose(direct + front + internal, 1)
    assert direct[1] == pytest.approx((1 + t.ts**2) / 2)
    assert direct[1] > ((1 + t.ts) / 2) ** 2


def test_stop_roundoff():
    eye = [-1.0, 0.0, 12.0]
    x = 1 / 3
    points = [[u, 0, 4.0] for u in [np.nextafter(x, 0), x, np.nextafter(x, 1)]]
    expected = [abs((12 * Fraction(float(p[0])) + 4) / 8) <= 1 for p in points]
    assert expected == [True, True, False]
    assert aperture(eye, points, [2, 3]).tolist() == expected
    assert not aperture([0, 0, -1], points, [2, 3]).any()


def test_neutral_filter():
    b = np.array([[0, 0, 0], [1, 0.2, 0], [1, 1, 1]])
    r = np.array([[1, 0.5, 0], [0.4, 0.1, 0.3], [0.2, 0, 1]])
    t, absorbed, extra = ideal_mask(b, r)
    np.testing.assert_allclose(t[:, 0], [1, 0.4, 0])
    np.testing.assert_allclose(transfer(b, extra, t), r)
    np.testing.assert_allclose(transfer(b, 0, t) + absorbed, b)


def test_disk():
    samples, w = pupil(3, 10, 40)
    assert np.sum(w) == pytest.approx(1)
    _, rms, mtf = point(samples, w, 1000, 1.5, [0, 0.1])
    assert rms == pytest.approx(3 * 0.5 / (2 * np.sqrt(2)))
    assert mtf[0] == pytest.approx(1)
    _, depth = stereo_point(60, 300, 450)
    assert depth == pytest.approx(300)


def test_shadow_and_refocus():
    wall = Solid("wall", (-5, 5, -5), (5, 6, 5), (0.7,) * 3)
    blocker = Solid("blocker", (-3, 2, -1), (-1, 4, 1), (0.1,) * 3)
    eye = np.array([0.0, 0.0, 0.0])
    obj = [wall, blocker]
    direction = unit([[0, 1, 0]])
    lamp = [-1, -1, 0]
    hit = trace(obj, eye, direction, lamp)
    assert hit.shadow[0] and hit.depth[0] == pytest.approx(5.0)
    rgb = refocus(
        obj,
        lamp,
        [0, 0, 0],
        eye,
        np.array([[0.0, 0.0]]),
        np.zeros((1, 2)),
        np.ones(1),
        1,
    )
    np.testing.assert_allclose(rgb, hit.rgb)


def test_calibration():
    ref = dict(
        id="a",
        angle_deg=0,
        raw_dn=55,
        dark_dn=5,
        net_error_dn=1,
        exposure_ms=1,
        saturation_dn=255,
        reference_cd_m2=10,
        reference_error_cd_m2=0.1,
    )
    reading = ref | dict(id="b", raw_dn=105)
    lo, hi = detector_interval(ref, reading)
    assert lo < 20 < hi
    with pytest.raises(ValueError):
        detector_interval(ref, ref)
    with pytest.raises(ValueError):
        xyz([520, 540], np.zeros((2, 3)), [0, -1])


def test_callable_environment_and_unit_ray_contract():
    origins = np.array([[0.0, 0.0, 0.0], [1, 0, 0], [2, 0, 0]])
    directions = np.array([[0.0, 2.0, 0.0], [0, 0, 2], [0, 0, -1]])
    solid = Solid("tile", (-1, 1, -1), (1, 2, 1), (0.4,) * 3)

    def sky(o, d):
        assert o.shape == d.shape == (3, 3)
        return np.column_stack((o[:, 0], d[:, 2] + 1, np.zeros(3)))

    frame = trace([solid], origins, directions, [0, -1, 0], sky)
    np.testing.assert_allclose(frame.rgb, [[0.46] * 3, [1, 2, 0], [2, 0, 0]])
    with pytest.raises(ValueError):
        trace([], origins, directions, [1, 0, 0], sky, unit_rays=True)
    with pytest.raises(ValueError):
        trace([], origins, directions, [1, 0, 0], lambda _o, _d: [1, -1, 0])
    with pytest.raises(ValueError):
        trace([], origins, directions, [1, 0, 0], lambda _o, _d: [1, 0, np.nan])


def test_environment_refocus_uses_each_pupil_origin():
    xy, w = pupil(3, 5, 16)

    def background(origins, directions):
        return origins**2

    image = refocus([], [0, 1, 0], background, np.zeros(3), np.zeros((2, 2)), xy, w, 2)
    np.testing.assert_allclose(image, [[9 / 16, 0, 9 / 16]] * 2, atol=1e-14)
    flat = refocus(
        [], [0, 1, 0], background, np.zeros(3), np.zeros((2, 2)), xy, w, 2, screen=300
    )
    np.testing.assert_allclose(flat, 0)


@pytest.mark.parametrize("angle", [0.0, 37.0, 65.0, -75.0])
def test_incoherent_total_by_roundtrips(angle):
    n = [1.0, 1.5, 2.4]
    t, r = incoherent_plate(n, angle)
    np.testing.assert_allclose(t + r, 1.0)
    for index, value in zip(n, t, strict=True):
        ray = boundary(1.0, index, np.sin(np.deg2rad(angle)))
        power = np.array([ray.ts, ray.tp])
        expected = sum(power**2 * (1 - power) ** (2 * i) for i in range(128))
        assert value == pytest.approx(expected.mean(), abs=1e-14)
    direct, _, _ = plate(n, angle)
    assert t[0] == 1.0 and np.all(t[1:] > direct[1:])


@pytest.mark.parametrize("n", [[1.0, np.nan], [np.inf], [0.9], []])
def test_incoherent_requires_transparent_glass(n):
    with pytest.raises(ValueError):
        incoherent_plate(n, 0.0)
