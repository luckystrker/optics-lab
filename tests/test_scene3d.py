import json
from pathlib import Path

import numpy as np
import pytest
from pydantic import ValidationError

from opticslab import packet, polarization
from opticslab.geometry3d import Shape, frame
from opticslab.jobs import simulate

ROOT = Path(__file__).resolve().parents[1]
BEAM = dict(name="b", center_mm=[0, 0, 0], normal=[0, 0, 1], power_w=1)
SENSOR = dict(
    kind="detector",
    name="s",
    normal=[0, 0, 1],
    center_mm=[0, 0, 20],
    size_mm=[10, 10],
    pixels_xy=[5, 5],
)
BLOCK = dict(
    kind="block", name="v", normal=[0, 0, 1], center_mm=[0, 0, 10], size_mm=[10, 10, 10]
)
BALL = dict(kind="sphere", name="v", center_mm=[0, 0, 10], radius_mm=5)
MIRROR = dict(
    kind="mirror", name="m", normal=[1, 0, -1], center_mm=[0, 0, 10], size_mm=[6, 6]
)


def run(*items, **kw):
    return simulate(
        dict(
            operation="scene3d",
            beams=[BEAM],
            elements=list(items),
            paths=512,
            wavelength_nm=500,
        )
        | kw
    )


def test_empty_air_and_multiple_sources():
    b = BEAM | dict(name="off", power_w=0.5, center_mm=[2, -2, 0])
    out = run(SENSOR, beams=[BEAM, b])
    image = out["detectors"]["s"]
    a = np.array(image["irradiance_w_m2"]) * image["pixel_area_m2"]
    assert a[2, 2] == pytest.approx(1)
    assert a[1, 3] == pytest.approx(0.5)
    assert a.sum() == pytest.approx(out["power_w"]["detected"])
    assert out["ledger_residual_w"] == 0


def test_order_independent_nearest_and_rotated_sensor():
    s = SENSOR | dict(normal=[-1, 0, 0], center_mm=[10, 0, 10])
    far = SENSOR | dict(name="far")
    out = run(far, s, MIRROR)
    assert out["detectors"]["s"]["power_w"] == 1
    assert out["detectors"]["far"]["power_w"] == 0
    assert out == run(MIRROR, s, far)


@pytest.mark.parametrize("kind", [BLOCK, BALL])
def test_open_and_opaque_limits(kind):
    assert run(kind, SENSOR)["power_w"]["detected"] == 1
    assert (
        run(kind | dict(absorption_per_m=1e6), SENSOR)["power_w"]["bulk_absorbed"] == 1
    )
    assert run(kind | dict(absorption_per_m=100), SENSOR, paths=16384)["power_w"][
        "detected"
    ] == pytest.approx(np.exp(-1), abs=0.015)


def test_source_volume_and_units():
    for obj, v in ((BLOCK, 1e-6), (BALL, 4 * np.pi / 3 * 0.005**3)):
        result = run(obj | dict(emission_w_m3=25), SENSOR, beams=[])
        assert result["launched_w"] == pytest.approx(25 * v)
        assert abs(result["ledger_residual_w"]) < 1e-18
        assert result["sources"]["v"]["events"]["v"]["exited"] == 512


def test_internal_reflection_limit_separate_from_loss():
    result = run(BLOCK | dict(n=2, emission_w_m3=1), SENSOR, beams=[], max_events=5)
    assert result["power_w"]["event_limit"] > 0
    assert result["power_w"]["bulk_absorbed"] == 0
    assert result["power_w"]["geometry_unresolved"] == 0
    assert sum(result["sources"]["v"]["counts"].values()) == 512


def test_trapped_between_mirrors():
    a = MIRROR | dict(normal=[0, 0, 1])
    b = a | dict(name="back", center_mm=[0, 0, -10])
    route = dict(
        name="twice", via=[dict(element="m", event="reflected")] * 2, detector="s"
    )
    out = run(a, b, SENSOR, max_events=8, routes=[route])
    assert out["power_w"]["event_limit"] == 1
    assert out["sources"]["b"]["events"]["m"]["reflected"] == 4 * 512


def test_absorbing_and_quarter_wave_coatings():
    def layer(n, k=0):
        return [
            dict(material=dict(kind="constant", n=n, k=k), thickness_nm=500 / (4 * n))
        ]

    ar = BLOCK | dict(n=2.25, layers=layer(1.5))
    assert run(ar, SENSOR)["power_w"]["detected"] == 1
    lossy = BLOCK | dict(n=1.5, layers=layer(1.7, 0.3))
    out = run(lossy, SENSOR)
    assert out["power_w"]["film_absorbed"] > 0
    assert out["power_w"]["bulk_absorbed"] == 0
    assert abs(out["ledger_residual_w"]) < 1e-15


def test_wave_plate_and_crossed_analyzers():
    polarizer = MIRROR | dict(kind="polarizer", normal=[0, 0, 1], x_axis=[0, 1, 0])
    plate = polarizer | dict(
        name="r",
        kind="retarder",
        retardance_deg=180,
        x_axis=[1, 1, 0],
        center_mm=[0, 0, 5],
    )
    beam = BEAM | dict(polarization=dict(field_real=[1, 0]))
    assert run(polarizer, SENSOR, beams=[beam])["power_w"]["polarizer_absorbed"] == 1
    assert run(plate, polarizer, SENSOR, beams=[beam])["power_w"]["detected"] == 1
    circular = plate | dict(retardance_deg=90)
    result = run(circular, polarizer, SENSOR, beams=[beam], paths=8192)
    assert result["power_w"]["detected"] == pytest.approx(0.5, abs=0.02)


@pytest.mark.parametrize(
    "n1,n2,sine",
    [
        (1, 1.5, 0),
        (1.5, 1, 0.6),
        (1.5, 1, 0.9),
        (2, 1, 0.5),
        (1.6, 1, 0.625),
        (1.5, 1, 2 / 3),
        (1, 1, 0.99),
    ],
)
def test_fresnel_matches_complex_reference(n1, n2, sine):
    c = np.sqrt(1 - sine**2)
    r, t, _ = packet._coefficients(np.array([c]), np.array([sine]), n1, n2, [], 500)
    pair = polarization.split([1, 1], n1, n2, sine)
    np.testing.assert_allclose(r[0], pair.reflected, atol=1e-12)
    np.testing.assert_allclose(t[0], pair.transmitted, atol=1e-12)


def test_refractive_steering_and_center_shift():
    # Plate normal +z, incident sine 0.6, internal sine 0.4.
    target = 0.75 * 10 + 10 * 0.4 / np.sqrt(1 - 0.4**2)
    b = BEAM | dict(normal=[0.6, 0, 0.8])
    plate = BLOCK | dict(n=1.5, size_mm=[40, 20, 10])
    s = SENSOR | dict(center_mm=[target, 0, 20], size_mm=[1e-4, 1e-4])
    result = run(plate, s, beams=[b], paths=4096)
    assert result["power_w"]["detected"] > 0.86
    assert result["power_w"]["geometry_unresolved"] == 0


def test_stop_and_inclusive_opening():
    stop = MIRROR | dict(kind="stop", normal=[0, 0, 1])
    assert run(stop, SENSOR)["power_w"]["stop_absorbed"] == 1
    beam = BEAM | dict(center_mm=[1, 0, 0])
    assert (
        run(stop | dict(opening_radius_mm=1), SENSOR, beams=[beam])["power_w"][
            "detected"
        ]
        == 1
    )
    assert (
        run(stop | dict(opening_radius_mm=0.99), SENSOR, beams=[beam])["power_w"][
            "stop_absorbed"
        ]
        == 1
    )


def test_tangent_and_ambiguous_corner():
    beam = BEAM | dict(center_mm=[5, 0, 0])
    assert (
        run(BALL | dict(absorption_per_m=1e6), SENSOR, beams=[beam])["power_w"][
            "detected"
        ]
        == 1
    )
    beam = BEAM | dict(center_mm=[-10, 0, 0], normal=[1, 0, 1])
    assert run(BLOCK, SENSOR, beams=[beam])["power_w"]["geometry_unresolved"] == 1


def test_route_filters_do_not_affect_sampling():
    sensor = SENSOR | dict(normal=[-1, 0, 0], center_mm=[10, 0, 10])
    step = dict(element="m", event="reflected")
    route = dict(name="bounce", via=[step], detector="s")
    repeated = route | dict(name="twice", via=[step, step])
    a = run(MIRROR, sensor, routes=[route, repeated])
    assert a["sources"]["b"]["route_counts"] == dict(bounce=512, twice=0)
    assert a["detectors"] == run(MIRROR, sensor)["detectors"]


def test_projected_partial_coherence():
    c = json.loads((ROOT / "examples/coherence.json").read_text())
    b = BEAM | dict(pattern=c)
    sensor = SENSOR | dict(
        pixels_xy=[8, 4], size_mm=[2, 2], center_mm=[-0.125, -0.25, 10]
    )
    result = run(sensor, beams=[b], paths=32768)
    image = result["detectors"]["s"]
    power = np.array(image["irradiance_w_m2"]) * image["pixel_area_m2"]
    np.testing.assert_allclose(
        power, np.array(simulate(c)["intensity"]) / 2, atol=0.005
    )
    c.update(covariance_real=[[0, 0], [0, 0]])
    with pytest.raises(ValueError, match="dark"):
        run(sensor, beams=[b])


def test_rotated_block_and_gap():
    q = frame([1, -3, 2], [0, 0, 1])
    block = Shape([0, 0, 0], q, [1, 2, 3])
    p = np.array([[0, 0, -7], [0, 1, 0]]) @ q
    d = np.array([[0, 0, 1], [0, 1, 0]]) @ q
    np.testing.assert_allclose(block.distance(p, d, np.array([False, True])), [4, 1])
    assert block.separated(Shape(6.1 * q[2], q, [1, 2, 3]))
    assert not block.separated(Shape(6 * q[2], q, [1, 2, 3]))


@pytest.mark.parametrize(
    "items,kwargs",
    [
        ([BLOCK], {}),
        ([BLOCK, SENSOR], dict(beams=[])),
        ([BLOCK, BALL | dict(name="ball"), SENSOR], {}),
        ([BLOCK, SENSOR | dict(center_mm=[0, 0, 15])], {}),
        ([SENSOR, SENSOR], {}),
        ([BLOCK, SENSOR], dict(beams=[BEAM | dict(center_mm=[0, 0, 5])])),
        ([SENSOR | dict(x_axis=[0, 0, 3])], {}),
        ([SENSOR], dict(paths=True)),
        ([SENSOR], dict(beams=[BEAM | dict(polarization=dict(field_real=[0, 0]))])),
        (
            [SENSOR],
            dict(
                routes=[
                    dict(
                        name="r",
                        detector="s",
                        via=[dict(element="s", event="reflected")],
                    )
                ]
            ),
        ),
        (
            [SENSOR],
            dict(
                routes=[
                    dict(
                        name="r",
                        detector="missing",
                        via=[dict(element="s", event="exited")],
                    )
                ]
            ),
        ),
        (
            [SENSOR],
            dict(
                beams=[
                    BEAM
                    | dict(
                        radius_mm=2,
                        pattern=json.loads(
                            (ROOT / "examples/coherence.json").read_text()
                        ),
                    )
                ]
            ),
        ),
    ],
)
def test_bad_layout(items, kwargs):
    with pytest.raises(ValidationError):
        run(*items, **kwargs)
