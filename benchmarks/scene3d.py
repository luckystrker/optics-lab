"""Numerical, single-band controls for the forward 3D packet solver."""

import json
from pathlib import Path

import numpy as np
from scattering import ordinates

from opticslab import rough
from opticslab.jobs import simulate

BEAM = dict(name="beam", center_mm=[0, 0, 0], normal=[0, 0, 1], power_w=1)
SCREEN = dict(
    kind="detector",
    name="rear",
    center_mm=[0, 0, 20],
    normal=[0, 0, 1],
    size_mm=[1e6, 1e6],
    pixels_xy=[1, 1],
)
FRONT = SCREEN | dict(center_mm=[0, 0, -1], name="front")
BLOCK = dict(
    kind="block",
    name="glass",
    center_mm=[0, 0, 10],
    normal=[0, 0, 1],
    size_mm=[1e5, 1e5, 10],
)


def scene(*elements, paths=65536, **kw):
    job = (
        dict(
            operation="scene3d",
            beams=[BEAM],
            elements=list(elements),
            wavelength_nm=550,
            paths=paths,
            seed=60,
            max_events=128,
        )
        | kw
    )
    out = simulate(job)
    assert abs(out["ledger_residual_w"]) < 1e-12
    assert out["power_w"]["event_limit"] == out["power_w"]["geometry_unresolved"] == 0
    return out


def agreement(found, reference, paths):
    found, reference = np.asarray(found), np.asarray(reference)
    errors = abs(found - reference) / np.sqrt(reference * (1 - reference) / paths)
    assert errors.max() < 5, errors
    return dict(
        sample=found.tolist(),
        reference=reference.tolist(),
        max_sigma=float(errors.max()),
    )


def plane_parallel():
    # Normal incidence, sum every forward and reverse pass of the 10 mm plate.
    plate = BLOCK | dict(n=1.5, absorption_per_m=30)
    r = 0.04
    a = np.exp(-0.3)
    t = (1 - r) ** 2 * a / (1 - (r * a) ** 2)
    back = r + t * r * a
    result = scene(plate, FRONT, SCREEN)
    measured = [result["detectors"][k]["power_w"] for k in ("front", "rear")]
    return agreement(
        [*measured, result["power_w"]["bulk_absorbed"]], [back, t, 1 - back - t], 65536
    )


def scatter():
    reference = ordinates(48, 1.8, 5 / 6, 0.6)[0]
    result = scene(
        BLOCK | dict(absorption_per_m=30, scattering_per_m=150, g=0.6), FRONT, SCREEN
    )
    measured = [result["detectors"][k]["power_w"] for k in ("front", "rear")]
    return agreement([*measured, result["power_w"]["bulk_absorbed"]], reference, 65536)


def reflection():
    reference = rough.reflectance(45, 0.33, samples=256)
    fold = dict(
        kind="rough",
        name="reflector",
        normal=[1, 0, -1],
        center_mm=[0, 0, 10],
        size_mm=[4, 4],
        n_out=1.5,
        alpha=0.33,
    )
    # Also integrate over a finite detector at x = 10. Detector coordinates
    # are (y, z-10). Rotate into a local frame with incident azimuth zero.
    detector = SCREEN | dict(center_mm=[10, 0, 10], normal=[-1, 0, 0], size_mm=[12, 12])
    nodes, weights = np.polynomial.legendre.leggauss(64)
    y, z = np.meshgrid(nodes * 6, nodes * 6)
    r = np.sqrt(100 + y**2 + z**2)
    wo = (
        np.stack([-(10 + z) / np.sqrt(2), y, (10 - z) / np.sqrt(2)], axis=-1)
        / r[..., None]
    )
    integrand = rough.brdf(rough.direction(45), wo, 0.33) * wo[..., 2] * 10 / r**3
    sensor_ref = 36 * (weights @ integrand @ weights)
    result = scene(fold, detector)
    measured = result["sources"]["beam"]["events"]["reflector"]["reflected"] / 65536
    return agreement(
        [measured, result["power_w"]["detected"]], [reference, sensor_ref], 65536
    )


def ball():
    # Parallel rays at small heights. Linearized Snell at successive surfaces
    # maps height y to y/3 at exit and slope -y/6 for radius 4 and n=1.5.
    lens = dict(kind="sphere", name="ball", center_mm=[0, 0, 8], radius_mm=4, n=1.5)
    b = BEAM | dict(radius_mm=0.2)
    rows = []
    for z in (13, 14, 15):
        detector = SCREEN | dict(size_mm=[0.02, 0.02], center_mm=[0, 0, z])
        rows.append(scene(lens, detector, paths=8192, beams=[b])["power_w"]["detected"])
    assert rows[1] > 0.9 and max(rows[0], rows[2]) < 0.2, rows
    return dict(z_mm=[13, 14, 15], throughput=rows)


def combined():
    job = json.loads(
        (Path(__file__).resolve().parents[1] / "examples/scene3d.json").read_text()
    )
    out = simulate(job)
    assert abs(out["ledger_residual_w"]) < 1e-12
    assert out["power_w"]["geometry_unresolved"] == 0
    assert out["power_w"]["event_limit"] == 0
    total = out["detectors"]["sensor"]["power_w"]
    routed = {name: row["power_w"] for name, row in out["routes"].items()}
    assert 0 < routed["scattered"] < routed["folded"] < total
    assert out["sources"]["sample"]["launched_w"] == 0.00256
    return dict(total_w=total, filters_w=routed, outcomes_w=out["power_w"])


if __name__ == "__main__":
    print(
        json.dumps(
            dict(
                plate=plane_parallel(),
                scattering=scatter(),
                rough=reflection(),
                ball=ball(),
                example=combined(),
            ),
            indent=2,
        )
    )
