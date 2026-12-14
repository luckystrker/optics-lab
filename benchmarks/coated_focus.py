"""Cross-check a zoned pupil with disk overlaps and a single-film Airy sum."""

import json
import math
from pathlib import Path

import numpy as np

from opticslab.films import silica
from opticslab.jobs import simulate


def overlap(a, b, d):
    """Intersection area of disks with radii a and b separated by d."""
    if d >= a + b:
        return 0.0
    if d <= abs(a - b):
        return math.pi * min(a, b) ** 2
    x = (a * a - b * b + d * d) / (2 * d)
    return (
        a * a * math.acos(x / a)
        + b * b * math.acos((d - x) / b)
        - d * math.sqrt(a * a - x * x)
    )


def reference(request):
    """Matched focus for a silica disk and clear annulus in air."""
    zone, annulus = request["zones"]
    (film,) = zone["layers"]
    if (
        film["material"]["kind"] != "silica"
        or annulus["layers"]
        or annulus["outer_radius"] != 1
    ):
        raise ValueError("Expected one silica disk and a clear annulus")
    radius = request["pupil_mm"] / 2
    core = radius * zone["outer_radius"]
    area = math.pi * radius**2
    total = peak = peak_weight = 0.0
    numerator = np.zeros(len(request["cycles_per_mrad"]))
    for band in request["bands"]:
        w, power = band["wavelength_nm"], band["weight"]
        n = silica(w)
        reflectance = ((n - 1) / (n + 1)) ** 2
        air_phase = 2 * np.pi * film["thickness_nm"] / w
        # Sum the internal round trips analytically at normal incidence.
        t = (
            (1 - reflectance)
            * np.exp(1j * (n - 1) * air_phase)
            / (1 - reflectance * np.exp(2j * n * air_phase))
        )
        delta = t - 1
        total += power * (area + (abs(t) ** 2 - 1) * math.pi * core**2)
        peak += power / w**2 * abs(1 + delta * (core / radius) ** 2) ** 2
        peak_weight += power / w**2
        for i, f in enumerate(request["cycles_per_mrad"]):
            d = f * w / 1000
            numerator[i] += power * (
                overlap(radius, radius, d)
                + abs(delta) ** 2 * overlap(core, core, d)
                + 2 * delta.real * overlap(core, radius, d)
            )
    return {
        "throughput": float(
            total / (area * sum(b["weight"] for b in request["bands"]))
        ),
        "axial": float(peak / peak_weight),
        "mtf": (abs(numerator) / total).tolist(),
    }


def compare():
    path = Path(__file__).resolve().parents[1] / "examples/wave_focus.json"
    job = json.loads(path.read_text())
    job["focus_dpt"] = [1000 / job["distance_mm"]]
    expected = reference(job)
    rows = []
    for n in (64, 128, 256, 512):
        result = simulate(job | {"samples": n})
        row = result["samples"][0]
        errors = {
            "throughput": abs(result["throughput"] - expected["throughput"]),
            "axial": abs(row["relative_axial_intensity"] - expected["axial"]),
            "mtf": float(np.max(abs(np.subtract(row["wave_mtf"], expected["mtf"])))),
        }
        rows.append({"grid": n, "absolute_errors": errors})
    clear = simulate({k: v for k, v in job.items() if k != "zones"} | {"samples": 512})
    return {
        "cycles_per_mrad": job["cycles_per_mrad"],
        "analytic": expected,
        "clear_mtf_512": clear["samples"][0]["wave_mtf"],
        "checks": rows,
    }


if __name__ == "__main__":
    report = compare()
    print(json.dumps(report, indent=2, allow_nan=False))
    if max(report["checks"][-1]["absolute_errors"].values()) > 5e-4:
        raise SystemExit(1)
