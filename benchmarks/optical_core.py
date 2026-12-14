"""Numerical cross-checks for the empirical scenarios. No fitting to measurements."""

import json
import math

import numpy as np

from opticslab.jobs import simulate
from opticslab.validation import objective, slits


def spherical_reference(data, height, source):
    """Independent 2D circle intersections and signed Snell angles in radians."""
    x, z = height, 0.0
    theta = math.atan(height / source)
    index = 1.0
    vertex = 0.0
    for radius, gap, n in zip(
        data["radii_mm"], [0, *data["spacings_mm"]], [*data["indices"], 1], strict=True
    ):
        vertex += gap
        # The input point lies on the vertex plane. Pick the vertex-side
        # root, including the small positive sag of the first surface.
        xc, zc = x, z - vertex - radius
        sx, sz = math.sin(theta), math.cos(theta)
        along = xc * sx + zc * sz
        cross = xc * sz - zc * sx
        length = -along - math.copysign(math.sqrt(radius**2 - cross**2), radius)
        x, z = x + length * sx, z + length * sz
        normal = -math.asin(x / radius)
        theta = normal + math.asin(index / n * math.sin(theta - normal))
        index = n
    slope = math.tan(theta)
    return x + (vertex - z) * slope, slope


def check_lens(case):
    data = case["source"]
    h = np.linspace(0.0001, 35.0, 73)
    residual = []
    for source in [np.inf, case["object_distance_mm"]]:
        x, s, w = objective.rays(data, h, source)
        assert np.all((w > 0) & (w <= 1))
        expected = np.array([spherical_reference(data, u, source) for u in h])
        residual.extend(abs(np.column_stack([x, s]) - expected))
    dx, ds = np.max(residual, axis=0)
    assert dx < 1e-10 and ds < 1e-12
    # Compare phase-bin integration with explicit azimuthal ray sampling.
    r = 35 * np.sqrt((np.arange(512) + 0.5) / 512)
    distance = case["object_distance_mm"]
    x, s, w = objective.rays(data, r, distance)
    w /= (1 + (r / distance) ** 2) ** 2
    spot = x + case["bench"]["focus_from_last_mm"] * s
    phi = (np.arange(4096) + 0.5) * np.pi / 4096
    fraction = ((spot[:, None] * np.cos(phi)) / case["period_mm"]) % 1
    counts = np.bincount(
        (256 * fraction.ravel()).astype(int) % 256,
        weights=np.repeat(w, len(phi)),
        minlength=256,
    )
    sums = np.array([np.roll(counts, i)[:128].sum() for i in range(256)])
    contrast = float(np.ptp(sums) / (sums.max() + sums.min()))
    delta = abs(contrast - case["bench"]["modulation"])
    assert delta < 0.001
    return dict(
        max_last_plane_mm=float(dx), max_slope=float(ds), direct_square_error=delta
    )


def check_slits(case):
    data = case["source"]
    baseline = slits.features(data, 2, 262.144)
    fitted = slits.features(data, 2, 524.288)
    fine = slits.features(data, 1, 524.288)

    def drift(first, second):
        return max(
            abs(first[key][i] - second[key][i])
            for key in ["maxima", "minima"]
            for i in first[key]
        )

    extent = drift(baseline, fitted)
    pitch = drift(fitted, fine)
    # Closed-form first envelope null as an independent units/scale guard.
    first = data["distance_mm"] * data["wavelength_nm"] * 0.001 / data["width_um"]
    assert abs(first - fine["minima"][1]) < 1e-5
    assert max(extent, pitch) < 0.001 and fine["flux_error"] < 1e-12
    return dict(double_extent_mm=extent, half_pitch_mm=pitch)


def check_glass(case):
    stack = max(abs(r["bare_stack"] - r["predicted"]) for r in case["rows"])
    z = max(abs(r["packet_z"]) for r in case["rows"])
    assert stack < 1e-12
    assert z < 5
    return dict(max_bare_stack_delta=stack, max_packet_standard_errors=z)


def run():
    output = simulate(dict(operation="optical_validation"))
    cases = output["cases"]
    return dict(
        data_sha256=output["data_sha256"],
        numerical=dict(
            glass=check_glass(cases["glass"]),
            slits=check_slits(cases["slits"]),
            objective=check_lens(cases["objective"]),
        ),
        empirical=dict(
            glass=cases["glass"]["held_out"],
            minima=cases["slits"]["minima"]["held_out"],
            maxima=cases["slits"]["maxima"]["held_out"],
            conditional_modulation_error=cases["objective"]["residual"],
            wave_modulation_error=cases["objective"]["wave"]["full_aperture"][
                "residual"
            ],
            fwhm_um=cases["point_spread"]["fwhm_um"]["held_out"],
            mtf=cases["point_spread"]["mtf"]["held_out"],
            star=cases["star"]["contrast"]["held_out"],
        ),
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
