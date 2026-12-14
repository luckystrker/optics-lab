"""Positions from nominal slit geometry. Keep envelope minima separate from fringes."""

from collections import Counter

import numpy as np

from .. import wave


def extremum(x, intensity, target, half, maximum):
    ids = np.flatnonzero(abs(x - target) < half)
    if len(ids) < 3:
        raise ArithmeticError("Unresolved diffraction order")
    i = ids[np.argmax(intensity[ids]) if maximum else np.argmin(intensity[ids])]
    if i in (ids[0], ids[-1]):
        raise ArithmeticError("Order is outside the search window")
    left, center, right = intensity[i - 1 : i + 2]
    dx = (left - right) / (2 * (left - 2 * center + right))
    return float(x[i] + dx * (x[1] - x[0]))


def features(data, pitch, width_mm):
    # Two equal rows implement a field invariant along an infinite slit.
    n = round(width_mm * 1000 / pitch)
    x = (np.arange(n) - n // 2 + 0.5) * pitch
    half = data["width_um"] / 2
    sep = data["separation_um"]
    slit = np.abs(x) < half
    pair = np.abs(abs(x) - sep / 2) < half
    if slit.sum() * pitch != 2 * half or pair.sum() * pitch != 4 * half:
        raise ValueError("Aperture width does not fit the sampling grid")
    wavelength = data["wavelength_nm"]
    z = data["distance_mm"]
    period = wavelength * z * 1e-3 / sep
    envelope = wavelength * z * 1e-3 / data["width_um"]
    field = wave.propagate(np.tile(pair, (2, 1)), pitch, wavelength, z)
    intensity = abs(field.field[0]) ** 2
    maxima = {
        i: extremum(x / 1000, intensity, period * i, 0.4 * period, True)
        for i in range(-3, 4)
    }
    # Evaluate the Fraunhofer single-slit envelope independently. The
    # published minima span the broad lobes, not adjacent dark fringes.
    focal = wave.diffraction(
        np.tile(slit[n // 4 : 3 * n // 4], (2, 1)), pitch, wavelength, z, padding=2
    )
    u = (np.arange(n) - n // 2) * focal.image_pitch_um[1] / 1000
    minima = {
        i: extremum(u, focal.psf[2], i * envelope, 0.35 * envelope, False)
        for i in range(-3, 4)
        if i
    }
    cut = abs(x) <= 5000
    return dict(
        maxima=maxima,
        minima=minima,
        flux_error=abs(field.output_axial_flux / field.input_axial_flux - 1),
        profile=[
            [float(a), float(b)]
            for a, b in zip(
                x[cut][:: round(20 / pitch)] / 1000,
                (intensity[cut] / intensity.max())[:: round(20 / pitch)],
                strict=True,
            )
        ],
    )


def run(data, refine):
    from . import compare

    pitch, width = (1, 1048.576) if refine else (2, 524.288)
    result = features(data, pitch, width)
    (central,) = [x for order, x in data["maxima"] if order == 0]
    groups = {}
    for key in ("maxima", "minima"):
        counts = Counter(i for i, _ in data[key])
        rows = []
        for i, value in data[key]:
            split = "ambiguous" if counts[i] > 1 else "held_out" if i else "calibration"
            rows.append(
                dict(
                    order=i,
                    split=split,
                    observed=value,
                    predicted=central + result[key][i],
                )
            )
        groups[key] = compare(rows)
    return dict(
        metric="position in mm",
        pitch_um=pitch,
        width_mm=width,
        flux_error=result["flux_error"],
        profile_mm_relative=result["profile"],
        origin_mm=central,
        limitation="Central fringe fixes the origin. Both printed +3 labels are excluded. Nominal apertures and infinite height assumed. Minima refer to the far-field envelope.",
        **groups,
    )
