"""Paraxial geometric eye. Coordinates in mm, axial focus in diopters."""

import numpy as np

from .scene import unit
from .transport import trace


def pupil(diameter, rings, sectors):
    """Quadrature over a uniform disk, using squared radius as area coordinate."""
    if (
        not np.isfinite(diameter)
        or diameter <= 0
        or rings < 1
        or sectors < 4
        or sectors % 4
    ):
        raise ValueError(
            "Expected positive pupil, rings and a multiple of four sectors"
        )
    q, weights = np.polynomial.legendre.leggauss(rings)
    radius = diameter / 2 * np.sqrt((q + 1) / 2)
    theta = (
        2
        * np.pi
        * (np.arange(sectors)[None, :] + (np.arange(rings)[:, None] + 0.5) / rings)
        / sectors
    )
    xy = radius[:, None, None] * np.stack((np.cos(theta), np.sin(theta)), axis=-1)
    return xy.reshape(-1, 2), np.repeat(weights / (2 * sectors), sectors)


def stereo_point(ipd, depth, screen):
    """Two corresponding pixels on a frontal plane, and depth from chief rays."""
    if min(ipd, depth, screen) <= 0 or not np.isfinite([ipd, depth, screen]).all():
        raise ValueError("Invalid stereo distances")
    eyes = np.array([-0.5, 0.5]) * ipd
    pixels = eyes + (0 - eyes) * screen / depth
    slopes = (pixels - eyes) / screen
    return pixels, ipd / (slopes[0] - slopes[1])


def point(xy, weights, distance, focus, frequencies):
    """Ray offsets in mrad (paraxial slope × 1000), RMS radius and horizontal MTF."""
    if (
        not np.isfinite([distance, focus, *frequencies]).all()
        or distance <= 0
        or focus < 0
        or min(frequencies) < 0
    ):
        raise ValueError("Invalid distance, focus or frequency")
    offsets = xy * (focus - 1000 / distance)
    rms = np.sqrt(weights @ (offsets**2).sum(axis=1))
    phase = -2j * np.pi * np.outer(offsets[:, 0], frequencies)
    return offsets, float(rms), np.abs(weights @ np.exp(phase))


def refocus(objects, lamp, background, eye, slopes, xy, weights, focus, screen=None):
    """Irradiance proxy averaged over pupil samples for optical axis +y.

    slopes are x/y and z/y at the chief ray. A flat control displays a pinhole
    view for each eye with continuous, angle-independent radiance at its plane.
    """
    if (
        focus < 0
        or not np.isfinite(focus)
        or (screen is not None and (not np.isfinite(screen) or screen <= 0))
    ):
        raise ValueError("Invalid focus or screen")
    image = np.zeros((len(slopes), 3))
    # Limit temporary arrays without changing which rays are traced.
    for start in range(0, len(xy), 64):
        uv = xy[start : start + 64]
        w = weights[start : start + 64]
        if screen is None:
            origins = eye + np.column_stack((uv[:, 0], np.zeros(len(uv)), uv[:, 1]))
            origins = np.repeat(origins, len(slopes), axis=0)
            shift = -focus / 1000
        else:
            # Intersect the focus ray with the screen, then look up its texel
            # by tracing from the center of this eye through that intersection.
            origins = eye
            shift = 1 / screen - focus / 1000
        s = (slopes[None, :, :] + uv[:, None, :] * shift).reshape(-1, 2)
        directions = unit(np.column_stack((s[:, 0], np.ones(len(s)), s[:, 1])))
        frame = trace(objects, origins, directions, lamp, background, unit_rays=True)
        image += np.einsum("i,ijk->jk", w, frame.rgb.reshape(len(uv), len(slopes), 3))
    return image
