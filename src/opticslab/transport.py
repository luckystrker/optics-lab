"""Direct illumination in linear relative RGB. One directional lamp and a fill term."""

from dataclasses import dataclass
from fractions import Fraction

import numpy as np

from .scene import EPS, nearest, unit


@dataclass
class Image:
    rgb: np.ndarray
    depth: np.ndarray
    surface: np.ndarray
    shadow: np.ndarray


def trace(
    objects,
    origin,
    direction,
    lamp,
    background=(0.0, 0.0, 0.0),
    fill=0.15,
    *,
    unit_rays=False,
):
    """Trace a batch of rays with a constant, per-ray or callable linear RGB backdrop.

    A callable receives (origins, unit_directions), both shaped (N, 3).
    Use unit_rays=True for previously normalized input to avoid rounding twice.
    """
    direction = np.asarray(direction, float)
    if direction.ndim != 2 or direction.shape[1] != 3:
        raise ValueError("Expected directions with shape (N, 3)")
    if unit_rays:
        if not np.allclose(
            np.linalg.norm(direction, axis=1), 1.0, rtol=0.0, atol=1e-12
        ):
            raise ValueError("Expected unit directions")
    else:
        direction = unit(direction)
    origin = np.asarray(origin, dtype=float)
    origins = np.broadcast_to(origin, direction.shape)
    if not np.isfinite(origin).all() or not np.isfinite(fill) or fill < 0:
        raise ValueError("Expected finite origins and a nonnegative fill level")
    light = unit(lamp)
    depth, index = nearest(objects, origin, direction)
    if callable(background):
        background = background(origins, direction)
    rgb = np.broadcast_to(np.asarray(background, float), direction.shape).copy()
    if not np.isfinite(rgb).all() or (rgb < 0).any():
        raise ValueError("Expected finite nonnegative background radiance")
    shadow = np.zeros(len(depth), bool)
    for i, solid in enumerate(objects):
        mask = index == i
        if not mask.any():
            continue
        rays = direction[mask]
        points = origins[mask] + depth[mask, None] * rays
        normal, albedo = solid.material(points)
        cosine = np.maximum(0, normal @ light)
        lit = cosine > 0
        shade = np.zeros(len(points), bool)
        if lit.any():
            start = points[lit] + 10 * EPS * normal[lit]
            blockers, _ = nearest(objects, start, np.broadcast_to(light, start.shape))
            shade[lit] = np.isfinite(blockers)
        shadow[mask] = shade
        # Diffuse plus normalized Phong reflection. Lamp irradiance / pi = 1.
        diffuse = (1 - solid.gloss) * albedo
        reflected = 2 * cosine[:, None] * normal - light
        specular = solid.gloss * 17 * np.clip(-(reflected * rays).sum(-1), 0, 1) ** 32
        rgb[mask] = fill * diffuse + (cosine * (~shade))[:, None] * (
            diffuse + specular[:, None]
        )
    return Image(rgb, depth, index, shadow)


def transfer(background, emitted, transmission):
    """Linear RGB, with scalar, channel or (..., 1) transmission."""
    background, emitted, transmission = (
        np.asarray(v, dtype=float) for v in (background, emitted, transmission)
    )
    if (
        any(
            not np.isfinite(v).all() or (v < 0).any()
            for v in (background, emitted, transmission)
        )
        or (transmission > 1).any()
    ):
        raise ValueError("Invalid transmission or light level")
    return transmission * background + emitted


def _exact_axis(e, h, x, z, width):
    """Compare exact values of the binary64 inputs on the ambiguous boundary."""
    e, h, x, z, width = (Fraction(float(v)) for v in (e, h, x, z, width))
    return 2 * abs(h * x - z * e) <= width * (h - z)


def aperture(eye, points, box):
    """Inclusive direct window at z=0. See Optics.inside_iff in formal/Optics.lean."""
    eye = np.asarray(eye, dtype=float)
    points = np.asarray(points, dtype=float)
    widths = np.asarray(box[:2], dtype=float)
    if (
        eye.shape != (3,)
        or points.ndim != 2
        or points.shape[1] != 3
        or widths.shape != (2,)
        or (widths <= 0).any()
        or not all(np.isfinite(v).all() for v in (eye, points, widths))
    ):
        raise ValueError("Expected finite 3D geometry and positive aperture dimensions")
    h = eye[2]
    valid = (points[:, 2] >= 0) & (points[:, 2] < h)
    if not valid.any():
        return valid
    xy, z = points[valid, :2], points[valid, 2:]

    # Outward rounding for every product and subtraction. Compare twice
    # the signed numerator with ±width*(h-z), avoiding division near h=z.
    def down(a):
        return np.nextafter(a, -np.inf)

    def up(a):
        return np.nextafter(a, np.inf)

    with np.errstate(over="ignore", invalid="ignore", under="ignore"):
        a, b = h * xy, z * eye[:2]
        lo = 2 * down(down(a) - up(b))
        hi = 2 * up(up(a) - down(b))
        inner = down(widths * down(h - z))
        outer = up(widths * up(h - z))
        finite = np.isfinite(lo) & np.isfinite(hi) & np.isfinite(outer)
        inside = finite & (lo >= -inner) & (hi <= inner)
        outside = finite & ((lo > outer) | (hi < -outer))
    for i, axis in np.argwhere(~(inside | outside)):
        inside[i, axis] = _exact_axis(eye[axis], h, xy[i, axis], z[i, 0], widths[axis])
    result = np.zeros_like(valid)
    result[valid] = inside.all(axis=1)
    return result


def ideal_mask(background, reference):
    """Least neutral attenuation needed with independent nonnegative RGB emission.

    The ideal screen absorbs the intercepted fraction with zero reflection.
    This constructs a bound, not a simultaneous physical light field.
    """
    background, reference = np.broadcast_arrays(
        np.asarray(background, float), np.asarray(reference, float)
    )
    if not np.isfinite(reference).all() or (reference < 0).any():
        raise ValueError("Invalid reference")
    ratio = np.divide(
        reference,
        background,
        out=np.ones_like(reference, dtype=float),
        where=background > 0,
    )
    t = np.minimum(1, ratio.min(axis=-1, keepdims=True))
    passed = transfer(background, 0, t)
    absorbed = (1 - t) * background
    emission = np.maximum(0, reference - passed)
    return t, absorbed, emission
