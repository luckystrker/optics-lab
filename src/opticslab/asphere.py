"""Finite cylindrical lens barrel with ordered rotational conic/aspheric faces."""

import numpy as np

from .geometry3d import EPS, Shape, dot, frame
from .scene import unit


def sag(face, q):
    """Axial location in mm and twice the derivative with respect to r²."""
    c = face.curvature_per_mm
    root = np.sqrt(1 - (1 + face.conic) * c * c * q)
    a, b, f = face.a4_per_mm3, face.a6_per_mm5, face.a8_per_mm7
    z = face.z_mm + c * q / (1 + root) + q * q * (a + q * (b + q * f))
    slope = c / root + q * (4 * a + q * (6 * b + q * 8 * f))
    return z, slope


def check_profiles(lens):
    """Certify one curvature sign per face and a positive gap on every annulus."""
    if len(lens.faces) != len(lens.indices) + 1:
        raise ValueError("Each adjacent pair of faces needs one refractive index")
    q = np.linspace(0, lens.radius_mm**2, 257)
    previous = None
    for face in lens.faces:
        c = face.curvature_per_mm
        rad = 1 - (1 + face.conic) * c * c * q
        if min(rad) <= 1e-10:
            raise ValueError("Conic reaches a vertical tangent within the aperture")
        # Each term in d²z/dr² is monotone in q. Bound the sum by the
        # individual extrema within each interval. This also bounds z'/r.
        terms = np.array(
            [
                c / rad**1.5,
                12 * face.a4_per_mm3 * q,
                30 * face.a6_per_mm5 * q * q,
                56 * face.a8_per_mm7 * q**3,
            ]
        )
        lo = np.minimum(terms[:, 1:], terms[:, :-1]).sum(axis=0)
        hi = np.maximum(terms[:, 1:], terms[:, :-1]).sum(axis=0)
        if lo.min() < 0 and hi.max() > 0:
            raise ValueError(
                "Lens requires convex, concave or planar faces without inflections"
            )
        z, _ = sag(face, q)
        if not np.isfinite(z).all():
            raise ValueError("Nonfinite lens sag")
        if previous is not None and np.any(
            np.minimum(z[1:], z[:-1]) - previous <= 4 * EPS
        ):
            raise ValueError("Lens faces cross or have insufficient separation")
        previous = np.maximum(z[1:], z[:-1])
    return max(abs(float(sag(f, r)[0])) for f in lens.faces for r in (0.0, q[-1]))


def _bisect(fn, a, b, fa):
    # A monotone interval with a bracket. Preserve the sign of its lower end.
    for _ in range(50):
        mid = a + (b - a) * 0.5
        fm = fn(mid)
        same = (fm < 0) == (fa < 0)
        a, b = np.where(same, mid, a), np.where(same, b, mid)
    return (a + b) * 0.5


def _first(face, p, d, start, end, r2):
    """Nearest graph crossing. Split the chord at its one possible extremum."""

    def evaluate(t, idx, derivative=False):
        a, b = p[idx], d[idx]
        point = a + t[:, None] * b
        z, slope = sag(face, np.minimum(r2, dot(point[:, :2], point[:, :2])))
        if derivative:
            return b[:, 2] - slope * dot(point[:, :2], b[:, :2])
        return point[:, 2] - z

    full = slice(None)
    low, high = evaluate(start, full, True), evaluate(end, full, True)
    turning = low * high < 0
    middle = end.copy()
    if turning.any():
        middle[turning] = _bisect(
            lambda t: evaluate(t, turning, True),
            start[turning],
            end[turning],
            low[turning],
        )
    result = np.full(len(p), np.inf)
    for a, b in ((start, middle), (middle, end)):
        if not np.any(a < b):
            continue
        fa, fb = evaluate(a, full), evaluate(b, full)
        valid = (a < b) & (fa * fb < 0) & np.isinf(result)
        if valid.any():
            result[valid] = _bisect(
                lambda t, mask=valid: evaluate(t, mask), a[valid], b[valid], fa[valid]
            )
    return result


class LensShape(Shape):
    """Shared surfaces, with black barrel. Outer bounds are conservative."""

    convex = False

    def __init__(self, lens):
        self.faces = lens.faces
        r = lens.radius_mm
        super().__init__(
            lens.center_mm,
            frame(lens.normal, lens.x_axis),
            [r, r, check_profiles(lens)],
        )
        self.r2 = r * r
        self.bounds = [sorted((sag(f, 0.0)[0], sag(f, self.r2)[0])) for f in self.faces]

    def distance(self, p, d, inside):
        # The nearest crossing can be a second hit on a concave face.
        q = (p - self.center) @ self.basis.T
        v = d @ self.basis.T
        a = dot(v[:, :2], v[:, :2])
        b = dot(q[:, :2], v[:, :2])
        c = dot(q[:, :2], q[:, :2]) - self.r2
        axial = a < 1e-28
        disc = b * b - a * c
        root = np.sqrt(np.maximum(0, disc))
        low = np.where(axial, -np.inf, (-b - root) / np.where(axial, 1, a))
        high = np.where(axial, np.inf, (-b + root) / np.where(axial, 1, a))
        good = np.where(axial, c <= 0, disc > 0)
        result = np.full(len(p), np.inf)
        for rim in (low, high):
            ok = good & np.isfinite(rim) & (rim > EPS)
            z = q[:, 2] + np.where(ok, rim, 0) * v[:, 2]
            ok &= (z >= sag(self.faces[0], self.r2)[0] - EPS) & (
                z <= sag(self.faces[-1], self.r2)[0] + EPS
            )
            result = np.minimum(result, np.where(ok, rim, np.inf))
        parallel = abs(v[:, 2]) < 1e-14
        denom = np.where(parallel, 1, v[:, 2])
        for f, (lower, upper) in zip(self.faces, self.bounds, strict=True):
            za = (lower - 2 * EPS - q[:, 2]) / denom
            zb = (upper + 2 * EPS - q[:, 2]) / denom
            begin = np.maximum(
                EPS, np.maximum(low, np.where(parallel, -np.inf, np.minimum(za, zb)))
            )
            end = np.minimum(high, np.where(parallel, np.inf, np.maximum(za, zb)))
            valid = good & (begin < end) & (begin < result)
            if valid.any():
                t = _first(f, q[valid], v[valid], begin[valid], end[valid], self.r2)
                result[valid] = np.minimum(t, result[valid])
        return result

    def surface(self, p):
        q = (p - self.center) @ self.basis.T
        r = np.linalg.norm(q[:, :2], axis=1)
        radius2 = np.minimum(r * r, self.r2)
        gaps, slopes = [], []
        for f in self.faces:
            z, s = sag(f, radius2)
            gaps.append(abs(q[:, 2] - z))
            slopes.append(s)
        rows = np.arange(len(q))
        face = np.argmin(gaps, axis=0)
        slope = np.array(slopes)[face, rows]
        normal = (
            unit(np.column_stack([-q[:, :2] * slope[:, None], np.ones(len(q))]))
            @ self.basis
        )
        barrel = abs(r - self.half[0]) <= EPS
        residual = np.array(gaps)[face, rows]
        return face, normal, barrel, residual
