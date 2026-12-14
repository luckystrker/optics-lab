"""One lossless isotropic plane boundary. Signed sines in the plane of incidence."""

import math
import sys
from dataclasses import dataclass
from fractions import Fraction


@dataclass(frozen=True)
class Boundary:
    branch: str
    sine: float | None
    cosine: float | None
    ts: float
    tp: float


def boundary(n1, n2, sine):
    """Snell's forward branch and Fresnel power coefficients, not amplitudes."""
    a, b, s = map(float, (n1, n2, sine))
    if not all(map(math.isfinite, (a, b, s))) or min(a, b) <= 0 or abs(s) > 1:
        raise ValueError("Expected finite positive indices and signed sine in [-1,1]")
    ci = math.sqrt((1 - abs(s)) * (1 + abs(s)))
    if a == b:
        return Boundary("grazing" if ci == 0 else "forward", s, ci, 1.0, 1.0)
    p = a * abs(s)
    if p > b:
        return Boundary("tir", None, None, 0.0, 0.0)
    # Near the critical angle n1*s may round to n2 on either side.
    # Preserve the small positive difference for the normal component.
    if b - p <= 8 * math.ulp(b) or (s != 0 and p < sys.float_info.min):
        q = Fraction(a) * abs(Fraction(s)) / Fraction(b)
        if q > 1:
            return Boundary("tir", None, None, 0.0, 0.0)
        if q == 1:
            return Boundary("critical", math.copysign(1.0, s), 0.0, 0.0, 0.0)
        st, ct = float(q), math.sqrt(float((1 - q) * (1 + q)))
    else:
        st = p / b
        ct = math.sqrt((1 - st) * (1 + st))

    def trans(x, y):
        scale = max(x, y)
        x, y = x / scale, y / scale
        return min(1.0, 4 * x * y / (x + y) ** 2)

    return Boundary(
        "forward",
        math.copysign(st, s),
        ct,
        trans(a * ci, b * ct),
        trans(a * ct, b * ci),
    )


def reflect(direction, normal):
    """Reflect about a unit normal. The incident vector points towards the surface."""
    import numpy as np

    d, n = np.asarray(direction, float), np.asarray(normal, float)
    if not np.isfinite(d).all() or not np.allclose(
        np.linalg.norm(n, axis=-1), 1.0, rtol=0.0, atol=1e-12
    ):
        raise ValueError("Expected finite directions and unit normals")
    return d - 2 * np.sum(d * n, axis=-1, keepdims=True) * n
