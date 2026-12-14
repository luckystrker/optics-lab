"""Analytic, opaque geometry. World +z up, front at -y. Distances in mm."""

from dataclasses import dataclass

import numpy as np

EPS = 1e-7


def unit(v):
    v = np.asarray(v, dtype=float)
    length = np.linalg.norm(v, axis=-1, keepdims=True)
    if not np.all(np.isfinite(length) & (length > 0)):
        raise ValueError("Expected finite nonzero vectors")
    return v / length


@dataclass(frozen=True)
class Solid:
    name: str
    low: tuple
    high: tuple
    color: tuple
    gloss: float = 0
    # Optionally intersect the box with an ellipsoid.
    center: tuple | None = None
    radii: tuple | None = None

    def __post_init__(self):
        if (
            not np.isfinite([self.low, self.high, self.color]).all()
            or not np.all(np.asarray(self.low) < self.high)
            or not 0 <= self.gloss <= 1
            or not all(0 <= c <= 1 for c in self.color)
        ):
            raise ValueError("Invalid solid dimensions or reflectance")
        if (self.radii is None) != (self.center is None) or (
            self.radii is not None and not np.all(np.asarray(self.radii) > 0)
        ):
            raise ValueError("Invalid ellipsoid")

    def hit(self, origin, direction):
        """First positive boundary for each ray. Parallel rays use a slab test."""
        parallel = abs(direction) < 1e-14
        outside = (parallel & ((origin < self.low) | (origin > self.high))).any(-1)
        safe = np.where(parallel, 1, direction)
        x = (self.low - origin) / safe
        y = (self.high - origin) / safe
        near = np.where(parallel, -np.inf, np.minimum(x, y)).max(-1)
        far = np.where(parallel, np.inf, np.maximum(x, y)).min(-1)
        if self.radii is not None:
            q, d = (origin - self.center) / self.radii, direction / self.radii
            a, b = (d * d).sum(-1), (q * d).sum(-1)
            det = b * b - a * ((q * q).sum(-1) - 1)
            root = np.sqrt(np.maximum(0, det))
            near = np.maximum(near, (-b - root) / a)
            far = np.minimum(far, (-b + root) / a)
            outside |= det < 0
        return np.where(
            ~outside & (near <= far) & (far > EPS),
            np.where(near > EPS, near, far),
            np.inf,
        )

    def material(self, points):
        distances = np.abs(
            np.concatenate((points - self.low, points - self.high), axis=-1)
        )
        side = distances.argmin(-1)
        normal = np.vstack((-np.eye(3), np.eye(3)))[side]
        color = np.broadcast_to(self.color, points.shape).copy()
        if self.radii is not None:
            curved = distances.min(-1) > EPS
            q = (points - self.center) / self.radii
            normal[curved] = unit(q[curved] / self.radii)
        return normal, color


def nearest(objects, origin, direction):
    depth = np.full(len(direction), np.inf)
    index = np.full(len(direction), -1)
    for i, solid in enumerate(objects):
        distance = solid.hit(origin, direction)
        closer = distance < depth
        index[closer] = i
        depth[closer] = distance[closer]
    return depth, index


def sensor(center, right, up, width, n):
    if width <= 0 or n < 2:
        raise ValueError("Invalid sensor grid")
    axis = ((np.arange(n) + 0.5) / n - 0.5) * width
    x, y = np.meshgrid(axis, -axis)
    return center + x.reshape(-1, 1) * right + y.reshape(-1, 1) * up
