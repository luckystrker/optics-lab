"""Finite optical elements. Local coordinates in mm, frames stored by rows."""

import numpy as np

from .scene import unit

# Contact tolerance is used to validate gaps, never to move packet positions.
EPS = 1e-8


def dot(a, b):
    return np.sum(a * b, axis=-1)


def transverse(z):
    """Choose a stable perpendicular for each unit direction."""
    return unit(np.cross(np.eye(3)[np.argmin(abs(z), axis=-1)], z))


def frame(z, x=None):
    z = unit(z)
    if x is None:
        x = np.eye(3)[np.argmin(abs(z))]
    y = np.cross(z, unit(x))
    if np.linalg.norm(y) < 1e-10:
        raise ValueError("Local x axis is parallel to the normal")
    y = unit(y)
    return np.array([np.cross(y, z), y, z])


class Shape:
    """A sphere, oriented block or zero-thickness finite rectangle."""

    convex = True

    def __init__(self, center, basis, half, *, sphere=False):
        self.center = np.asarray(center, float)
        self.basis = basis
        self.half = np.asarray(half, float)
        self.sphere = sphere
        self.sheet = self.half[2] == 0 and not sphere

    @classmethod
    def from_item(cls, item):
        if item.kind == "lens":
            from .asphere import LensShape

            return LensShape(item)
        if item.kind == "sphere":
            return cls(item.center_mm, np.eye(3), [item.radius_mm] * 3, sphere=True)
        half = np.array(item.size_mm) / 2
        if len(half) == 2:
            half = np.r_[half, 0.0]
        return cls(item.center_mm, frame(item.normal, item.x_axis), half)

    @property
    def volume_m3(self):
        if self.sphere:
            return 4 * np.pi / 3 * (self.half[0] / 1000) ** 3
        return float(np.prod(self.half / 500))

    def separated(self, other):
        """Separating axes for boxes, closest point for spheres. Reject contact."""
        if other.sphere and not self.sphere:
            return other.separated(self)
        delta = self.center - other.center
        if self.sphere:
            if other.sphere:
                return np.linalg.norm(delta) > self.half[0] + other.half[0] + EPS
            gap = np.maximum(abs(other.basis @ delta) - other.half, 0)
            return np.linalg.norm(gap) > self.half[0] + EPS
        cross = np.cross(self.basis[:, None], other.basis).reshape(-1, 3)
        axes = np.vstack([self.basis, other.basis, cross])
        lengths = np.linalg.norm(axes, axis=1)
        axes = axes[lengths > 1e-12] / lengths[lengths > 1e-12, None]
        span = (
            abs(axes @ self.basis.T) @ self.half
            + abs(axes @ other.basis.T) @ other.half
        )
        return bool(np.any(abs(axes @ delta) > span + EPS))

    def distance(self, p, d, inside):
        """Near root from outside, far root from inside. Exclude tangent contacts."""
        q = p - self.center
        if self.sphere:
            b = dot(q, d)
            # Perpendicular distance avoids subtracting two large squared lengths.
            perp = np.cross(q, d)
            disc = self.half[0] ** 2 - dot(perp, perp)
            root = np.sqrt(np.maximum(0, disc))
            t = np.where(inside, -b + root, -b - root)
            return np.where((disc > 0) & (t > 0), t, np.inf)
        q, d = q @ self.basis.T, d @ self.basis.T
        if self.sheet:
            parallel = abs(d[:, 2]) < 1e-14
            t = -q[:, 2] / np.where(parallel, 1, d[:, 2])
            xy = q[:, :2] + t[:, None] * d[:, :2]
            hit = (abs(xy) <= self.half[:2]).all(axis=1)
            return np.where(~parallel & (t > 0) & hit, t, np.inf)
        parallel = abs(d) < 1e-14
        miss = (parallel & (abs(q) >= self.half)).any(axis=1)
        safe = np.where(parallel, 1, d)
        a, b = (-self.half - q) / safe, (self.half - q) / safe
        near = np.where(parallel, -np.inf, np.minimum(a, b)).max(axis=1)
        far = np.where(parallel, np.inf, np.maximum(a, b)).min(axis=1)
        t = np.where(inside, far, near)
        return np.where(~miss & (far > near) & (t > 0), t, np.inf)

    def normals(self, p):
        """Outward normals. Flag ambiguous corners and edges of finite blocks."""
        if self.sphere:
            return unit(p - self.center), np.zeros(len(p), bool)
        q = (p - self.center) @ self.basis.T
        gap = abs(abs(q) - self.half)
        axis = np.argmin(gap, axis=1)
        side = np.sign(q[np.arange(len(p)), axis])
        return side[:, None] * self.basis[axis], (gap <= EPS).sum(axis=1) != 1


def check_layout(items, shapes):
    for j, s in enumerate(shapes):
        if min(s.half[:2]) <= EPS or (not s.sheet and s.half[2] <= EPS):
            raise ValueError("Optical element below geometry tolerance")
        for i in range(j):
            if not s.separated(shapes[i]):
                raise ValueError(
                    f"{items[i].name} and {items[j].name} overlap or touch"
                )


def nearest(shapes, p, d, medium, last):
    t = np.full(len(p), np.inf)
    hit = np.full(len(p), -1)
    for i, shape in enumerate(shapes):
        inside = medium == i
        # Convexity excludes an immediate return to a just-departed surface.
        valid = inside | ((medium < 0) & ((last != i) | (not shape.convex)))
        if not valid.any():
            continue
        dist = shape.distance(p, d, inside)
        closer = valid & (dist < t)
        hit[closer] = i
        t[closer] = dist[closer]
    return t, hit
