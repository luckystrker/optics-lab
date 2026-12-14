"""Lossless rough dielectric. Smith height walk in cumulative-height coordinates."""

import numpy as np

from . import packet
from .geometry3d import dot, transverse
from .rough import _root
from .scene import unit


def _facet(d, n, alpha, rng):
    # Sample the GGX visible distribution using a cap in stretched space.
    # After the first interaction the incident direction can be below the horizon.
    i = np.clip(-dot(d, n), -1, 1)
    v = -d - i[:, None] * n
    s = np.linalg.norm(v, axis=1)
    x = unit(np.where((s < 1e-14)[:, None], transverse(n), v))
    root = np.hypot(i, alpha * s)
    c = i / root
    # Compute 1+c without cancellation for a nearly inverted view.
    extent = 1 + c
    low = i < 0
    extent[low] = (alpha * s[low] / root[low]) ** 2 / (1 - c[low])
    u = 1 - rng.random(len(d))
    z = u * extent
    r = np.sqrt(np.maximum(0, (1 - u) * extent * (2 - (1 - u) * extent)))
    phi = 2 * np.pi * rng.random(len(d))
    a = alpha * (s * alpha / root + r * np.cos(phi))
    b = alpha * r * np.sin(phi)
    return unit(a[:, None] * x + b[:, None] * np.cross(n, x) + z[:, None] * n)


def _height(log_c, mu, alpha, rng):
    """New log C(h). Nonnegative means escape to the current half-space."""
    root = _root(mu, alpha)
    delta = np.empty_like(mu)
    upward = mu > 0
    down = ~upward
    delta[down] = 2 * mu[down] / (root[down] - mu[down])
    # Reciprocal Smith lambda, rationalized for nearly vertical escape.
    v = mu[upward]
    denom = alpha**2 * (1 - v) * (1 + v)
    delta[upward] = np.divide(
        2 * v * (root[upward] + v), denom, out=np.full_like(v, np.inf), where=denom > 0
    )
    return log_c + delta * np.maximum(
        rng.exponential(size=len(mu)), np.finfo(float).tiny
    )


def walk(d, e, normal, n1, n2, alpha, limit, rng):
    """Trace one rough macro-boundary, preserving the Jones state per encounter.

    Normals point back into the original incident medium. The model resolves
    repeated crossings at a single macroscopic position with no lateral shift.
    """
    d, e = d.copy(), e.copy()
    count = len(d)
    passed = np.zeros(count, bool)
    order = np.zeros(count, int)
    active = np.arange(count)
    height = np.zeros(count)
    if n1 == n2:
        return d, e, ~passed, order, np.zeros(count, bool)
    for bounce in range(limit + 1):
        if not len(active):
            break
        n = np.where(passed[active, None], -normal[active], normal[active])
        mu = np.clip(dot(d[active], n), -1, 1)
        h = _height(height[active], mu, alpha, rng)
        hit = h < 0
        active = active[hit]
        if not len(active) or bounce == limit:
            break
        height[active] = h[hit]
        order[active] += 1
        facet = _facet(d[active], n[hit], alpha, rng)
        side = passed[active]
        for reverse in (False, True):
            selected = side == reverse
            ids = active[selected]
            if not len(ids):
                continue
            a, b = (n2, n1) if reverse else (n1, n2)
            out, field, _, cross = packet.boundary(
                d[ids], e[ids], facet[selected], a, b, (), None, rng
            )
            d[ids], e[ids] = out, field
            flips = ids[cross]
            passed[flips] = ~passed[flips]
            # Exchange the upper and lower height distributions on refraction.
            height[flips] = np.log(-np.expm1(height[flips]))
    unresolved = np.zeros(count, bool)
    unresolved[active] = True
    return d, e, passed, order, unresolved
