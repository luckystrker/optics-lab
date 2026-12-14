"""One analog branch per packet, with a transverse unit Jones vector in world axes."""

import math
from fractions import Fraction

import numpy as np

from . import films, volume
from .geometry3d import dot, transverse
from .scene import unit


def unpolarized(d, rng):
    # Equal incoherent mixture of two orthogonal linear states.
    x = transverse(d)
    return np.where((rng.random(len(d)) < 0.5)[:, None], x, np.cross(d, x)).astype(
        complex
    )


def turn(d, cosine, phi):
    x = transverse(d)
    radial = np.cos(phi)[:, None] * x + np.sin(phi)[:, None] * np.cross(d, x)
    return unit(
        cosine[:, None] * d + np.sqrt(np.maximum(0, 1 - cosine**2))[:, None] * radial
    )


def scatter(d, g, rng):
    return turn(
        d, volume._deflection(rng.random(len(d)), g), 2 * np.pi * rng.random(len(d))
    )


def _coefficients(ci, si, n1, n2, layers, wavelength):
    """Flux amplitudes in local s,p axes with p = k cross s."""
    st = (n1 / n2) * si
    ct = np.sqrt(((1 - st) * (1 + st)).astype(complex))
    # Match the scalar interface at criticality, where the rounded product
    # can erase the distinction between a tiny transmitted wave and TIR.
    if layers:
        degrees = np.rad2deg(np.arctan2(si, ci))
    near = abs(st - 1) <= 8 * math.ulp(1.0)
    if near.any() and n1 != n2:
        values = degrees if layers else si
        unique, indices = np.unique(values[near], return_inverse=True)
        roots = []
        for value in unique:
            sine = math.sin(math.radians(value)) if layers else float(value)
            q = Fraction(n1) * Fraction(sine) / Fraction(n2)
            roots.append(np.sqrt(complex(float(1 - q * q))))
        ct[near] = np.array(roots)[indices]
    if layers:
        angles, idx = np.unique(degrees, return_inverse=True)
        rs, ts = [], []
        for angle in angles:
            pair = films.stack(layers, wavelength, float(angle), n_in=n1, n_out=n2)
            rs.append([ch.r for ch in pair])
            ts.append([ch.t for ch in pair])
        return np.asarray(rs)[idx], np.asarray(ts)[idx], ct.real
    if n1 == n2:
        return np.zeros((len(ci), 2)), np.ones((len(ci), 2)), ci
    a, b = n1 * ci, n2 * ct
    u, v = n2 * ci, n1 * ct
    r = np.column_stack(((a - b) / (a + b), (u - v) / (u + v)))
    # Real transmitted amplitude uses normal flux, zero for evanescent modes.
    t = np.sqrt(4 * n1 * n2 * ci * ct.real)[:, None] / abs(
        np.column_stack((a + b, u + v))
    )
    return r, t, ct.real


def _basis(d, n, e):
    ci = np.clip(-dot(d, n), 0, 1)
    cross = np.cross(d, n)
    si = np.minimum(np.linalg.norm(cross, axis=1), 1)
    s = unit(np.where((si < 1e-14)[:, None], transverse(d), cross))
    field = np.column_stack([dot(s, e), dot(np.cross(d, s), e)])
    return ci, si, s, field


def _world(d, s, field, live):
    world = field[:, 0, None] * s + field[:, 1, None] * np.cross(d, s)
    world[live] /= np.linalg.norm(world[live], axis=1)[:, None]
    return world


def boundary(d, e, n, n1, n2, layers, wavelength, rng):
    """Normals face the incident medium. Return direction, field, R and T masks."""
    ci, si, s, field = _basis(d, n, e)
    r, t, ct = _coefficients(ci, si, n1, n2, layers, wavelength)
    er, et = field * r, field * t
    pr, pt = (abs(er) ** 2).sum(axis=1), (abs(et) ** 2).sum(axis=1)
    if np.any(pr + pt > 1 + 1e-9):
        raise ArithmeticError("Non-passive interface")
    u = rng.random(len(d))
    reflected = u < pr
    passed = ~reflected & (u < pr + pt)
    # The only lossless branches with zero transmitted power are total reflection.
    if not layers:
        reflected |= pt == 0
        passed = ~reflected
    out = d + 2 * ci[:, None] * n
    out[passed] = ((n1 / n2) * (d + ci[:, None] * n) - ct[:, None] * n)[passed]
    out = unit(out)
    world = _world(out, s, np.where(reflected[:, None], er, et), reflected | passed)
    return out, world, reflected, passed


def rough_bounce(d, e, n, alpha, n_out, rng):
    """Sample visible GGX normals. Unreturned energy has no modeled destination."""
    from .rough import _root

    i = np.clip(-dot(d, n), 0, 1)
    tangent = -d - i[:, None] * n
    sine = np.linalg.norm(tangent, axis=1)
    x = unit(np.where((sine < 1e-14)[:, None], transverse(n), tangent))
    y = np.cross(n, x)
    root = _root(i, alpha)
    z = rng.random(len(d)) * (1 + i / root) - i / root
    phi = 2 * np.pi * rng.random(len(d))
    radius = np.sqrt(np.maximum(0, 1 - z * z))
    hx = alpha * (sine * alpha / root + radius * np.cos(phi))
    hy = alpha * radius * np.sin(phi)
    h = unit(hx[:, None] * x + hy[:, None] * y + (i / root + z)[:, None] * n)
    c, si, s, field = _basis(d, h, e)
    out = unit(d + 2 * c[:, None] * h)
    o = np.maximum(0, dot(out, n))
    r, _, _ = _coefficients(c, si, 1.0, n_out, (), None)
    field *= r
    prob = (
        (abs(field) ** 2).sum(axis=1)
        * (i + root)
        * o
        / (o * root + i * _root(o, alpha))
    )
    live = rng.random(len(d)) < prob
    return out, _world(out, s, field, live), live


def plate(d, e, axis, retardance_deg, rng):
    """Ideal transverse analyzer or retarder with projected world fast axis."""
    y = unit(np.cross(d, axis))
    x = np.cross(y, d)
    u, v = dot(e, x), dot(e, y)
    if retardance_deg is None:
        live = rng.random(len(d)) < abs(u) ** 2
        return x.astype(complex), live
    return (
        u[:, None] * x + (v * np.exp(1j * np.deg2rad(retardance_deg)))[:, None] * y,
        np.ones(len(d), bool),
    )
