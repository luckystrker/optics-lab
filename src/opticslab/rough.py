"""Isotropic GGX single reflection, height-correlated Smith shadowing."""

import numpy as np


def _check(alpha, n_in, n_out):
    if not (0 < alpha <= 1 and 0 < n_in < np.inf and 0 < n_out < np.inf):
        raise ValueError("Expected 0 < alpha <= 1 and positive finite indices")


def _fresnel(c, n_in, n_out):
    """Unpolarized power at the local facet, including total internal reflection."""
    if n_in == n_out:
        return np.zeros_like(c)
    s = np.sqrt(np.maximum(0, (1 - c) * (1 + c))) * (n_in / n_out)
    t = np.sqrt(np.maximum(0, (1 - s) * (1 + s)))
    a, b = n_in * c, n_out * t
    d, e = n_out * c, n_in * t
    return 0.5 * (((a - b) / (a + b)) ** 2 + ((d - e) / (d + e)) ** 2)


def _root(c, alpha):
    # c (1 + 2 Lambda(c)), evaluated without tan(theta).
    return np.hypot(c, alpha * np.sqrt(np.maximum(0, (1 - c) * (1 + c))))


def brdf(wi, wo, alpha, n_in=1.0, n_out=1.5):
    """Reflection per sr. Both unit vectors point away from a +z surface."""
    _check(alpha, n_in, n_out)
    wi, wo = np.asarray(wi, float), np.asarray(wo, float)
    for v in (wi, wo):
        if (
            v.shape[-1:] != (3,)
            or not np.isfinite(v).all()
            or not (v[..., 2] > 0).all()
            or not np.allclose(np.linalg.norm(v, axis=-1), 1, rtol=0, atol=1e-12)
        ):
            raise ValueError("Expected unit directions above the surface")
    h = wi + wo
    size = np.linalg.norm(h, axis=-1)
    h = h / size[..., None]
    d = (
        alpha / (h[..., 0] ** 2 + h[..., 1] ** 2 + (alpha * h[..., 2]) ** 2)
    ) ** 2 / np.pi
    i, o = wi[..., 2], wo[..., 2]
    return (
        d
        * _fresnel(np.minimum(size / 2, 1), n_in, n_out)
        / (2 * (i * _root(o, alpha) + o * _root(i, alpha)))
    )


def reflectance(theta_deg, alpha, n_in=1.0, n_out=1.5, *, samples=128):
    """Directional-hemispherical reflectance by visible-normal cap quadrature."""
    _check(alpha, n_in, n_out)
    if not (0 <= theta_deg < 90 and type(samples) is int and samples >= 4):
        raise ValueError(
            "Expected incidence in [0,90) degrees and at least four samples"
        )
    theta = np.deg2rad(theta_deg)
    i, s = np.cos(theta), np.sin(theta)
    root = _root(i, alpha)
    # Stretch incidence, integrate uniformly over z and azimuth of the cap,
    # then unstretch the half vector. The visible-normal PDF cancels D and G1.
    z = ((np.arange(samples)[:, None] + 0.5) / samples) * (1 + i / root) - i / root
    phi = (np.arange(2 * samples) + 0.5) * np.pi / samples
    r = np.sqrt((1 - z) * (1 + z))
    x = alpha * (s * alpha / root + r * np.cos(phi))
    y = alpha * r * np.sin(phi)
    h = i / root + z
    norm = np.sqrt(x * x + y * y + h * h)
    c = np.clip((s * x + i * h) / norm, 0, 1)
    o = 2 * c * h / norm - i
    above = o > 0
    o = o[above]
    # Weight is F * G2 / G1(wi). Directions below the surface contribute zero.
    weight = (
        _fresnel(c[above], n_in, n_out)
        * (i + root)
        * o
        / (o * root + i * _root(o, alpha))
    )
    return float(weight.sum() / c.size)


def direction(theta_deg, phi_deg=0.0):
    """Outward unit vector in the local frame. Azimuth runs from +x toward +y."""
    if not (0 <= theta_deg < 90 and np.isfinite(phi_deg)):
        raise ValueError("Expected polar angle in [0,90) and finite azimuth")
    t, p = np.deg2rad([theta_deg, phi_deg])
    return np.array([np.sin(t) * np.cos(p), np.sin(t) * np.sin(p), np.cos(t)])
