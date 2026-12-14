"""Jones calculus in a local (s, p) basis with exp(-i omega t) convention."""

import math
from dataclasses import dataclass
from fractions import Fraction

import numpy as np

from .interface import boundary


def _pair(field):
    e = np.asarray(field, complex)
    if e.shape != (2,) or not np.isfinite(e).all():
        raise ValueError("Expected finite complex s and p components")
    return e


def stokes(field):
    """Unnormalized [I, Q, U, V], with V = 2 Im(conj(s) p)."""
    s, p = _pair(field)
    a, b = abs(s) ** 2, abs(p) ** 2
    cross = s.conjugate() * p
    return np.array([a + b, a - b, 2 * cross.real, 2 * cross.imag])


def element(field, axis_deg, retardance_deg=None):
    """Linear polarizer or ideal retarder with the first axis measured from s."""
    if not math.isfinite(axis_deg):
        raise ValueError("Nonfinite axis")
    theta = math.radians(axis_deg)
    c, s = math.cos(theta), math.sin(theta)
    basis = np.array([[c, s], [-s, c]])
    components = basis @ _pair(field)
    if retardance_deg is None:
        components[1] = 0
    else:
        if not math.isfinite(retardance_deg):
            raise ValueError("Nonfinite retardance")
        components[1] *= np.exp(1j * math.radians(retardance_deg))
    return basis.T @ components


@dataclass(frozen=True)
class Split:
    branch: str
    reflected: np.ndarray
    transmitted: np.ndarray


def split(field, n_in, n_out, sine):
    """Lossless Fresnel split into outgoing flux-normalized Jones amplitudes.

    Keep the common s axis and choose p = k_hat cross s on each path.
    Reflection can therefore reverse the orientation of p. Exclude exactly
    grazing incidence, which has zero incident normal flux.
    """
    e = _pair(field)
    a, b, u = map(float, (n_in, n_out, sine))
    h = boundary(a, b, u)
    if abs(u) == 1:
        raise ValueError("Normal incident flux vanishes at grazing incidence")
    ci = math.sqrt((1 - abs(u)) * (1 + abs(u)))
    if h.branch == "tir":
        # Preserve the sign and phase even when the binary64 product a*u
        # rounds onto b at the critical angle.
        q = Fraction(a) * abs(Fraction(u)) / Fraction(b)
        ct = 1j * math.sqrt(float((q - 1) * (q + 1)))
    else:
        ct = h.cosine
    rs = (a * ci - b * ct) / (a * ci + b * ct)
    rp = (b * ci - a * ct) / (b * ci + a * ct)
    return Split(h.branch, e * [rs, rp], e * np.sqrt([h.ts, h.tp]))
