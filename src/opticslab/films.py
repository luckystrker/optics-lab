"""Coherent isotropic films, vacuum wavelength in nm, exp(-i omega t)."""

import cmath
import math
from collections.abc import Callable
from dataclasses import dataclass
from fractions import Fraction

import numpy as np


def silica(wavelength_nm):
    """Malitson (1965) fused silica at 20 C. Only the real index is modeled."""
    if not 210 <= wavelength_nm <= 3710:
        raise ValueError("Silica model requires 210–3710 nm")
    l2 = (wavelength_nm / 1000) ** 2
    terms = ((0.6961663, 0.0684043), (0.4079426, 0.1162414), (0.8974794, 9.896161))
    return math.sqrt(1 + sum(b * l2 / (l2 - c * c) for b, c in terms))


def _positive(value):
    return math.isfinite(value) and value > 0


def _index(value):
    n = complex(value)
    if not (_positive(n.real) and math.isfinite(n.imag) and n.imag >= 0):
        raise ValueError("Expected passive n + i k with n > 0 and k >= 0")
    return n


@dataclass(frozen=True)
class Dispersion:
    """Piecewise linear n + i k, without extrapolation."""

    wavelength_nm: tuple[float, ...]
    index: tuple[complex, ...]

    def __post_init__(self):
        w = tuple(self.wavelength_nm)
        n = tuple(_index(z) for z in self.index)
        if (
            len(w) < 2
            or len(w) != len(n)
            or not all(map(_positive, w))
            or any(b <= a for a, b in zip(w[:-1], w[1:], strict=True))
        ):
            raise ValueError(
                "Expected matching indices on increasing positive wavelengths"
            )
        object.__setattr__(self, "wavelength_nm", w)
        object.__setattr__(self, "index", n)

    def __call__(self, wavelength_nm):
        if not self.wavelength_nm[0] <= wavelength_nm <= self.wavelength_nm[-1]:
            raise ValueError("Requested wavelength outside material table")
        return complex(np.interp(wavelength_nm, self.wavelength_nm, self.index))


@dataclass(frozen=True)
class Layer:
    index: complex | Callable[[float], complex]
    thickness_nm: float

    def __post_init__(self):
        if not math.isfinite(self.thickness_nm) or self.thickness_nm < 0:
            raise ValueError("Expected finite nonnegative layer thickness")
        if not callable(self.index):
            _index(self.index)

    def at(self, wavelength_nm):
        return _index(self.index(wavelength_nm) if callable(self.index) else self.index)


@dataclass(frozen=True)
class Response:
    """Flux-normalized outgoing amplitudes, followed by power fractions."""

    r: complex
    t: complex
    R: float
    T: float
    A: float
    absorption_by_layer: tuple[float, ...]


def _channel(incident, exit_mode, layers, p):
    # For s use electric field and q. For p use magnetic field and q/n².
    # This agrees with the local reflected p basis in polarization.split.
    def admittance(n, q):
        return q / (n * n) if p else q

    yin = admittance(*incident)
    yout = admittance(*exit_mode)
    field, dual = 1 + 0j, yout
    boundaries = []
    for n, q, d in reversed(layers):
        y = admittance(n, q)
        phase = 1j * d * q
        # The backward layer matrix multiplied by exp(i delta). Its entries
        # only contain decaying exponentials even for an opaque film.
        half = -0.5 * complex(np.expm1(2 * phase))
        diag = 1 - half
        # At internal grazing incidence use the removable sin(delta)/q limit.
        off = half / y if q else -1j * d * (n * n if p else 1)
        next_flux = (field.conjugate() * dual).real
        field, dual = diag * field + off * dual, half * y * field + diag * dual
        norm = max(abs(field), abs(dual))
        if not _positive(norm):
            raise ArithmeticError("Ill-conditioned optical stack")
        field, dual = field / norm, dual / norm
        boundaries.append((cmath.exp(phase) / norm, next_flux))
    den = yin * field + dual
    r = (yin * field - dual) / den
    # Recover the forward power crossing each boundary from the net field
    # and its dual. This includes interference of counter-propagating waves.
    amplitude = 2 * yin / den
    previous = 1 - abs(r) ** 2
    absorption = []
    for factor, flux in reversed(boundaries):
        amplitude *= factor
        crossing = abs(amplitude) ** 2 * flux / yin
        if (
            not math.isfinite(crossing)
            or crossing > previous + 1e-10
            or crossing < -1e-10
        ):
            raise ArithmeticError("Invalid flux inside passive stack")
        absorption.append(max(0.0, previous - crossing))
        previous = crossing
    t = amplitude * math.sqrt(yout.real / yin)
    reflected, transmitted = abs(r) ** 2, abs(t) ** 2
    lost = 1 - reflected - transmitted
    if not math.isfinite(lost) or lost < -1e-10:
        raise ArithmeticError("Stack failed passive power balance")
    return Response(r, t, reflected, transmitted, max(0.0, lost), tuple(absorption))


def stack(layers, wavelength_nm, angle_deg=0, *, n_in=1.0, n_out=1.0):
    """Return (s,p) responses for layers ordered from incident to exit side.

    Half-spaces are transparent. Internal films may absorb or be evanescent.
    The returned t represents forward power and vanishes for evanescent exit.
    """
    if (
        not all(map(_positive, (wavelength_nm, n_in, n_out)))
        or not -90 < angle_deg < 90
    ):
        raise ValueError(
            "Expected positive wavelength and exterior indices, |angle| < 90"
        )
    theta = math.radians(angle_deg)
    u = abs(math.sin(theta))
    if u == 1:
        raise ValueError("Incidence rounds to grazing")
    transverse = n_in * u

    def longitudinal(n):
        if n == n_in:
            return n_in * math.cos(theta)
        # A rounded n_in*sin(theta) can land exactly on the exit index
        # on either side of the critical angle. Preserve the branch for
        # the supplied floating-point sine, including inside the stack.
        if n.imag == 0 and abs(n.real - transverse) <= 8 * math.ulp(n.real):
            q2 = Fraction(n.real) ** 2 - (Fraction(n_in) * Fraction(u)) ** 2
            return cmath.sqrt(float(q2))
        return cmath.sqrt((n - transverse) * (n + transverse))

    modes = []
    for layer in layers:
        n = layer.at(wavelength_nm)
        modes.append(
            (n, longitudinal(n), 2 * math.pi * layer.thickness_nm / wavelength_nm)
        )
    incident = (n_in, longitudinal(n_in))
    exit_mode = (n_out, longitudinal(n_out))
    return tuple(_channel(incident, exit_mode, modes, p) for p in (False, True))
