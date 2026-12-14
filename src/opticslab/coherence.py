"""Partial spatial coherence in a finite basis of scalar fields at one wavelength."""

from dataclasses import dataclass

import numpy as np

from . import wave


def factor(covariance, count):
    """Return B with B B† = E[a a†] to roundoff for the random coefficients a."""
    c = np.asarray(covariance, complex)
    if count < 1 or c.shape != (count, count) or not np.isfinite(c).all():
        raise ValueError("Expected one finite covariance row and column per field")
    scale = max(abs(c.real).max(), abs(c.imag).max())
    if scale == 0:
        return np.zeros((count, 0), complex)
    tol = 32 * np.finfo(float).eps * count
    c = c.real / scale + 1j * (c.imag / scale)
    if np.max(abs(c - c.conj().T)) > tol:
        raise ValueError("Coefficient covariance must be Hermitian")
    eigenvalues, vectors = np.linalg.eigh((c + c.conj().T) / 2)
    if eigenvalues[0] < -tol:
        raise ValueError("Coefficient covariance must be positive semidefinite")
    keep = eigenvalues > 0
    return vectors[:, keep] * (np.sqrt(eigenvalues[keep]) * np.sqrt(scale))


@dataclass(frozen=True)
class Intensity:
    intensity: np.ndarray
    pitch_yx_um: tuple[float, float]
    input_norm2: float
    output_norm2: float
    window_norm2: float


def propagate(
    fields,
    covariance,
    pitch_um,
    wavelength_nm,
    *,
    distance_mm=None,
    focal_mm=None,
    padding=2,
):
    """Mean squared amplitude in a parallel plane or the paraxial focal plane.

    For E = sum_i a_i U_i specify C_ij = <a_i conj(a_j)>.
    Norms are in discrete sample units. No normalization of input fields.
    """
    u = np.asarray(fields, complex)
    if u.ndim != 3 or not len(u) or min(u.shape[1:]) < 2 or not np.isfinite(u).all():
        raise ValueError("Expected a finite stack of rectangular fields")
    if (distance_mm is None) == (focal_mm is None):
        raise ValueError("Choose exactly one propagation plane")
    b = factor(covariance, len(u))
    if not (
        0 < pitch_um < np.inf
        and 0 < wavelength_nm < np.inf
        and type(padding) is int
        and padding >= 1
    ):
        raise ValueError("Invalid pitch, wavelength or padding")
    ny, nx = u.shape[1:]
    if focal_mm is not None:
        if not (0 < focal_mm < np.inf and padding >= 2):
            raise ValueError("Expected positive focal length and padding >= 2")
        ny, nx = ny * padding, nx * padding
        scale = wavelength_nm * focal_mm / pitch_um
        if not 0 < scale < np.inf:
            raise ValueError("Focal scale outside numeric range")
        pitch = (scale / ny, scale / nx)
    else:
        if not 0 <= distance_mm < np.inf:
            raise ValueError("Expected nonnegative finite propagation distance")
        pitch = (pitch_um, pitch_um)
    total = np.zeros((ny, nx))
    incident = outgoing = 0.0
    for coefficients in b.T:
        mode = np.tensordot(coefficients, u, axes=1)
        if focal_mm is None:
            out = wave.propagate(
                mode, pitch_um, wavelength_nm, distance_mm, padding=padding
            )
            incident += out.input_norm2
            outgoing += out.output_norm2
            total += abs(out.field) ** 2
        else:
            incident += float(np.sum(abs(mode) ** 2))
            intensity = wave._focal_intensity(
                wave._samples(mode, pitch_um, wavelength_nm, padding, 2)
            )
            outgoing += float(intensity.sum())
            total += intensity
    if not np.isfinite([incident, outgoing]).all():
        raise ValueError("Field power outside numeric range")
    return Intensity(total, pitch, incident, outgoing, float(total.sum()))
