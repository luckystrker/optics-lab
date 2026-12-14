"""Monochromatic scalar fields on square-pitch grids, indexed [y, x]."""

from dataclasses import dataclass

import numpy as np


def _samples(field, pitch_um, wavelength_nm, padding, minimum):
    a = np.asarray(field, dtype=np.complex128)
    if a.ndim != 2 or min(a.shape) < 2 or not np.isfinite(a).all():
        raise ValueError(
            "Expected a finite 2D field with at least two rows and columns"
        )
    if type(padding) is not int or padding < minimum:
        raise ValueError(f"Expected an integer padding factor >= {minimum}")
    if not (0 < pitch_um < np.inf and 0 < wavelength_nm < np.inf):
        raise ValueError("Expected positive finite pitch and wavelength")
    if padding == 1:
        return a
    # Match the central sample even when an odd grid becomes even.
    before = [n * padding // 2 - n // 2 for n in a.shape]
    return np.pad(
        a, [(b, n * (padding - 1) - b) for b, n in zip(before, a.shape, strict=True)]
    )


@dataclass(frozen=True)
class Propagation:
    field: np.ndarray
    input_norm2: float
    output_norm2: float
    cropped_norm2: float
    evanescent_norm2: float
    input_axial_flux: float
    output_axial_flux: float


def propagate(field, pitch_um, wavelength_nm, distance_mm, *, padding=1):
    """Forward angular spectrum propagation in a homogeneous medium.

    Wavelength is in the medium. The time convention is exp(-i omega t).
    Padding expands the periodic domain. Return the original central window.
    Norms are sums of squared amplitudes. Relative axial flux weights each
    propagating mode by its direction cosine, with no evanescent contribution.
    """
    if not 0 <= distance_mm < np.inf:
        raise ValueError("Expected a finite nonnegative propagation distance")
    a = _samples(field, pitch_um, wavelength_nm, padding, 1)
    ny, nx = a.shape
    dy, dx = np.shape(field)
    wavelength_um = wavelength_nm * 1e-3
    fx = np.fft.fftfreq(nx, d=pitch_um)
    fy = np.fft.fftfreq(ny, d=pitch_um)
    rho = np.hypot(fx[None, :], fy[:, None]) * wavelength_um
    # Principal square root has positive imaginary part beyond cutoff.
    longitudinal = np.sqrt(((1 - rho) * (1 + rho)).astype(complex))
    spectrum = np.fft.fft2(a, norm="ortho")
    phase = (2 * np.pi * 1000 * distance_mm / wavelength_um) * longitudinal
    if not np.isfinite(phase).all():
        raise ValueError("Propagation phase outside numeric range")
    with np.errstate(under="ignore"):
        output = np.fft.ifft2(spectrum * np.exp(1j * phase), norm="ortho")
    y, x = ny // 2 - dy // 2, nx // 2 - dx // 2
    crop = output[y : y + dy, x : x + dx].copy()
    weights = longitudinal.real
    incident = abs(spectrum) ** 2
    # Re-transform the spatial result to check the full forward/inverse pair.
    outgoing = abs(np.fft.fft2(output, norm="ortho")) ** 2
    return Propagation(
        field=crop,
        input_norm2=float(np.sum(abs(a) ** 2)),
        output_norm2=float(np.sum(abs(output) ** 2)),
        cropped_norm2=float(np.sum(abs(crop) ** 2)),
        evanescent_norm2=float(incident[rho > 1].sum()),
        input_axial_flux=float((incident * weights).sum()),
        output_axial_flux=float((outgoing * weights).sum()),
    )


@dataclass(frozen=True)
class Diffraction:
    psf: np.ndarray
    otf: np.ndarray
    image_pitch_um: tuple[float, float]
    frequency_step_per_mm: float
    parseval_ratio: float

    @property
    def mtf(self):
        return abs(self.otf)


def _focal_intensity(a):
    """Unnormalized mean-square samples of one coherent mode."""
    amplitude = np.fft.fftshift(np.fft.fft2(np.fft.ifftshift(a), norm="ortho"))
    return abs(amplitude) ** 2


def diffraction(pupil, pitch_um, wavelength_nm, focal_mm, *, padding=2):
    """Paraxial focal-plane intensity PSF and incoherent optical transfer.

    The pupil is complex amplitude including any aberration phase. Use at
    least 2x padding to prevent circular overlap in pupil autocorrelation.
    Both arrays use centered coordinates. Image spacing is (dy, dx).
    """
    if not 0 < focal_mm < np.inf:
        raise ValueError("Expected a finite positive focal length")
    a = _samples(pupil, pitch_um, wavelength_nm, padding, 2)
    power = np.sum(abs(a) ** 2)
    if power <= 0 or not np.isfinite(power):
        raise ValueError("Expected finite nonzero pupil energy")
    intensity = _focal_intensity(a)
    total = intensity.sum()
    psf = intensity / total
    otf = np.fft.fftshift(np.fft.fft2(np.fft.ifftshift(psf)))
    # wavelength_nm * focal_mm in um^2.
    scale = wavelength_nm * focal_mm / pitch_um
    if not 0 < scale < np.inf:
        raise ValueError("Focal scale outside numeric range")
    ny, nx = a.shape
    return Diffraction(
        psf, otf, (scale / ny, scale / nx), 1000 / scale, float(total / power)
    )


def circular_pupil(samples, pitch_um, diameter_mm):
    """Hard circular aperture sampled at pixel centers, centered at samples//2."""
    if (
        type(samples) is not int
        or samples < 2
        or not 0 < pitch_um < np.inf
        or not 0 < diameter_mm < np.inf
        or diameter_mm * 1000 >= samples * pitch_um
    ):
        raise ValueError("Expected a positive diameter smaller than the grid width")
    q = (np.arange(samples) - samples // 2) * pitch_um
    return np.hypot(q[:, None], q[None, :]) <= 500 * diameter_mm
