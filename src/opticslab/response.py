"""Incoherent imaging with a radial scalar pupil in direction-cosine space."""

from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class Spread:
    """Linear line-spread masses folded onto x >= 0 and a radial PSF cut."""

    cutoff: float
    line: np.ndarray
    step_mm: float
    intensity: np.ndarray
    flat_peak: float
    parseval_error: float

    def transfer(self, frequencies):
        """Real signed OTF at arbitrary image frequencies, in cycles/mm."""
        freq = np.asarray(frequencies, float)
        result = np.zeros_like(freq)
        valid = np.flatnonzero(freq < self.cutoff)
        x = np.arange(len(self.line)) * (np.pi / self.cutoff)
        # Work in blocks even for a long square-wave harmonic series.
        for i in range(0, len(valid), 128):
            j = valid[i : i + 128]
            result[j] = np.sum(np.cos(freq[j, None] * x) * self.line, axis=1)
        return result


def spread(q2, amplitude, waves, wavelength_mm, samples):
    """Fourier-transform a sampled angular pupil without storing a full PSF.

    The radial grid uses squared sine of the image-space angle. A scalar
    power convention gives unit integral in the image plane. Sampling the
    pupil at cell centres changes only a phase in the output field.
    """
    na = np.sqrt(q2[-1])
    dq = 2 * na / samples
    u = (np.arange(samples) - (samples - 1) * 0.5) * dq
    line = np.zeros(2 * samples)
    projected = np.zeros(samples, complex)
    power = 0.0
    flat = 0.0
    for j in range(0, samples, 64):
        r2 = u[None, :] ** 2 + u[j : j + 64, None] ** 2
        a = np.interp(r2, q2, amplitude, right=0.0)
        phase = np.interp(r2, q2, waves)
        field = a * np.exp(2j * np.pi * phase)
        projected += field.sum(axis=0)
        power += (a**2).sum()
        flat += a.sum()
        # Parseval in the unobserved dimension. Twice the pupil width
        # separates the two ends of the OTF support for linear correlation.
        line += (abs(np.fft.fft(field, n=2 * samples, axis=1)) ** 2).sum(axis=0)
    if not power > 0:
        raise ArithmeticError("No transmitted pupil power")
    line /= power * 2 * samples
    folded = line[: samples + 1].copy()
    folded[1:-1] += line[:samples:-1]
    # The y sum gives the complex axial section before the last transform.
    # Oversample only that section for the half-maximum crossing.
    cutoff = 2 * na / wavelength_mm
    pad = 32
    scale = (dq / wavelength_mm) ** 2 / power
    intensity = (
        abs(np.fft.fft(projected, n=pad * samples)[: pad * samples // 2 + 1]) ** 2
        * scale
    )
    return Spread(
        float(cutoff),
        folded,
        float(1 / (pad * cutoff)),
        intensity,
        float(flat**2 * scale),
        float(abs(folded.sum() - 1)),
    )


def profile(spreads, weights):
    """Combine incoherent PSFs on one physical radius grid before measuring width."""
    step = min(s.step_mm for s in spreads)
    extent = min(s.step_mm * (len(s.intensity) - 1) for s in spreads)
    r = np.arange(int(np.floor(extent / step)) + 1) * step
    psf = np.zeros_like(r)
    flat = 0.0
    for s, weight in zip(spreads, weights, strict=True):
        psf += weight * np.interp(
            r, s.step_mm * np.arange(len(s.intensity)), s.intensity
        )
        flat += weight * s.flat_peak
    peak = np.argmax(psf)
    below = np.flatnonzero(psf <= psf[0] * 0.5)
    width = None
    if peak == 0 and psf[0] > 0 and len(below):
        j = below[0]
        t = (psf[j - 1] - psf[0] * 0.5) / (psf[j - 1] - psf[j])
        width = float(2 * (r[j - 1] + t * step) * 1000)
    # Keep eight radial points per shortest transmitted intensity period
    # across the full Fourier window, including peaks displaced by defocus.
    stride = 4
    return dict(
        axial_relative_to_flat=float(psf[0] / flat),
        peak_radius_um=float(r[peak] * 1000),
        fwhm_um=width,
        peak_density_per_mm2=float(psf[peak]),
        step_um=float(step * stride * 1000),
        radial_density_per_mm2=psf[::stride].tolist(),
    )


def harmonics(frequency, cutoff, samples):
    """Positive odd harmonics of a 50% duty square target inside the passband."""
    if frequency < cutoff / samples:
        raise ValueError(
            "The image window must span one target period. Increase samples or frequency."
        )
    return np.arange(1, max(2, int(np.ceil(cutoff / frequency))), 2)


def square(indices, response):
    """Signed contrast at bar centres and peak-to-trough Michelson contrast."""
    # For equal-width black and white bars the modulated term is antisymmetric
    # after half a period. The extrema can move away from the bar centres.
    terms = response * ((4 / np.pi) * (-1.0) ** (indices // 2) / indices)
    center = float(terms.sum())
    if len(terms) == 1:
        return center, abs(center)
    size = 1 << (int(indices[-1]) * 64).bit_length()
    spectrum = np.zeros(size // 2 + 1)
    spectrum[indices] = terms * (size // 2)
    pattern = np.fft.irfft(spectrum, n=size)
    j = np.argmax(pattern)
    a, b, c = pattern[j - 1], pattern[j], pattern[(j + 1) % size]
    peak = b
    if 2 * b > a + c:
        peak += (c - a) ** 2 / (8 * (2 * b - a - c))
    return center, float(peak)


def contrasts(spreads, weights, frequencies, slit_mm):
    """Sum OTFs by detected power before slit integration and magnitudes."""
    cutoff = max(s.cutoff for s in spreads)
    rows = []
    for frequency in frequencies:
        k = harmonics(frequency, cutoff, len(spreads[0].line) - 1)
        f = frequency * k
        otf = sum(w * s.transfer(f) for w, s in zip(weights, spreads, strict=True))
        detected = otf * np.sinc(f * slit_mm)
        center, peak = square(k, detected)
        rows.append(
            dict(
                cycles_per_mm=frequency,
                optical_otf=float(otf[0]),
                optical_mtf=float(abs(otf[0])),
                detected_otf=float(detected[0]),
                detected_mtf=float(abs(detected[0])),
                signed_bar_center=center,
                square_ctf=peak,
            )
        )
    return rows
