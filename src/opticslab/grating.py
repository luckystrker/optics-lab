"""Partial spatial coherence for a 50% duty, binary amplitude grating.

Sum diffraction orders as fields for each incident direction, then add
intensities over a centred, uniform disk in projected pupil coordinates.
"""

import numpy as np


def orders(field, sigma, frequency):
    """Highest potentially transmitted order and alias-free intensity FFT size."""
    radius = np.sqrt(field.q2[-1])
    limit = (1 + sigma) * radius / (field.wavelength_mm * frequency)
    m = int(np.floor(np.nextafter(limit, np.inf)))
    # Amplitude spans [-m, m], intensity spans [-2m, 2m].
    return m, 1 << (4 * m).bit_length()


def directions(sigma, samples):
    """Equal-area spiral on a quadrant, other quadrants by exact reflection."""
    if sigma == 0:
        return np.zeros(1), np.zeros(1)
    k = np.arange(samples)
    r = sigma * np.sqrt((k + 0.5) / samples)
    theta = (np.pi / 2) * np.mod(k * ((np.sqrt(5) - 1) / 2) + 0.5, 1)
    return r * np.cos(theta), r * np.sin(theta)


def _amplitude(field, q2):
    # Include coherent orders exactly on the geometric edge despite roundoff.
    edge = field.q2[-1]
    clipped = np.minimum(q2, edge)
    amp = np.interp(clipped, field.q2, field.amplitude)
    return np.where(q2 <= edge * (1 + 8 * np.finfo(float).eps), amp, 0.0)


def coefficients(field, sigma, directions_xy, frequency):
    """Intensity cosine series on a scale where a blank target gives unity."""
    u, v = directions_xy
    radius = np.sqrt(field.q2[-1])
    m, size = orders(field, sigma, frequency)
    if m == 0:
        return np.array([0.25])
    k = np.arange(-m, m + 1)
    mask = (k == 0) | (k % 2 != 0)
    # A centred binary amplitude mask has a DC term of 1/2.
    coeff = 0.5 * np.sinc(0.5 * k[mask])
    shift = field.wavelength_mm * frequency * k[mask]
    intensity = np.zeros(size)
    blank = 0.0
    batch = max(1, 2**17 // size)
    for start in range(0, len(u), batch):
        x = radius * u[start : start + batch, None]
        y = radius * v[start : start + batch, None]
        q2 = (x + shift) ** 2 + y**2
        amplitude = _amplitude(field, q2)
        blank += np.sum(amplitude[:, len(coeff) // 2] ** 2)
        waves = np.interp(q2, field.q2, field.waves)
        spectrum = np.zeros((len(x), 2 * m + 1), complex)
        spectrum[:, mask] = coeff * amplitude * np.exp(2j * np.pi * waves)
        # Reindexing the orders adds only a global phase to each field.
        image = np.fft.fft(spectrum, n=size)
        intensity += (abs(image) ** 2).sum(axis=0)
    if not blank > 0:
        raise ArithmeticError("No transmitted blank field")
    # Reflecting a source across x=0 reverses the image. Keep the even
    # intensity, including its even harmonics, before summing wavelengths.
    series = np.fft.rfft(intensity).real[: 2 * m + 1] / (size * blank)
    series[1:] *= 2
    return series


def _extremum(series, samples, j):
    """Evaluate the actual trigonometric polynomial at a refined extremum."""
    a, b, c = samples[j - 1], samples[j], samples[(j + 1) % len(samples)]
    denom = 2 * b - a - c
    offset = 0.5 * (c - a) / denom if denom else 0
    k = np.arange(len(series))
    step = 2 * np.pi / len(samples)
    angle = step * (j + offset)
    # A sampled quadratic is a seed. Refine on the actual intensity.
    # Stay within one sample of the selected extremum at flat peaks.
    for _ in range(3):
        curvature = (k**2 * series) @ np.cos(angle * k)
        if abs(curvature) <= np.finfo(float).eps * series[0]:
            break
        candidate = angle - ((k * series) @ np.sin(angle * k)) / curvature
        if abs(candidate - step * j) > step:
            break
        angle = candidate
    value = float(series @ np.cos(angle * k))
    if value < -1e-10 * series[0]:
        raise ArithmeticError("Negative predicted grating intensity")
    return max(0.0, value)


def measure(series, frequency, slit_mm):
    """Integrate intensity over a slit, then measure extrema and bar centres."""
    k = np.arange(len(series))
    c = series * np.sinc(k * frequency * slit_mm)
    # The extrema need not be complementary or at the nominal centres.
    n = 1 << (64 * (len(c) - 1)).bit_length()
    if len(c) == 1:
        low = high = float(c[0])
    else:
        samples = np.fft.irfft(c, n=n)
        low = _extremum(c, samples, np.argmin(samples))
        high = _extremum(c, samples, np.argmax(samples))
    bright = max(0.0, float(c.sum()))
    dark = max(0.0, float(c @ (-1.0) ** k))
    return dict(
        cycles_per_mm=frequency,
        mean_relative_to_blank=float(c[0]),
        min_relative_to_blank=low,
        max_relative_to_blank=high,
        square_ctf=(high - low) / (high + low),
        signed_bar_center=(bright - dark) / (bright + dark),
        cosine_relative_to_blank=c.tolist(),
    )


def image(fields, weights, source, frequencies, slit_mm):
    """Normalize angular illumination to the mean over the full pupil disk."""
    sigma = source.sigma
    x, y = directions(sigma, source.samples)
    bands, blank = [], []
    for field in fields:
        edge = field.q2[-1]
        # The full-aperture spectral weights already include throughput.
        # Apply the ratio of illuminated and full-disk mean apodization.
        full = np.trapezoid(field.amplitude**2, field.q2) / edge
        lit = np.mean(_amplitude(field, edge * (x**2 + y**2)) ** 2)
        blank.append(lit / full)
    detected = weights * blank
    detected /= detected.sum()
    for field, weight in zip(fields, detected, strict=True):
        bands.append(
            dict(
                wavelength_nm=field.wavelength_mm * 1e6,
                source_na=float(sigma * np.sqrt(field.q2[-1])),
                blank_weight=float(weight),
            )
        )
    rows = []
    for f in frequencies:
        parts = [coefficients(a, sigma, (x, y), f) for a in fields]
        total = np.zeros(max(map(len, parts)))
        for weight, part in zip(detected, parts, strict=True):
            total[: len(part)] += weight * part
        rows.append(measure(total, f, slit_mm))
    return dict(sigma=sigma, source_samples=len(x), bands=bands, contrast=rows)
