"""Integrate supplied spectra and model lossless parallel plates."""

import numpy as np

from .interface import boundary


def xyz(wave, cmf, radiance):
    """Absolute XYZ with photopic Y in cd/m². Do not normalize the input."""
    wave, cmf, radiance = (np.asarray(a, float) for a in (wave, cmf, radiance))
    if (
        wave.ndim != 1
        or len(wave) < 2
        or np.any(np.diff(wave) <= 0)
        or cmf.shape != (len(wave), 3)
        or radiance.shape != wave.shape
        or any(not np.isfinite(a).all() or (a < 0).any() for a in (wave, cmf, radiance))
    ):
        raise ValueError("Invalid spectral samples")
    return 683 * np.trapezoid(cmf * radiance[:, None], wave, axis=0)


def _interface_transmission(wave_index, angle_deg):
    if not -90 < angle_deg < 90:
        raise ValueError("Angle must be in the incident hemisphere")
    index = np.asarray(wave_index, float)
    if (
        index.ndim != 1
        or not len(index)
        or not np.isfinite(index).all()
        or np.any(index < 1)
    ):
        raise ValueError("Expected glass indices at each wavelength")
    sin_i = np.sin(np.deg2rad(angle_deg))
    if abs(sin_i) >= 1:
        raise ValueError("Incidence too close to grazing for the sampled direction")
    t = []
    for n in index:
        hit = boundary(1, n, sin_i)
        t.append([hit.ts, hit.tp])
    return np.array(t)


def incoherent_plate(wave_index, angle_deg):
    """Transmission and reflection including every round trip in lossless glass.

    Parallel faces in air, unpolarized incidence, all emerging beams collected.
    Each polarization has total transmission t²/(1-(1-t)²) = t/(2-t).
    """
    t = _interface_transmission(wave_index, angle_deg)
    transmission = (t / (2 - t)).mean(axis=1)
    return transmission, 1 - transmission


def plate(wave_index, angle_deg):
    """Parallel air/glass/air plate. Fractions of unpolarized incident power.

    No absorption, coatings, interference or subsequent internal bounces.
    The second reflected beam remains separately accounted for.
    """
    t = _interface_transmission(wave_index, angle_deg)
    # Reverse interface has identical power transmission for each polarization.
    return (t * t).mean(1), (1 - t).mean(1), (t * (1 - t)).mean(1)


def detector_interval(calibration, reading):
    """Bound luminance with a linear, V(lambda)-matched detector.

    One calibration standard. Bounds are absolute limits, not standard errors.
    The two acquisitions are assumed to share the same response and gain.
    """

    def signal(row):
        if not row["id"] or not -90 < row["angle_deg"] < 90:
            raise ValueError("Invalid acquisition geometry")
        raw, dark, span, exposure, limit = (
            row[k]
            for k in (
                "raw_dn",
                "dark_dn",
                "net_error_dn",
                "exposure_ms",
                "saturation_dn",
            )
        )
        if (
            not np.isfinite([raw, dark, span, exposure, limit]).all()
            or exposure <= 0
            or raw >= limit
            or min(dark, span) < 0
            or raw - dark <= span
        ):
            raise ValueError("Saturated, invalid or unresolved detector reading")
        return (raw - dark - span) / exposure, (raw - dark + span) / exposure

    if calibration["id"] == reading["id"]:
        raise ValueError("Calibration and evaluation must use separate acquisitions")
    std, err = calibration["reference_cd_m2"], calibration["reference_error_cd_m2"]
    if not np.isfinite([std, err]).all() or not 0 <= err < std:
        raise ValueError("Invalid calibration standard")
    lo, hi = signal(calibration)
    low, high = signal(reading)
    return low * (std - err) / hi, high * (std + err) / lo
