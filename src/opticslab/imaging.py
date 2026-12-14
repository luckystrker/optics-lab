"""Paraxial through-focus imaging of a distant or finite axial point in air."""

from dataclasses import dataclass

import numpy as np

from . import eye, films, wave


@dataclass(frozen=True)
class Zone:
    """Concentric pupil zone ending at a fraction of the full pupil radius."""

    outer_radius: float
    layers: tuple[films.Layer, ...] = ()


def _grid(pupil_mm, samples):
    if type(samples) is not int or samples < 8 or not 0 < pupil_mm < np.inf:
        raise ValueError("Expected a positive pupil and at least eight grid samples")
    pitch_um = 1000 * pupil_mm / (samples - 2)
    x = (np.arange(samples) - samples // 2) * pitch_um / 1000
    return pitch_um, np.hypot(x[:, None], x[None, :])


def _mask(radius, pupil_mm, zones, wavelength_nm):
    if not 0 < wavelength_nm < np.inf:
        raise ValueError("Expected a positive finite wavelength")
    mask = np.zeros(radius.shape, complex)
    last = 0.0
    with np.errstate(under="ignore"):
        for zone in zones:
            if not last < zone.outer_radius <= 1:
                raise ValueError("Zone boundaries must increase and end at one")
            region = radius <= zone.outer_radius * (pupil_mm / 2)
            if last:
                region &= radius > last * (pupil_mm / 2)
            if not region.any():
                raise ValueError("Empty pupil zone. Increase grid resolution")
            s, _ = films.stack(zone.layers, wavelength_nm)
            # Stack t includes propagation between its surfaces. Compare all
            # zones at one plane, removing the displaced air path in each.
            path = sum(layer.thickness_nm for layer in zone.layers)
            mask[region] = s.t * np.exp(-2j * np.pi * path / wavelength_nm)
            last = zone.outer_radius
    if last != 1:
        raise ValueError("Pupil zones must end at one")
    return mask


def _defocus(radius, pitch_um, pupil_mm, wavelength_nm, distance_mm, focus_dpt):
    if not (0 < distance_mm < np.inf and 0 <= focus_dpt < np.inf):
        raise ValueError("Invalid distance or focus")
    delta = 1000 / distance_mm - focus_dpt
    # Maximum adjacent phase change inside the clear aperture.
    if abs(delta) * pupil_mm * pitch_um >= wavelength_nm:
        raise ValueError("Undersampled defocus phase. Increase grid resolution")
    return np.exp(1j * np.pi * 1000 * delta / wavelength_nm * radius**2)


def pupil_field(
    pupil_mm, samples, wavelength_nm, distance_mm, focus_dpt, *, zones=(Zone(1),)
):
    """Return the complex pupil and pitch in um for wave.diffraction."""
    pitch, radius = _grid(pupil_mm, samples)
    mask = _mask(radius, pupil_mm, zones, wavelength_nm)
    return mask * _defocus(
        radius, pitch, pupil_mm, wavelength_nm, distance_mm, focus_dpt
    ), pitch


def _geometric(pupil_mm, distance_mm, dpt, freq):
    # The horizontal marginal of a uniform disk is proportional to
    # sqrt(1-x²). Use Gauss-Chebyshev (second kind) nodes. The two
    # vertical samples on each chord also integrate y² exactly for RMS.
    phase = np.pi * pupil_mm * abs(dpt - 1000 / distance_mm) * freq.max()
    if not phase < 8192:
        raise ValueError("Geometric comparison exceeds the sampling budget")
    count = 32 + int(np.ceil(phase))
    theta = np.arange(1, count + 1) * np.pi / (count + 1)
    weights = np.sin(theta) ** 2 / (count + 1)
    xy = pupil_mm / 2 * np.column_stack((np.cos(theta), np.sin(theta) / np.sqrt(3)))
    _, rms, mtf = eye.point(
        np.vstack((xy, xy * [1, -1])), np.tile(weights, 2), distance_mm, dpt, freq
    )
    return rms, mtf


def through_focus(
    pupil_mm,
    samples,
    distance_mm,
    focus_dpt,
    cycles_per_mrad,
    bands,
    *,
    zones=(Zone(1),),
):
    """Combine incoherent spectral OTFs on a common angular frequency axis.

    Each band is (vacuum wavelength in nm, incident detector-weighted power).
    The geometric comparison uses the uncoated pupil at the same diameter.
    """
    if not 0 < distance_mm < np.inf:
        raise ValueError("Expected positive finite object distance")
    focus = np.asarray(focus_dpt, float)
    freq = np.asarray(cycles_per_mrad, float)
    spectrum = np.asarray(bands, float)
    if (
        spectrum.ndim != 2
        or spectrum.shape[1] != 2
        or not spectrum.size
        or not np.isfinite(spectrum).all()
        or (spectrum <= 0).any()
        or not np.isfinite(spectrum[:, 1].sum())
        or any(
            v.ndim != 1 or not v.size or not np.isfinite(v).all() or (v < 0).any()
            for v in (focus, freq)
        )
    ):
        raise ValueError(
            "Expected positive bands and nonnegative focus and frequency grids"
        )
    pitch, radius = _grid(pupil_mm, samples)
    clear_count = int((radius <= pupil_mm / 2).sum())
    otf = np.zeros((len(focus), len(freq)), complex)
    axial = np.zeros(len(focus))
    throughput = 0.0
    components = []
    zones = tuple(zones)
    # For equal integrated power the clear angular peak scales as 1/lambda².
    peak_weights = spectrum[:, 1] * (spectrum[:, 0].min() / spectrum[:, 0]) ** 2
    peak_weights /= peak_weights.sum()
    for (wavelength, incident), peak_weight in zip(spectrum, peak_weights, strict=True):
        weight = incident / spectrum[:, 1].sum()
        mask = _mask(radius, pupil_mm, zones, wavelength)
        passed = float((abs(mask) ** 2).sum() / clear_count)
        throughput += weight * passed
        components.append({"wavelength_nm": float(wavelength), "transmission": passed})
        if passed == 0:
            continue
        for i, dpt in enumerate(focus):
            field = mask * _defocus(
                radius, pitch, pupil_mm, wavelength, distance_mm, dpt
            )
            axial[i] += peak_weight * abs(field.sum() / clear_count) ** 2
            # 1 mm focal length converts micrometres to paraxial mrad.
            result = wave.diffraction(field, pitch, wavelength, 1.0)
            # Include the exact zero at a full grid shift. The padded
            # autocorrelation vanishes there and at all larger separations.
            positive = result.otf[samples, samples:]
            grid = np.arange(samples + 1) * result.frequency_step_per_mm / 1000
            otf[i] += (
                weight
                * passed
                * np.interp(freq, grid, np.append(positive, 0j), right=0j)
            )
    rows = []
    for i, dpt in enumerate(focus):
        rms, mtf = _geometric(pupil_mm, distance_mm, dpt, freq)
        rows.append(
            {
                "focus_dpt": float(dpt),
                "clear_geometric_rms_mrad": rms,
                "clear_geometric_mtf": mtf.tolist(),
                "wave_mtf": (abs(otf[i]) / throughput).tolist() if throughput else None,
                "relative_axial_intensity": float(axial[i]),
            }
        )
    return {
        "throughput": float(throughput),
        "bands": components,
        "pitch_um": pitch,
        "cycles_per_mrad": freq.tolist(),
        "samples": rows,
    }
