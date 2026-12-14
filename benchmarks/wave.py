"""Convergence against analytic controls. Run from the repository root."""

import json

import numpy as np

from opticslab import __version__
from opticslab.wave import circular_pupil, diffraction, propagate


def measure(n):
    pitch = 1200 / n
    pupil = circular_pupil(n, pitch, 0.96)
    im = diffraction(pupil, pitch, 500, 40)
    f = np.arange(n) * im.frequency_step_per_mm
    u = np.minimum(f / 48.0, 1.0)
    expected = 2 / np.pi * (np.arccos(u) - u * np.sqrt(1 - u**2))

    # Fixed physical window. Change only the number of grid samples.
    pitch = 600 / n
    x = (np.arange(n) - n // 2) * pitch
    field = np.exp(-(x[:, None] ** 2 + x[None, :] ** 2) / 30**2)
    result = propagate(field, pitch, 500, 10, padding=2)
    intensity = abs(result.field) ** 2
    radius = 2 * np.sqrt(np.sum(intensity * x[None, :] ** 2) / np.sum(intensity))
    reference = 30 * np.hypot(1, 10000 * 0.5 / (np.pi * 30**2))
    return {
        "grid_side": n,
        "max_mtf_error": float(abs(im.mtf[n, n:] - expected).max()),
        "parseval_error": abs(im.parseval_ratio - 1),
        "beam_radius_um": float(radius),
        "paraxial_radius_um": float(reference),
        "relative_axial_flux_error": abs(
            result.output_axial_flux / result.input_axial_flux - 1
        ),
    }


if __name__ == "__main__":
    print(
        json.dumps(
            {
                "optics_lab": __version__,
                "numpy": np.__version__,
                "cases": [measure(n) for n in (64, 128, 256, 512)],
            },
            indent=2,
            allow_nan=False,
        )
    )
