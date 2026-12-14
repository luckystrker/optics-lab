"""Black-glass front reflection. Infer a single effective real n at 7.5 degrees."""

import numpy as np

from .. import films
from ..interface import boundary


def reflectance(index, angle):
    row = boundary(1, index, np.sin(np.deg2rad(angle)))
    return 1 - 0.5 * (row.ts + row.tp)


def fit_index(angle, reading):
    lo, hi = 1.0, 3.0
    if not 0 < reading < reflectance(hi, angle):
        raise ValueError("Calibration outside the glass index bracket")
    for _ in range(55):
        mid = (lo + hi) / 2
        if reflectance(mid, angle) < reading:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def packet_run(index, angle, wavelength, paths, seed):
    from ..jobs import Scene3D

    theta = np.deg2rad(angle)
    x, z = float(np.sin(theta)), float(np.cos(theta))
    # Separate the first reflection from all other paths. A short absorption
    # length removes the far face of this synthetic half-space surrogate.
    job = Scene3D(
        operation="scene3d",
        paths=paths,
        wavelength_nm=wavelength,
        seed=seed,
        beams=[
            dict(
                name="source",
                power_w=1,
                center_mm=[-50 * x, 0, 50 * z],
                normal=[x, 0, -z],
                polarization=dict(field_real=[1, 0], field_imag=[0, 1]),
            )
        ],
        elements=[
            dict(
                kind="block",
                name="glass",
                center_mm=[0, 0, -2.5],
                normal=[0, 0, 1],
                size_mm=[20, 20, 5],
                n=index,
                absorption_per_m=5000,
            ),
            dict(
                kind="detector",
                name="detector",
                center_mm=[50 * x, 0, 50 * z],
                normal=[x, 0, z],
                size_mm=[2, 2],
                pixels_xy=[1, 1],
            ),
        ],
        routes=[
            dict(
                name="front",
                detector="detector",
                via=[dict(element="glass", event="reflected")],
            )
        ],
    )
    out = job.solve()
    if abs(out["ledger_residual_w"]) > 1e-12 or any(
        out["power_w"][k] for k in ("geometry_unresolved", "event_limit", "escaped")
    ):
        raise ArithmeticError("Unresolved reflection control")
    return out["routes"]["front"]["power_w"]


def run(data, refine):
    from . import compare

    zero = np.interp(data["plot_x_px"], data["axis_x_px"], data["zero_y_px"])
    top = np.interp(data["plot_x_px"], data["axis_x_px"], data["top_y_px"])
    scale = data["top_reflectance"] / (zero - top)
    obs = (zero - data["plot_y_px"]) * scale
    angles = data["angles_deg"]
    index = fit_index(angles[0], obs[0])
    # Perturb the ordinate used for calibration by one raster pixel.
    # This is a sensitivity test, not a statistical uncertainty model.
    bounds = [fit_index(angles[0], obs[0] + sign * scale[0]) for sign in (-1, 1)]
    rows = []
    paths = 65536 if refine else 16384
    for i, (angle, value) in enumerate(zip(angles, obs, strict=True)):
        predicted = reflectance(index, angle)
        s, p = films.stack([], data["wavelength_nm"], angle, n_in=1, n_out=index)
        packet = packet_run(index, angle, data["wavelength_nm"], paths, 1234 + i)
        se = float(np.sqrt(predicted * (1 - predicted) / paths))
        rows.append(
            dict(
                angle_deg=angle,
                split="held_out" if i else "calibration",
                observed=float(value),
                predicted=predicted,
                calibration_pixel_range=[reflectance(n, angle) for n in bounds],
                bare_stack=(s.R + p.R) / 2,
                packet=packet,
                packet_se=se,
                packet_z=(packet - predicted) / se,
            )
        )
    return dict(
        metric="reflected fraction",
        effective_index=index,
        paths_per_angle=paths,
        fraction_per_plot_pixel=float(scale.mean()),
        limitation="Solid curve digitization, unknown extinction and angular aperture. Packet and bare stack agreement are numerical controls.",
        **compare(rows),
    )
