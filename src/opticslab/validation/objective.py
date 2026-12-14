"""Reconstruct the BBC Mechau objective with the traced geometry and packet kernels."""

import numpy as np

from .. import axial


def prescription(data):
    """Convert the published spherical faces to ordinary lens groups."""
    from ..jobs import Lens

    z = np.cumsum([0.0, *data["spacings_mm"]])
    # Splitting across the long air space avoids extrapolating the smaller
    # rear group to the radius of the front group.
    return [
        Lens(
            name=name,
            kind="lens",
            center_mm=[0, 0, 0],
            normal=[0, 0, 1],
            radius_mm=radius,
            indices=data["indices"][a : b - 1],
            faces=[
                dict(z_mm=v, curvature_per_mm=1 / r)
                for r, v in zip(data["radii_mm"][a:b], z[a:b], strict=True)
            ],
        )
        for name, a, b, radius in [("front", 0, 3, 35.6), ("rear", 3, 7, 30.0)]
    ]


def rays(data, h, source=np.inf):
    fan = axial.trace(prescription(data), h, source)
    return fan.x, fan.slope, fan.transmission


def modulation(radius, weights, period, bins=256):
    """Peak-to-trough response over a period of a 50% duty square pattern.

    Each ray ring projects to an arcsine distribution along the scan axis.
    Fold the distribution by period, then slide a half-period bright bar.
    """
    r = np.abs(radius)
    count = int(np.ceil(r.max() / period)) + 1
    edges = np.arange(-count * bins, count * bins + 1) * period / bins
    cdf = np.zeros(len(edges))
    for k in range(0, len(r), 128):
        chunk = r[k : k + 128, None]
        fraction = np.clip(edges / np.maximum(chunk, 1e-30), -1, 1)
        cdf += np.sum(
            weights[k : k + 128, None] * (0.5 + np.arcsin(fraction) / np.pi), axis=0
        )
    folded = np.diff(cdf).reshape(-1, bins).sum(axis=0)
    sums = np.convolve(np.tile(folded, 2), np.ones(bins // 2), mode="valid")[:bins]
    return float((sums.max() - sums.min()) / (sums.max() + sums.min()))


def run(data, refine):
    h = np.array([0.0001, 17.5, 35.0])
    x, s, _ = rays(data, h)
    foci = -x / s
    c = s[0] / h[0]
    predictions = dict(
        back_focus_mm=foci[0],
        effective_focal_mm=-1 / c,
        longitudinal_35_mm=foci[2] - foci[0],
        longitudinal_17_5_mm=foci[1] - foci[0],
    )
    references = {
        k: dict(
            published_mm=v,
            predicted_mm=float(predictions[k]),
            residual_mm=float(predictions[k] - v),
        )
        for k, v in data["computed"].items()
    }
    # For equal exterior media the paraxial matrix has det=1. Imaging
    # at magnification -1/m requires C*u + D = -m.
    _, s2, _ = rays(data, h[:1], 1.0)
    d = s2[0] / h[0] - c
    distance = (-data["object_image_ratio"] - d) / c
    nr, bins = (1024, 512) if refine else (512, 256)
    r = 35 * np.sqrt((np.arange(nr) + 0.5) / nr)
    period = 2 * data["element_width_mm"]

    def contrast(source):
        x, s, w = rays(data, r, source)
        w /= (1 + (r / source) ** 2) ** 2
        focus = -np.sum(w * x * s) / np.sum(w * s * s)
        spot = x + focus * s
        return dict(
            focus_from_last_mm=float(focus),
            rms_radius_mm=float(np.sqrt(np.average(spot**2, weights=w))),
            modulation=modulation(spot, w, period, bins),
            defocus=[
                dict(
                    offset_mm=dz, modulation=modulation(spot + dz * s, w, period, bins)
                )
                for dz in [-0.25, -0.1, 0.1, 0.25]
            ],
        )

    bench = contrast(distance)
    # Diagnostic only. Do not select the focus using the observed contrast.
    x, s, w = rays(data, r, distance)
    w /= (1 + (r / distance) ** 2) ** 2
    scan = []
    for offset in np.arange(-1.5, 1.51, 0.1):
        spot = x + (bench["focus_from_last_mm"] + offset) * s
        scan.append(
            dict(
                offset_mm=round(float(offset), 2),
                modulation=modulation(spot, w, period, 128),
            )
        )

    return dict(
        ray_reference=references,
        object_distance_mm=float(distance),
        rings=nr,
        focus_scan=scan,
        phase_bins=bins,
        metric="square-wave contrast",
        period_mm=period,
        bench=bench,
        wave=wave_study(data, distance, refine),
        collimated_control=contrast(np.inf),
        observed=data["square_modulation"],
        residual=bench["modulation"] - data["square_modulation"],
        limitation="Conditional estimate only. Approximate conjugate, assumed RMS focus, fixed real indices, geometric rings, direct paths, no detector, diffraction or blue spectral response. Table 3 is computed.",
    )


def blue_indices(data):
    """Illustrative dispersion only. Rear glass families are assumptions."""
    # Interpolate the two Table 1 glass indices linearly in 1/lambda^2.
    H, F = 396.847, 486.134
    t = (data["use_band_nm"] ** -2 - F**-2) / (H**-2 - F**-2)
    crown, flint = [nF + t * (nH - nF) for nH, nF in data["front_HF"]]
    n1, n2, _, n3, _, n4 = data["indices"]
    return [
        crown,
        flint,
        1.0,
        1 + (n3 - 1) * (flint - 1) / (n2 - 1),
        1.0,
        1 + (n4 - 1) * (crown - 1) / (n1 - 1),
    ]


def wave_study(data, distance, refine):
    """Keep the original baseline and report prespecified instrument sensitivities."""
    from .. import response

    samples = 1152 if refine else 576
    wl = data["use_band_nm"]
    frequency = 0.5 / data["element_width_mm"]
    grid = data["curve_cycles_per_mm"]

    def bundle(na, indices=None, source=distance):
        groups = prescription(dict(data, indices=indices or data["indices"]))
        return axial.pupil(groups, 35.0, source, wl, na, samples)

    def evaluate(p, mode):
        if isinstance(mode, str):
            plane = float(np.divide(*p.focus(mode)))
        else:
            plane = mode
        projection = p.project(plane, wl * 1e-6, samples)
        psf = projection.spread()
        check, *curve = response.contrasts([psf], [1.0], [frequency, *grid], 0.0)
        prediction = [r["square_ctf"] for r in curve]
        err = np.subtract(prediction, data["curve_square"])
        slit = [
            dict(
                width_um=u,
                square_ctf=response.contrasts([psf], [1.0], [frequency], u * 0.001)[0][
                    "square_ctf"
                ],
            )
            for u in (5, 10, 20)
        ]
        return dict(
            focus_from_last_mm=plane,
            **projection.stats,
            cutoff_per_mm=projection.cutoff,
            effective_na=float(np.sqrt(p.q2[-1])),
            direct_fraction=p.direct,
            collected_fraction=p.collected,
            **check,
            residual=check["square_ctf"] - data["square_modulation"],
            curve=prediction,
            curve_rmse=float(np.sqrt(np.mean(err**2))),
            slit=slit,
        )

    full = bundle(1.0)
    baseline = evaluate(full, "minimum_rms")
    fixed = baseline["focus_from_last_mm"]
    rows = []
    for na in [0.10, 0.125, 0.15, 0.175, 0.20]:
        p = bundle(na)
        rows.append(
            dict(
                collection_na=na,
                fixed_plane=evaluate(p, fixed),
                minimum_rms=evaluate(p, "minimum_rms"),
                minimum_opd=evaluate(p, "minimum_opd"),
            )
        )
    blue = blue_indices(data)
    return dict(
        samples=samples,
        wavelength_nm=wl,
        full_aperture=baseline,
        full_minimum_opd=evaluate(full, "minimum_opd"),
        acceptance=rows,
        dispersion_control=dict(
            indices=blue, minimum_rms=evaluate(bundle(1.0, blue), "minimum_rms")
        ),
        collimated_control=evaluate(bundle(1.0, source=np.inf), "minimum_rms"),
        limitation="Axial scalar incoherent model. The recording wavelength proxies for the unknown test band. Effective microscope NA, slit, focus and blue indices are unknown. All sensitivity rows are diagnostics. Figure 12 points share one instrument.",
    )
