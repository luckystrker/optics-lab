"""Finite illumination controls and an exploratory comparison with a through-focus map."""

import json
from pathlib import Path

import numpy as np

from opticslab import __version__, axial, grating, response
from opticslab.validation import REFERENCE

PROFILES = Path(__file__).with_name("star-profiles.json")


def direct(samples):
    """Three orders under a uniform disk, using polar quadrature without FFT."""
    na, wavelength, sigma, f = 0.0975, 0.000780, 0.2, 60.0
    # Orders -1, 0, 1 always pass, while |order| >= 3 always miss.
    assert wavelength * f < (1 - sigma) * na
    assert wavelength * 3 * f > (1 + sigma) * na
    p = axial.circular(na, 1, 1024)
    xy = grating.directions(sigma, samples)
    nodes, weights = np.polynomial.legendre.leggauss(16)
    r = na * sigma * np.sqrt((nodes + 1) / 2)
    theta = np.arange(64) * (2 * np.pi / 64)
    x = r[:, None] * np.cos(theta)
    y = r[:, None] * np.sin(theta)
    phase = np.arange(41) * (2 * np.pi / 41)
    errors = []
    for z in [0, 0.18, 0.35, 0.55]:

        def term(order, z=z):
            s = (x + wavelength * f * order) ** 2 + y**2
            phi = 2 * np.pi * z / wavelength * (np.sqrt(1 - s) - 1)
            return np.exp(1j * (phi[..., None] + order * phase))

        u = 0.5 * term(0) + (term(-1) + term(1)) / np.pi
        reference = 0.5 * weights @ (abs(u) ** 2).mean(axis=1)
        projection = p.project(z, wavelength, 1024)
        c = grating.coefficients(projection, sigma, xy, f)
        image = np.cos(phase[:, None] * np.arange(len(c))) @ c
        errors.append(float(np.max(abs(reference - image))))
    return max(errors)


def matched(samples):
    """For sigma=1 the first cosine comes only from the DC and first orders."""
    p = axial.circular(0.0975, 1, 1024)
    xy = grating.directions(1, samples)
    frequencies = [40, 60, 120, 150, 200]
    errors = []
    for z in [0, 0.18, 0.35]:
        a = p.project(z, 0.000780, 1024)
        otf = a.spread().transfer(frequencies)
        first = [grating.coefficients(a, 1, xy, f)[1] for f in frequencies]
        errors.append(float(np.max(abs(otf - np.array(first) * (np.pi / 2)))))
    return max(errors)


def valley(c, step):
    """First three-point-smoothed minimum with a visible rebound in 0.1 mm."""
    smooth = np.convolve(c, [1 / 3] * 3, mode="valid")
    window = round(0.1 / step)
    for j in range(1, len(smooth) - window):
        if (
            smooth[j] <= smooth[j - 1]
            and smooth[j] < smooth[j + 1]
            and max(smooth[j + 1 : j + 1 + window]) - smooth[j] > 0.03
        ):
            return round((j + 1) * step, 6)
    return None


def predict(data, positions, frequencies, sigma, resolution, directions):
    wavelength = data["wavelength_nm"] * 1e-6
    na = wavelength * data["cutoff_per_mm"] / 2
    p = axial.circular(na, 1, resolution)
    slit = 0.001 * data["pixel_um"] / data["approx_magnification"]
    xy = grating.directions(sigma, directions) if sigma is not None else None
    profiles = []
    for z in positions:
        a = p.project(z, wavelength, resolution)
        if sigma is None:
            rows = response.contrasts([a.spread()], [1.0], frequencies, slit)
        else:
            rows = [
                grating.measure(grating.coefficients(a, sigma, xy, f), f, slit)
                for f in frequencies
            ]
        profiles.append([r["square_ctf"] for r in rows])
    return np.array(profiles).T


def experiment():
    source = json.loads(PROFILES.read_bytes())
    star = json.loads(REFERENCE.read_bytes())["star"]
    assert star["sha256"] == source["sha256"]
    f = [r["cycles_per_mm"] for r in source["profiles"]]
    obs = np.array([r["mean_contrast"] for r in source["profiles"]])
    step = source["step_mm"]
    z = np.arange(obs.shape[1]) * step
    observed = [valley(c, step) for c in obs]
    # Figure 2d is a separate in-focus trace from the same instrument.
    # This optional calibration neither uses a defocused value nor feeds
    # the uncalibrated residuals or the locations of the minima.
    calibrated_focus = np.interp(f, star["cycles_per_mm"], star["contrast"])
    results = {}
    for key, sigma in [("incoherent", None), ("disk", 0.2), ("matched", 1.0)]:
        coarse = predict(star, z, f, sigma, 128, 512)
        fine = predict(star, z, f, sigma, 256, 2048)
        valleys = [valley(c, step) for c in fine]
        change = float(np.max(abs(fine - coarse)))
        assert change < 0.02
        gain = calibrated_focus / fine[:, 0]
        residual = fine[:, 1:] * gain[:, None] - obs[:, 1:]
        results[key] = dict(
            figure2_gain=gain.tolist(),
            calibrated_off_focus_rmse=float(np.sqrt(np.mean(residual**2))),
            sigma=sigma,
            first_minimum_mm=valleys,
            minimum_rmse_mm=(
                float(np.sqrt(np.mean(np.subtract(observed, valleys) ** 2)))
                if None not in valleys
                else None
            ),
            center_rmse=float(np.sqrt(np.mean((fine[:, 0] - obs[:, 0]) ** 2))),
            profile_rmse=float(np.sqrt(np.mean((fine - obs) ** 2))),
            refinement_max_change=change,
            contrast=fine.tolist(),
        )
    return dict(
        source=source,
        cycles_per_mm=f,
        observed_first_minimum_mm=observed,
        reference_in_focus=calibrated_focus.tolist(),
        models=results,
        limitation="Exploratory source choices after inspection of the same map. One instrument. Local binary bars, unknown pupil filling and real aberrations. Minima of Michelson contrast do not determine phase.",
    )


def main():
    directions = [1024, 4096, 16384]
    controls = [
        dict(
            directions=n, three_order_error=direct(n), filled_disk_otf_error=matched(n)
        )
        for n in directions
    ]
    assert controls[-1]["three_order_error"] < 0.0002
    assert controls[-1]["filled_disk_otf_error"] < 0.001
    print(
        json.dumps(
            dict(
                version=__version__,
                numpy=np.__version__,
                numerical=controls,
                through_focus=experiment(),
            ),
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
