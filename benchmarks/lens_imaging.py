"""Independent circular OTF, pupil overlap, wavefront and square-target controls."""

import json
from pathlib import Path

import numpy as np

from opticslab import __version__, axial, response
from opticslab.jobs import simulate
from opticslab.validation import REFERENCE, objective


def overlap(pupil, waves, shifts, count):
    """Integrate products of shifted pupils directly over their common support.

    The two unit disks have centres at ±nu. In the first quadrant put
    x = sin(theta) - nu and y = t cos(theta) to avoid a square-root endpoint.
    Both reflections of the real integrand give the same contribution.
    """
    nodes, weights = np.polynomial.legendre.leggauss(count)
    area = pupil.q2 / pupil.q2[-1]
    norm = np.pi * np.trapezoid(pupil.amplitude**2, area)
    t = (1 + nodes) * 0.5
    totals = []
    for nu in shifts:
        span = np.arccos(nu)
        theta = np.pi / 2 - span * t
        dy = np.cos(theta)
        x = (np.sin(theta) - nu)[:, None]
        y = dy[:, None] * t
        left = (x - nu) ** 2 + y * y
        right = (x + nu) ** 2 + y * y
        a = np.interp(left, area, pupil.amplitude) * np.interp(
            right, area, pupil.amplitude
        )
        phase = np.interp(left, area, waves) - np.interp(right, area, waves)
        term = a * np.cos(2 * np.pi * phase) * dy[:, None] ** 2
        totals.append(span * np.sum(term * weights[:, None] * weights) / norm)
    return np.array(totals)


def airy():
    freq = np.linspace(0, 1, 1001)
    exact = 2 / np.pi * (np.arccos(freq) - freq * np.sqrt(1 - freq**2))
    rows = []
    for samples in (128, 256, 512, 1024):
        p = axial.circular(0.2, 1.0, samples)
        field = response.spread(p.q2, p.amplitude, p.opd, 0.000532, samples)
        psf = response.profile([field], [1.0])
        err = np.max(abs(field.transfer(field.cutoff * freq) - exact))
        width = psf["fwhm_um"] / (0.532 / 0.2)
        assert err < 0.27 / samples and abs(width - 0.51449698) < 0.001
        assert field.parseval_error < 1e-12
        rows.append(
            dict(samples=samples, max_otf_error=float(err), fwhm_lambda_na=width)
        )
    return rows


def direct_bars(field):
    """Spatial convolution with explicit 50% bars at an integer pixel period.

    Evaluate the periodic band-limited line response via a cosine series
    using the circular-overlap formula. No square-wave coefficients or FFT.
    """
    relative = 0.079
    i = np.arange(8192)
    k = np.arange(1, 1 / relative)
    t = relative * k
    harmonics = 2 / np.pi * (np.arccos(t) - t * np.sqrt(1 - t * t))
    lsf = 1 + 2 * harmonics @ np.cos(2 * np.pi / len(i) * k[:, None] * i)
    edges = np.cumsum(np.r_[0.0, lsf, lsf])
    profile = edges[i + len(i) // 2] - edges[i]
    truth = np.ptp(profile) / (profile.max() + profile.min())
    test = response.contrasts([field], [1.0], [relative * field.cutoff], 0)[0][
        "square_ctf"
    ]
    assert abs(test - truth) < 0.00025
    return float(abs(test - truth))


def measured_lens(data):
    lenses = objective.prescription(data)
    # Round independently of any measured modulation.
    distance = 1127.858
    wavelength = 0.000446
    angular = []
    rows = []
    for samples in [576, 1152, 2304]:
        p = axial.pupil(lenses, 35.0, distance, 446.0, 1.0, samples)
        b = float(np.divide(*p.focus("minimum_rms")))
        projection = p.project(b, wavelength, samples)
        f = projection.spread()
        freq = 0.5 / data["element_width_mm"]
        shifts = np.arange(1, 10, 2) * freq / f.cutoff
        signed = f.transfer(shifts * f.cutoff)
        exact = overlap(projection, projection.waves, shifts, 192)
        guard = overlap(projection, projection.waves, shifts, 128)
        err = np.max(abs(exact - signed))
        drift = np.max(abs(guard - exact))
        square = response.contrasts([f], [1.0], [freq], 0.0)[0]["square_ctf"]
        q = np.sqrt(p.q2)
        slope = np.gradient(p.opd + b * p.sag, q, edge_order=2)
        axial_error = np.max(abs(slope - p.x - b * p.slope))
        assert err < 0.0006 and drift < 0.0001
        assert axial_error < 2.5e-6 and f.parseval_error < 1e-12
        angular.append(square)
        rows.append(
            dict(
                samples=samples,
                contrast=square,
                otf_error=float(err),
                quadrature_change=float(drift),
                eikonal_error_mm=float(axial_error),
                phase_step_cycles=projection.stats["phase_step_cycles"],
            )
        )
    assert np.ptp(angular) < 0.0005
    return rows


def propagated_singlet():
    """Compare a reconstructed exit disk with angular-spectrum propagation."""
    path = Path(__file__).resolve().parents[1] / "examples/studies/exit_pupil.json"
    job = json.loads(path.read_text())
    src = job["source"]
    lens = src["lens"]
    last = lens["faces"][-1]["z_mm"]
    frequency = [10.0, 20.0, 40.0, 60.0, 80.0, 100.0, 120.0]
    modeled = simulate(
        dict(
            operation="lens_imaging",
            samples=512,
            pupil=dict(
                kind="traced",
                lenses=[lens],
                radius_mm=src["radius_mm"],
                exit_plane_mm=src["center_mm"][2] - last,
            ),
            bands=[dict(wavelength_nm=job["wavelength_nm"], weight=1)],
            cycles_per_mm=frequency,
            offsets_mm=[-0.45, 0.0, 0.45],
        )
    )
    n, pitch = 512, 1.5
    job["pitch_um"] = pitch
    src["grid_size"] = n
    detector = job["elements"][0]
    detector["pixels_xy"] = [n, n]
    detector["size_mm"] = [n * pitch * 0.001] * 2
    x = (np.arange(n) - n // 2) * pitch * 0.001
    rows = []
    for plane in modeled["planes"]:
        detector["center_mm"][2] = (
            last + modeled["focus_from_last_mm"] + plane["offset_mm"]
        )
        propagated = simulate(job)
        image = np.array(propagated["detectors"]["sensor"]["irradiance_w_m2"])
        observed = (
            np.cos(2 * np.pi * np.outer(frequency, x)) @ image.sum(axis=0) / image.sum()
        )
        expected = np.array([r["optical_otf"] for r in plane["contrast"]])
        error = float(abs(observed - expected).max())
        assert error < 0.002
        assert (
            abs(
                propagated["ray_pupil"]["direct_fraction"]
                - modeled["collected_fraction"]
            )
            < 1e-9
        )
        rows.append(
            dict(
                offset_mm=plane["offset_mm"],
                max_otf_error=error,
                cutoff_per_mm=plane["bands"][0]["cutoff_per_mm"],
            )
        )
    return rows


def main():
    data = json.loads(REFERENCE.read_text())["objective"]
    field = response.spread([0.0, 0.04], [1.0, 1.0], [0.0, 0.0], 0.000532, 1024)
    print(
        json.dumps(
            dict(
                version=__version__,
                numpy=np.__version__,
                airy=airy(),
                spatial_bar_error=direct_bars(field),
                lens=measured_lens(data),
                propagated_singlet=propagated_singlet(),
            ),
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
