"""Interferometer, doublet and rough dielectric regression controls."""

import json
from pathlib import Path

import numpy as np

from opticslab import microsurface, packet
from opticslab.interface import boundary
from opticslab.jobs import simulate

EXAMPLES = Path(__file__).parents[1] / "examples"


def request(name):
    return json.loads((EXAMPLES / f"{name}.json").read_text())


def interferometer():
    job = request("wave_scene")
    plate = job["elements"][2]
    error = []
    for delay in np.linspace(0, 500, 33):
        plate["delay_nm"] = delay
        out = simulate(job)
        prediction = np.sin(np.pi * delay / 500) ** 2
        error.append(abs(out["detectors"]["A"]["power_w"] - prediction))
        assert abs(out["ledger_residual_w"]) < 1e-12
    # A two-cycle ramp puts one arm into a single nonzero Fourier mode.
    n = 64
    for sensor in job["elements"][-2:]:
        sensor.update(size_mm=[0.64, 0.64], pixels_xy=[n, n])
    job["source"]["field"]["field_real"] = np.ones((n, n)).tolist()
    plate.update(
        delay_nm=0, delay_map_nm=np.tile(np.arange(n) * 1000 / n, (n, 1)).tolist()
    )
    out = simulate(job)
    a = np.array(out["detectors"]["A"]["irradiance_w_m2"]) * 1e-10
    k = 2 * np.pi / 0.0005
    drift = 20 * (np.sqrt(k * k - (4 * np.pi / 0.64) ** 2) - k)
    prediction = (1 - np.cos(4 * np.pi * np.arange(n) / n + drift)) / 2
    fringe_error = float(np.max(abs(a * n * n - prediction)))
    assert max(error) < 1e-10 and fringe_error < 1e-9, (max(error), fringe_error)
    return dict(max_port_error=float(max(error)), max_scaled_pixel_error=fringe_error)


def focus():
    job = request("assemblies/doublet")
    lens, sensor = job["elements"]
    # Independent first-order transfer in (height, n times slope).
    z = lens["faces"][0]["z_mm"]
    n, y, u = 1.0, 1.0, 0.0
    for face, next_n in zip(lens["faces"], lens["indices"] + [1], strict=True):
        y += (face["z_mm"] - z) * u / n
        u -= (next_n - n) * face["curvature_per_mm"] * y
        z, n = face["z_mm"], next_n
    predicted = z - y / u
    job["beams"][0]["radius_mm"] = 0.2
    job["paths"] = 4096
    sensor["size_mm"] = [0.002, 0.002]
    power = []
    for dz in (-0.5, 0, 0.5):
        sensor["center_mm"][2] = predicted + dz
        out = simulate(job)
        power.append(out["power_w"]["detected"])
        assert out["power_w"]["geometry_unresolved"] == 0
    assert power[1] > 0.87 and max(power[0], power[2]) < 0.12, power
    return dict(predicted_z_mm=predicted, detected_w=power)


def rough_interface():
    # Normal incidence. Integrate over quantiles of GGX projected slopes.
    # After one transmission the uniformly distributed height becomes 1-C.
    # Its escape probability averaged over height is 1/(1+Lambda).
    alpha = 0.65
    u, w = np.polynomial.legendre.leggauss(192)
    slope = alpha * np.sqrt((1 + u) / (1 - u))
    angles = np.arctan(slope)
    cos_out = np.cos(angles - np.arcsin(np.sin(angles) / 1.5))
    escape = 2 / (1 + np.sqrt(1 + alpha**2 * (1 / cos_out**2 - 1)))
    fresnel = [boundary(1, 1.5, s) for s in np.sin(angles)]
    transmission = np.array([(f.ts + f.tp) / 2 for f in fresnel])
    ref = float(0.5 * w @ (escape * transmission))
    paths = 65536
    rng = np.random.default_rng(42)
    normal = np.tile([0.0, 0.0, 1.0], (paths, 1))
    e = packet.unpolarized(-normal, rng)
    y, _, t, k, limit = microsurface.walk(-normal, e, normal, 1.0, 1.5, alpha, 128, rng)
    assert not limit.any() and np.all(t == (y[:, 2] < 0))
    single = float(np.mean(t & (k == 1)))
    assert abs(single - ref) < 5 * np.sqrt(ref * (1 - ref) / paths)
    assert t.mean() > single
    return dict(
        first_pass_reference=ref,
        first_pass_sample=single,
        total_transmitted=float(t.mean()),
        multiple_interactions=float(np.mean(k > 1)),
    )


def reciprocity():
    paths = 65536
    alpha = 0.45
    rng = np.random.default_rng(31)
    flux, variance = [], []
    for a, b in ((1.0, 1.5), (1.5, 1.0)):
        u = rng.random(paths)
        d = np.column_stack([np.sqrt(u), np.zeros(paths), -np.sqrt(1 - u)])
        e = packet.unpolarized(d, rng)
        n = np.tile([0.0, 0.0, 1.0], (paths, 1))
        _, _, t, _, limit = microsurface.walk(d, e, n, a, b, alpha, 128, rng)
        assert not limit.any()
        p = float(t.mean())
        flux.append(a * a * p)
        variance.append(a**4 * p * (1 - p) / paths)
    sigma = abs(flux[0] - flux[1]) / np.sqrt(sum(variance))
    assert sigma < 5, sigma
    return dict(weighted_transmission=flux, discrepancy_sigma=float(sigma))


def window():
    result = simulate(request("assemblies/rough_window"))
    for name in (
        "facet_limit",
        "geometry_unresolved",
        "event_limit",
        "rough_untracked",
    ):
        assert not result["power_w"][name]
    assert abs(result["ledger_residual_w"]) < 1e-12
    return {k: d["power_w"] for k, d in result["detectors"].items()} | dict(
        escaped=result["power_w"]["escaped"]
    )


if __name__ == "__main__":
    print(
        json.dumps(
            dict(
                wave=interferometer(),
                lens=focus(),
                rough=rough_interface(),
                reciprocity=reciprocity(),
                window=window(),
            ),
            indent=2,
        )
    )
