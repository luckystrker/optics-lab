"""Numerical controls independent of path sampling, cap integration and modal FFTs."""

import json

import numpy as np

from opticslab import coherence, rough, volume


def hemisphere(n):
    x, w = np.polynomial.legendre.leggauss(n)
    return (x + 1) / 2, w / 2


def ordinates(n, tau, albedo, g):
    """Normal beam and unit uniform source. Intensities integrated over azimuth."""
    u, w = hemisphere(n)
    mu = np.r_[u, -u]
    # Azimuth-integrate the phase law numerically, including a final beam column.
    s = np.sqrt(1 - mu**2)
    cos_angle = np.outer(mu, mu)
    phase = np.zeros_like(cos_angle)
    for phi in np.arange(128) * 2 * np.pi / 128:
        c = cos_angle + np.outer(s, s) * np.cos(phi)
        phase += (1 - g * g) / (2 * 128 * (1 + g * g - 2 * g * c) ** 1.5)
    scattering = albedo * phase * np.r_[w, w]
    beam = albedo * (1 - g * g) / (2 * (1 + g * g - 2 * g * mu) ** 1.5)
    # dI/dtau = (sources - I)/mu. Append a direct beam and a constant source.
    generator = np.zeros((2 * n + 2, 2 * n + 2))
    generator[:-2, :-2] = (scattering - np.eye(2 * n)) / mu[:, None]
    generator[:-2, -2] = beam / mu
    generator[-2, -2] = -1
    generator[:-2, -1] = 1 / (2 * tau * mu)
    # Exponentiate only across a thin slice so backward modes cannot overflow.
    levels = int(np.ceil(np.log2(8 * tau / u.min())))
    step = generator * (tau / 2**levels)
    term = np.eye(len(step))
    transfer = term.copy()
    for k in range(1, 14):
        term = term @ step / k
        transfer += term
    # Forward vector includes the two source channels. Solve backward block.
    idx = np.r_[0:n, -2, -1, n : 2 * n]
    t = transfer[np.ix_(idx, idx)]
    m = n + 2
    tb = np.linalg.inv(t[m:, m:])
    rf = -tb @ t[m:, :m]
    tf = t[:m, :m] + t[:m, m:] @ rf
    rb = t[:m, m:] @ tb
    # Join two identical slabs, eliminating both internal face intensities.
    for _ in range(levels):
        join = np.linalg.solve(np.eye(m) - rb @ rf, np.column_stack([tf, rb @ tb]))
        x, y = join[:, :m], join[:, m:]
        tf, rb, rf, tb = tf @ x, rb + tf @ y, rf + tb @ rf @ x, tb @ (tb + rf @ y)
    front = (u * w) @ rf[:, -2:]
    back = (u * w) @ tf[:n, -2:] + tf[-2, -2:]
    return np.array([front, back, 1 - front - back]).T


def slab_control():
    tau, a, g = 1.8, 5 / 6, 0.6
    reference = ordinates(48, tau, a, g)
    change = np.max(abs(reference - ordinates(24, tau, a, g)))
    assert change < 1e-5, change
    result = volume.slab(10, 30, 150, g=g, emission_w_m3=100, paths=400000, seed=71)
    rows = []
    for expected, source in zip(reference, ("incident", "emitted"), strict=True):
        sample = result[source]
        assert sample["counts"]["unresolved"] == 0
        keys = ["front", "back", "absorbed"]
        found = np.array([sample["flux_w_m2"][k] for k in keys])
        std = np.array([sample["stderr_w_m2"][k] for k in keys])
        error = abs(found - expected) / std
        assert np.max(error) < 5, error
        rows.append(
            dict(
                source=source,
                reference=expected.tolist(),
                sample=found.tolist(),
                max_standard_errors=float(np.max(error)),
            )
        )
    return dict(max_reference_change=float(change), rows=rows)


def surface_control():
    # Integrate the BRDF directly over the exit hemisphere.
    u, w = hemisphere(128)
    phi = np.arange(512) * 2 * np.pi / 512
    z, p = np.meshgrid(u, phi)
    r = np.sqrt(1 - z * z)
    wo = np.stack((r * np.cos(p), r * np.sin(p), z), axis=-1)
    rows = []
    for theta, alpha in ((0, 1), (45, 0.33), (70, 0.55), (85, 0.2)):
        values = rough.brdf(rough.direction(theta), wo, alpha)
        ref = 2 * np.pi * values.mean(axis=0) @ (u * w)
        estimate = rough.reflectance(theta, alpha, samples=256)
        assert abs(estimate - ref) < 2e-5, (estimate, ref)
        rows.append(
            dict(incidence_deg=theta, alpha=alpha, direct=float(ref), cap=estimate)
        )
    return rows


def fringes():
    fields = np.zeros((2, 2, 4))
    fields[0, 1, 1] = fields[1, 1, 2] = 1
    rows = []
    for gamma in (0, 0.6, 0.8j, 1):
        c = [[1, gamma], [np.conj(gamma), 1]]
        screen = coherence.propagate(fields, c, 10, 500, focal_mm=40).intensity
        phase = np.arange(-4, 4) * 2 * np.pi / 8
        prediction = (2 + 2 * np.real(gamma * np.exp(1j * phase))) / 32
        error = np.max(abs(screen - prediction))
        contrast = np.ptp(screen) / (screen.max() + screen.min())
        assert error < 1e-14 and abs(contrast - abs(gamma)) < 1e-14
        rows.append(
            dict(
                gamma=[gamma.real, gamma.imag],
                visibility=float(contrast),
                max_error=float(error),
            )
        )
    return rows


if __name__ == "__main__":
    print(
        json.dumps(
            dict(slab=slab_control(), rough=surface_control(), coherence=fringes()),
            indent=2,
        )
    )
