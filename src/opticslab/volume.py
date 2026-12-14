"""Steady, scalar transport in an infinite plane-parallel slab with open faces."""

import math

import numpy as np


def _check_g(g):
    if not -1 < g < 1:
        raise ValueError("Expected -1 < g < 1")


def phase(cosine, g):
    """Henyey–Greenstein density per sr. Both directions follow propagation."""
    _check_g(g)
    c = np.asarray(cosine, float)
    if not (abs(c) <= 1).all():
        raise ValueError("Expected scattering cosine in [-1,1]")
    a = abs(g)
    d = (1 - a) ** 2 + 2 * a * (1 - np.sign(g) * c)
    return (1 - a) * (1 + a) / (4 * np.pi * d**1.5)


def _deflection(u, g):
    # Invert the phase CDF using |g| and mirror the negative-g distribution.
    # This form has no division by g and includes the isotropic limit.
    a = abs(g)
    b = 1 - a + 2 * a * u
    c = 1 - 2 * (1 - u) * (1 + a * u) * ((1 - a) / b) ** 2
    return np.clip(c if g >= 0 else -c, -1, 1)


def uniform_path(
    length_mm, absorption_per_m, scattering_per_m, incident_w_m2_sr, emission_w_m3_sr
):
    """Exact radiance from uncollided input and uniform emission along a path."""
    inputs = (
        length_mm,
        absorption_per_m,
        scattering_per_m,
        incident_w_m2_sr,
        emission_w_m3_sr,
    )
    if not all(0 <= v < math.inf for v in inputs):
        raise ValueError("Expected finite nonnegative path, coefficients and radiances")
    k = absorption_per_m + scattering_per_m
    length = length_mm / 1000
    tau = k * length
    if not math.isfinite(tau):
        raise ValueError("Optical thickness outside numeric range")
    direct = incident_w_m2_sr * math.exp(-tau)
    effective = length if tau == 0 else -math.expm1(-tau) / k
    source = emission_w_m3_sr * effective
    if not math.isfinite(source + direct):
        raise ValueError("Path radiance outside numeric range")
    return dict(
        direct_w_m2_sr=direct,
        emitted_w_m2_sr=source,
        uncollided_w_m2_sr=source + direct,
    )


def _wilson(count, paths):
    """Marginal 95% Wilson score interval for one recorded path outcome."""
    z = 1.959963984540054
    p = count / paths
    center = count + z * z / 2
    radius = z * math.sqrt(count * (1 - p) + z * z / 4)
    d = paths + z * z
    return [
        0.0 if not count else (center - radius) / d,
        1.0 if count == paths else (center + radius) / d,
    ]


def _launch(rng, paths, tau, albedo, g, mu_in, budget, limit, bins):
    # Track vertical optical depth and axial direction cosine. Translational
    # invariance removes lateral coordinates, axial symmetry removes azimuth.
    if mu_in is None:
        z = rng.random(paths) * tau
        mu = 2 * rng.random(paths) - 1
    else:
        z = np.zeros(paths)
        mu = np.full(paths, mu_in, dtype=float)
    front = np.zeros(bins, dtype=int)
    back = np.zeros(bins, dtype=int)
    unscattered = absorbed = 0
    for order in range(limit + 1):
        next_z = z + rng.exponential(size=z.size) * mu
        leave_front = next_z <= 0
        leave_back = (next_z >= tau) & ~leave_front
        if tau == 0:
            leave_front = mu < 0
            leave_back = ~leave_front
        for histogram, mask in ((front, leave_front), (back, leave_back)):
            index = np.minimum((abs(mu[mask]) * bins).astype(int), bins - 1)
            histogram += np.bincount(index, minlength=bins)
        if order == 0:
            unscattered = int(front.sum() + back.sum())
        inside = ~(leave_front | leave_back)
        z, mu = next_z[inside], mu[inside]
        if albedo < 1:
            scatter = rng.random(z.size) < albedo
            absorbed += int(np.count_nonzero(~scatter))
            z, mu = z[scatter], mu[scatter]
        if not z.size or order == limit:
            break
        c = _deflection(rng.random(z.size), g)
        phi = 2 * np.pi * rng.random(z.size)
        mu = np.clip(mu * c + np.sqrt((1 - mu**2) * (1 - c**2)) * np.cos(phi), -1, 1)

    counts = dict(
        front=int(front.sum()),
        back=int(back.sum()),
        absorbed=absorbed,
        unresolved=z.size,
    )
    if sum(counts.values()) != paths:
        raise ArithmeticError("Lost a path in volume transport")
    fractions = {k: v / paths for k, v in counts.items()}
    return dict(
        launched_w_m2=budget,
        counts=counts,
        fraction=fractions,
        fraction_wilson95={k: _wilson(v, paths) for k, v in counts.items()},
        flux_w_m2={k: budget * p for k, p in fractions.items()},
        stderr_w_m2={
            k: budget * math.sqrt(p * (1 - p) / (paths - 1))
            for k, p in fractions.items()
        },
        unscattered_escape_fraction=unscattered / paths,
        front_counts_by_mu=front.tolist(),
        back_counts_by_mu=back.tolist(),
    )


def slab(
    thickness_mm,
    absorption_per_m,
    scattering_per_m,
    *,
    g=0.0,
    incident_w_m2=1.0,
    cosine_in=1.0,
    emission_w_m3=0.0,
    paths=65536,
    max_scatter=256,
    bins=10,
    seed=0,
):
    """Analog Monte Carlo, per unit face area. Isotropic emission integrates over 4π."""
    _check_g(g)
    if not (
        all(
            0 <= x < math.inf
            for x in (
                thickness_mm,
                absorption_per_m,
                scattering_per_m,
                incident_w_m2,
                emission_w_m3,
            )
        )
        and 0 < cosine_in <= 1
        and all(type(x) is int for x in (paths, max_scatter, bins, seed))
        and paths >= 2
        and max_scatter >= 0
        and bins >= 1
        and seed >= 0
    ):
        raise ValueError("Invalid slab parameters or sampling controls")
    length = thickness_mm / 1000
    emitted = emission_w_m3 * length
    k = absorption_per_m + scattering_per_m
    tau = k * length
    if not (math.isfinite(tau) and math.isfinite(incident_w_m2 + emitted)):
        raise ValueError("Slab flux or optical thickness outside numeric range")
    albedo = scattering_per_m / k if k else 0
    streams = np.random.SeedSequence(seed).spawn(2)
    result = dict(
        optical_depth=tau,
        mu_edges=np.linspace(0, 1, bins + 1).tolist(),
        exact_direct_back_w_m2=incident_w_m2 * math.exp(-tau / cosine_in),
    )
    for name, power, mu, stream in zip(
        ("incident", "emitted"),
        (incident_w_m2, emitted),
        (cosine_in, None),
        streams,
        strict=True,
    ):
        result[name] = (
            _launch(
                np.random.default_rng(stream),
                paths,
                tau,
                albedo,
                g,
                mu,
                power,
                max_scatter,
                bins,
            )
            if power
            else None
        )
    return result
