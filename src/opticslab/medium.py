"""Direct-beam extinction and time integration for a constant incident probe."""

import numpy as np


def extinction(coefficient_per_m, length_mm):
    """Fraction removed from a direct beam along a uniform path.

    The coefficient includes out-scattering and absorption. No in-scatter or
    emission is included. This calculation does not predict total energy loss.
    """
    k, length = np.broadcast_arrays(
        np.asarray(coefficient_per_m, float), np.asarray(length_mm, float)
    )
    if not (np.isfinite(k) & (k >= 0) & np.isfinite(length) & (length >= 0)).all():
        raise ValueError("Expected finite nonnegative extinction and path length")
    return -np.expm1(-k * (length / 1000))


def exposure(time_s, transmission, exposure_s):
    """Integrate piecewise linear direct transmission over a measured interval.

    Bound missing time only by 0 <= T <= 1. No extrapolation, gain or emission.
    The fraction for a transparent remainder is also the minimum removal.
    """
    t, tr = np.asarray(time_s, float), np.asarray(transmission, float)
    if (
        t.ndim != 1
        or len(t) < 2
        or t.shape != tr.shape
        or not np.isfinite(exposure_s)
        or exposure_s <= 0
        or not np.isfinite(t).all()
        or not (0 <= t[0] < t[-1] <= exposure_s)
        or not (np.diff(t) > 0).all()
        or not ((tr >= 0) & (tr <= 1)).all()
    ):
        raise ValueError("Expected ordered samples inside the exposure and T in [0,1]")
    duration = t[-1] - t[0]
    removed = float(np.trapezoid(1 - tr, t))
    missing = exposure_s - duration
    return {
        "sampled_duration_s": float(duration),
        "peak_removal": float(1 - tr.min()),
        "equivalent_blackout_s": removed,
        "mean_sampled_removal": float(removed / duration),
        "min_exposure_removal": float(removed / exposure_s),
        "max_exposure_removal": float((removed + missing) / exposure_s),
    }
