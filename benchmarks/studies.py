"""Small analytic checks across the field, packet, spectrum and study boundaries."""

import json
from pathlib import Path

import numpy as np

from opticslab.jobs import simulate

EXAMPLES = Path(__file__).resolve().parents[1] / "examples"


def load(name):
    return json.loads((EXAMPLES / f"{name}.json").read_text())


def focus():
    q = load("studies/exit_pupil")
    # Paraxial refraction through R=+4 and -4 mm, n=1.5, 1 mm spacing.
    slope = -0.5 / 4
    h = 1 + slope / 1.5
    slope -= 0.5 * h / 4
    bfl = -h / slope
    assert abs(q["elements"][0]["center_mm"][2] - 0.5 - bfl) < 1e-10
    airy = 1.21967 * 0.00055 / (-slope * 0.24)
    r = simulate(q)
    image = np.asarray(r["detectors"]["sensor"]["irradiance_w_m2"])
    u = (np.arange(128) - 64) * 0.003
    f = float(image[np.hypot(u, u[:, None]) <= airy].sum() / image.sum())
    assert abs(r["ray_pupil"]["direct_fraction"] - 0.96**2) < 1e-5
    assert abs(f - 0.8378) < 0.025
    return dict(bfl_mm=bfl, first_zero_mm=airy, encircled=f)


def dispersive():
    q = load("studies/production")["scene"]
    q["scene"]["rays"]["paths"] = 8192
    q["save_cube"] = True
    out = simulate(q)
    # First-order grating diffraction and parallel faces. Reference values
    # of fused silica rounded to four decimals near the ends of the band.
    offsets = []
    for i, n in [(0, 1.4656), (-1, 1.4565)]:
        row = out["samples"][i]
        theta = np.arcsin(row["wavelength_nm"] / 20000)
        incidence = theta + np.pi / 6
        inside = np.arcsin(np.sin(incidence) / n)
        shift = np.sin(incidence - inside) / np.cos(inside) / np.cos(theta)
        # Uniform 4-sample beam spans -10 through +5 micrometers.
        reference = 20 * np.tan(theta) - shift - 0.0025
        a = np.array(row["irradiance_w_m2"]["screen"]).sum(axis=0)
        x = 0.35 + 0.01 * (np.arange(32) - 15.5)
        offsets.append(float((x @ a / a.sum() - reference) * 1000))
    assert max(map(abs, offsets)) < 5
    assert abs(out["ledger_residual_w"]) < 1e-14
    return dict(edge_errors_um=offsets, ledger_residual_w=out["ledger_residual_w"])


def study():
    q = load("tolerances")
    a = simulate(q)
    # For equal arm power, one variable splitter and one 50:50 combiner,
    # A = 1/2 - sqrt(R(1-R)) cos(2 pi delay / wavelength).
    err = []
    for t in a["trials"]:
        d, s = t["offsets"]
        power = 0.5 - np.sqrt(0.25 - s * s) * np.cos(2 * np.pi * (125 + d) / 500)
        err.append(abs(power - t["value"]))
    assert max(err) < 1e-11
    return dict(max_power_error_w=float(max(err)), count=len(err))


if __name__ == "__main__":
    print(
        json.dumps(
            dict(focus=focus(), dispersive=dispersive(), study=study()), indent=2
        )
    )
