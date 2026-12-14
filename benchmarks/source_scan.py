"""Exploratory source-size study. The microscope passes the full direct pupil."""

import argparse
import hashlib
import json
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from objective_scan import SCALES, SLITS, TRAIN, estimate

from opticslab import __version__, axial, grating
from opticslab.validation import REFERENCE, objective

SIGMAS = [k / 40 for k in range(41)]
OFFSETS = [k / 40 for k in range(-32, 33)]


def pupil(model, samples):
    data = json.loads(REFERENCE.read_bytes())["objective"]
    if model == "blue":
        data["indices"] = objective.blue_indices(data)
    wl = data["use_band_nm"]
    return axial.pupil(objective.prescription(data), 35.0, 1127.858, wl, 1.0, samples)


def scan(args):
    model, offsets, sigmas, slits, samples, count = args
    data = json.loads(REFERENCE.read_bytes())["objective"]
    wl = data["use_band_nm"] * 1e-6
    p = pupil(model, samples)
    ref = float(np.divide(*p.focus("minimum_opd")))
    frequencies = [*data["curve_cycles_per_mm"], 0.5 / data["element_width_mm"]]
    result = []
    for offset in offsets:
        a = p.project(ref + offset, wl, samples)
        for sigma in sigmas:
            xy = grating.directions(sigma, count)
            parts = [grating.coefficients(a, sigma, xy, f) for f in frequencies]
            for slit in slits:
                bars = [
                    grating.measure(series, f, slit * 0.001)
                    for series, f in zip(parts, frequencies, strict=True)
                ]
                for scale in SCALES:
                    result.append(
                        dict(
                            model=model,
                            sigma=sigma,
                            source_na=float(sigma * np.sqrt(a.q2[-1])),
                            offset_from_opd_mm=offset,
                            plane_mm=ref + offset,
                            slit_um=slit,
                            scale=scale,
                            contrast=[scale * r["square_ctf"] for r in bars],
                        )
                    )
    return result


def score(row, data):
    expected = data["curve_square"]
    train = np.isin(data["curve_cycles_per_mm"], TRAIN)
    delta = np.subtract(row["contrast"][:-1], expected)
    return float(np.mean(delta[train] ** 2))


def shortlist(rows, data, keep):
    # Re-evaluate the best distinct optical cases including all detector settings.
    # Ranking never sees the interior ordinates or the disputed textual reading.
    pairs = {}
    for row in sorted(rows, key=lambda x: score(x, data)):
        pairs.setdefault((row["offset_from_opd_mm"], row["sigma"]), None)
        if len(pairs) == keep:
            break
    return list(pairs)


def main(workers):
    raw = REFERENCE.read_bytes()
    data = json.loads(raw)["objective"]
    samples, count = 1152, 256
    tasks = [
        (m, [z], SIGMAS, SLITS, samples, count)
        for m in ["nominal", "blue"]
        for z in OFFSETS
    ]
    fits = {}
    with ProcessPoolExecutor(max_workers=workers) as pool:
        rows = [r for group in pool.map(scan, tasks) for r in group]
        for model in ["nominal", "blue"]:
            subset = [r for r in rows if r["model"] == model]
            stages = []
            for keep, n in [(24, 1024), (8, 4096), (3, 16384)]:
                fit = estimate(subset, data)
                stages.append(
                    dict(
                        directions=count
                        if not stages
                        else stages[-1]["next_directions"],
                        candidates=len(subset),
                        next_directions=n,
                        **fit,
                    )
                )
                pairs = shortlist(subset, data, keep)
                refines = [
                    (model, [z], [sigma], SLITS, samples, n) for z, sigma in pairs
                ]
                subset = [row for group in pool.map(scan, refines) for row in group]
            fit = estimate(subset, data)
            chosen = fit["selection"]
            fine = scan(
                (
                    model,
                    [chosen["offset_from_opd_mm"]],
                    [chosen["sigma"]],
                    [chosen["slit_um"]],
                    2304,
                    16384,
                )
            )
            check = next(r for r in fine if r["scale"] == chosen["scale"])
            fits[model] = dict(
                earlier_stages=stages,
                directions=16384,
                candidates=len(subset),
                pupil_refinement_max_change=float(
                    np.max(abs(np.subtract(check["contrast"], chosen["contrast"])))
                ),
                **fit,
            )
    print(
        json.dumps(
            dict(
                version=__version__,
                numpy=np.__version__,
                data_sha256=hashlib.sha256(raw).hexdigest(),
                samples=samples,
                directions_per_quadrant=count,
                candidates=len(rows),
                selection_frequencies=TRAIN,
                cycles_per_mm=[
                    *data["curve_cycles_per_mm"],
                    0.5 / data["element_width_mm"],
                ],
                observed=[*data["curve_square"], data["square_modulation"]],
                fits=fits,
                limitation="Full collection, hypothetical angular source and focus. Exploratory interpolation on one instrument. Neither the source size nor the refocus was observed. Later stages cover only shortlisted cases.",
            ),
            indent=2,
        )
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1)
    main(parser.parse_args().workers)
