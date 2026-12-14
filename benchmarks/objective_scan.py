"""Exploratory inverse problem on one BBC graph. No independent validation here."""

import argparse
import hashlib
import json
from concurrent.futures import ProcessPoolExecutor

import numpy as np

from opticslab import __version__, axial, response
from opticslab.validation import REFERENCE, objective

# The middle band and the textual 3 Mc/s result never enter parameter selection.
TRAIN = (2, 4, 6, 16, 18, 20)
OFFSETS = [i / 40 for i in range(-16, 17)]
STOPS = [i / 200 for i in range(20, 44)] + [1.0]
SLITS = [0.0, 10.0, 20.0]
SCALES = [1.0, 0.95]
SAMPLES = 576


def scan(args):
    model, na, samples, offsets, slits = args
    data = json.loads(REFERENCE.read_bytes())["objective"]
    if model == "blue":
        data["indices"] = objective.blue_indices(data)
    wl = data["use_band_nm"]
    # Fixed paraxial 7:1 object distance to the nearest micrometre.
    p = axial.pupil(objective.prescription(data), 35.0, 1127.858, wl, na, samples)
    ref = float(np.divide(*p.focus("minimum_opd")))
    frequencies = [*data["curve_cycles_per_mm"], 0.5 / data["element_width_mm"]]
    result = []
    for offset in offsets:
        psf = p.project(ref + offset, wl * 1e-6, samples).spread()
        for slit in slits:
            contrast = response.contrasts([psf], [1.0], frequencies, slit * 0.001)
            for scale in SCALES:
                result.append(
                    dict(
                        model=model,
                        collection_na=na,
                        effective_na=float(np.sqrt(p.q2[-1])),
                        offset_from_opd_mm=offset,
                        plane_mm=ref + offset,
                        slit_um=slit,
                        scale=scale,
                        collected_fraction=p.collected,
                        contrast=[scale * r["square_ctf"] for r in contrast],
                    )
                )
    return result


def estimate(rows, data):
    frequency = data["curve_cycles_per_mm"]
    train = np.isin(frequency, TRAIN)
    expected = np.array(data["curve_square"])
    pred = np.array([r["contrast"] for r in rows])[:, :-1]
    scores = np.sqrt(np.mean((pred[:, train] - expected[train]) ** 2, axis=1))
    i = int(np.argmin(scores))
    best = rows[i]
    near = [
        r["contrast"][-1]
        for r, e in zip(rows, scores, strict=True)
        if e <= scores[i] + 0.01
    ]
    return dict(
        selection=best,
        edge_rmse=float(scores[i]),
        middle_rmse=float(np.sqrt(np.mean((pred[i, ~train] - expected[~train]) ** 2))),
        diagnostic_neighbourhood=dict(
            count=len(near), minimum=min(near), maximum=max(near)
        ),
    )


def main(workers):
    raw = REFERENCE.read_bytes()
    data = json.loads(raw)["objective"]
    tasks = [
        (m, na, SAMPLES, OFFSETS, SLITS) for m in ["nominal", "blue"] for na in STOPS
    ]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        rows = [r for group in pool.map(scan, tasks) for r in group]
    fits = {}
    for model in ["nominal", "blue"]:
        for stop in ["full", "variable"]:
            subset = [
                r
                for r in rows
                if r["model"] == model
                and (stop == "variable" or r["collection_na"] == 1.0)
            ]
            fit = estimate(subset, data)
            b = fit["selection"]
            # Re-evaluate the selected row on a finer numerical grid.
            fine = scan(
                (
                    model,
                    b["collection_na"],
                    SAMPLES * 2,
                    [b["offset_from_opd_mm"]],
                    [b["slit_um"]],
                )
            )
            check = next(r for r in fine if r["scale"] == b["scale"])
            fit["fine_max_change"] = float(
                np.max(abs(np.subtract(check["contrast"], b["contrast"])))
            )
            fits[model + "_" + stop] = fit
    print(
        json.dumps(
            dict(
                version=__version__,
                numpy=np.__version__,
                data_sha256=hashlib.sha256(raw).hexdigest(),
                samples=SAMPLES,
                candidates=len(rows),
                selection_frequencies=TRAIN,
                cycles_per_mm=[
                    *data["curve_cycles_per_mm"],
                    0.5 / data["element_width_mm"],
                ],
                observed=[*data["curve_square"], data["square_modulation"]],
                fits=fits,
                limitation="Exploratory interpolation of a single digitized curve. Unknown pupil acceptance, focus, slit and contrast scale are confounded. The one-point RMSE neighbourhood is not a confidence interval.",
            ),
            indent=2,
        )
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1)
    main(parser.parse_args().workers)
