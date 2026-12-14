"""Offline empirical controls. Input data and numerical controls have separate roles."""

import hashlib
import json
from pathlib import Path

import numpy as np

from .. import __version__

REFERENCE = Path(__file__).with_name("references.json")


def compare(rows):
    errors = []
    for row in rows:
        err = row["predicted"] - row["observed"]
        row["residual"] = err
        if row["split"] == "held_out":
            errors.append(err)
    if not errors:
        raise ValueError("Missing held-out data")
    return dict(
        rows=rows,
        held_out=dict(
            count=len(errors),
            bias=float(np.mean(errors)),
            rmse=float(np.sqrt(np.mean(np.square(errors)))),
            max_abs_error=float(np.max(np.abs(errors))),
        ),
    )


def run(job):
    from . import glass, imaging, objective, slits

    cases_by_name = {
        "glass": glass.run,
        "slits": slits.run,
        "objective": objective.run,
        "point_spread": imaging.point_spread,
        "star": imaging.star,
    }
    raw = REFERENCE.read_bytes()
    sources = json.loads(raw)
    cases = {}
    for name, fn in cases_by_name.items():
        if job.case in ("all", name):
            data = sources[name]
            cases[name] = dict(source=data, **fn(data, job.refine))
    return dict(
        model_version=__version__,
        numpy=np.__version__,
        data_sha256=hashlib.sha256(raw).hexdigest(),
        refined=job.refine,
        cases=cases,
    )
