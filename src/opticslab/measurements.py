"""Explicit provenance and held-out comparisons. No automatic parameter fitting."""

import numpy as np

from . import __version__, mechanics
from .parameters import screens
from .transient import budget


def predict(job, row, run):
    scene, report = mechanics.deform(job.assembly, row.state)
    target = job.target
    if job.observable == "detector_w":
        if target not in screens(scene):
            raise ValueError("Unknown detector")
        if run:
            out = scene.solve()
            if any(
                out.get("power_w", {}).get(k, 0)
                for k in (
                    "geometry_unresolved",
                    "facet_limit",
                    "event_limit",
                    "rough_untracked",
                )
            ):
                raise ValueError("Unresolved power in measurement check")
            return out["detectors"][target]["power_w"]
        return None
    if job.observable == "tip_mm":
        if not any(m.name == target and m.cantilever for m in job.assembly.mounts):
            raise ValueError("Expected a loaded mount")
        return report["mounts"][target]["tip_mm"]

    def value(model):
        if model.operation == "spectral_scene":
            if job.observable == "index_change":
                raise ValueError(
                    "Supply a monochromatic scene to compare index changes"
                )
            model = model.scene
        _, obj = mechanics.find(model.model_dump(), target)
        seq = (
            mechanics.indices(obj)
            if job.observable == "index_change"
            else obj.get("size_mm", [])
        )
        if job.index >= len(seq):
            raise ValueError("No matching index or dimension")
        return seq[job.index]

    base = value(job.assembly.scene)
    actual = value(scene)
    return (
        actual - base
        if job.observable == "index_change"
        else (actual - base) / base * 1e6
    )


def validate(job):
    if job.index and job.observable in {"tip_mm", "detector_w"}:
        raise ValueError("Index applies only to dimensions or indices")
    if len({r.label for r in job.readings}) != len(job.readings):
        raise ValueError("Duplicate measurement label")
    if all(r.split == "calibration" for r in job.readings):
        raise ValueError("At least one held-out measurement required")
    budget(job.assembly, len(job.readings))
    for row in job.readings:
        predict(job, row, False)


def solve(job):
    rows = []
    residuals = []
    for row in job.readings:
        predicted = predict(job, row, True)
        error = predicted - row.measured
        if row.split == "held_out":
            residuals.append(error)
        rows.append(
            dict(
                **row.model_dump(),
                predicted=predicted,
                residual=error,
                residual_over_u=error / row.standard_uncertainty
                if row.standard_uncertainty
                else None,
            )
        )
    peak = float(np.max(np.abs(residuals)))
    return dict(
        model_version=__version__,
        dataset=job.dataset.model_dump(),
        observable=job.observable,
        target=job.target,
        rows=rows,
        held_out=dict(
            count=len(residuals),
            bias=float(np.mean(residuals)),
            rmse=float(np.sqrt(np.mean(np.square(residuals)))),
            max_abs_error=peak,
            limit=job.max_abs_error,
            within_limit=None
            if job.max_abs_error is None
            else peak <= job.max_abs_error,
        ),
    )
