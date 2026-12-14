"""Finite conjugate and reference-pupil imaging with one physical focal plane."""

import numpy as np

from . import axial, grating, response


def prepare(job):
    source = job.pupil
    pupils = []
    if source.kind == "traced" and any(
        len(g.indices) + 1 != len(g.faces) for g in source.lenses
    ):
        raise ValueError("Expected one index between adjacent faces")
    samples = job.samples
    for band in job.bands:
        if source.kind == "circular":
            if band.indices:
                raise ValueError("A circular reference has no refractive regions")
            p = axial.circular(source.na, job.collection_na, samples)
        else:
            if band.indices.keys() - {g.name for g in source.lenses}:
                raise ValueError("Unknown group in band indices")
            lenses = [
                g.model_copy(update=dict(indices=band.indices.get(g.name, g.indices)))
                for g in source.lenses
            ]
            p = axial.pupil(
                lenses,
                source.radius_mm,
                source.object_mm or np.inf,
                band.wavelength_nm,
                job.collection_na,
                samples,
            )
        pupils.append(p)
    incident = np.array([b.weight for b in job.bands])
    incident /= incident.max()
    incident /= incident.sum()
    passed = incident * [p.collected for p in pupils]
    weights = passed / passed.sum()
    focus = 0.0
    if source.kind == "traced":
        if isinstance(source.focus, str):
            numerator, denominator = weights @ np.array(
                [p.focus(source.focus) for p in pupils]
            )
            focus = float(numerator / denominator)
        else:
            focus = source.focus
    exit_plane = None
    if source.kind == "traced":
        exit_plane = source.exit_plane_mm
        if exit_plane is None:
            exit_plane = pupils[0].rear_limit_mm
    source_disk = job.bar_source
    work = 0
    for p, b in zip(pupils, job.bands, strict=True):
        length = b.wavelength_nm * 1e-6
        for dz in job.offsets_mm:
            field = p.project(focus + dz, length, samples, exit_plane)
            if (
                sum(
                    len(response.harmonics(f, field.cutoff, samples))
                    for f in job.cycles_per_mm
                )
                > 16384
            ):
                raise ValueError("Split the frequency sweep into smaller batches")
            if source_disk is not None:
                count = source_disk.samples if source_disk.sigma else 1
                work += count * sum(
                    grating.orders(field, source_disk.sigma, f)[1]
                    for f in job.cycles_per_mm
                )
                if work > 2**27:
                    raise ValueError(
                        "Use fewer directions or split the grating sweep into smaller batches"
                    )
    return pupils, incident, weights, focus, exit_plane


def solve(job):
    pupils, incident, weights, focus, exit_plane = prepare(job)
    bands = []
    for p, b, w in zip(pupils, job.bands, weights, strict=True):
        bands.append(
            dict(
                wavelength_nm=b.wavelength_nm,
                effective_na=float(np.sqrt(p.q2[-1])),
                direct_fraction=p.direct,
                collected_fraction=p.collected,
                detected_weight=float(w),
            )
        )
    rows = []
    for dz in job.offsets_mm:
        spreads, components, fields = [], [], []
        for p, b in zip(pupils, job.bands, strict=True):
            field = p.project(
                focus + dz, b.wavelength_nm * 1e-6, job.samples, exit_plane
            )
            out = field.spread()
            components.append(
                dict(
                    wavelength_nm=b.wavelength_nm,
                    cutoff_per_mm=out.cutoff,
                    parseval_error=out.parseval_error,
                    **field.stats,
                )
            )
            spreads.append(out)
            fields.append(field)
        rows.append(
            dict(
                offset_mm=dz,
                bands=components,
                optical_psf=response.profile(spreads, weights),
                contrast=response.contrasts(
                    spreads, weights, job.cycles_per_mm, job.slit_um * 0.001
                ),
            )
        )
        if job.bar_source is not None:
            rows[-1]["illuminated_bars"] = grating.image(
                fields, weights, job.bar_source, job.cycles_per_mm, job.slit_um * 0.001
            )
    return dict(
        focus_from_last_mm=focus if job.pupil.kind == "traced" else None,
        exit_plane_mm=exit_plane,
        bands=bands,
        collected_fraction=float(incident @ [p.collected for p in pupils]),
        planes=rows,
    )
