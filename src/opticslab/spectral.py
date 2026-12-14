"""Incoherent spectral integration of complete monochromatic optical calculations."""

import hashlib
from pathlib import Path

import numpy as np

from . import films
from .parameters import cost, locate, ray_stage, screens

H = 6.62607015e-34
C = 299792458.0
E = 1.602176634e-19
CIE_SHA256 = "fa663e3535a7e0763a745993a1f0a192eb0275ac46ad2d1befd7626841e713c1"
D65_SHA256 = "e76f210bffff3d552ef7113025da5f325d5dfec200dd4b878b1a2f3a507032cb"


def _cie_table(path, wavelength_nm, digest):
    data = Path(path).read_bytes()
    if hashlib.sha256(data).hexdigest() != digest:
        raise ValueError("Unexpected CIE table digest")
    table = np.loadtxt(data.splitlines(), delimiter=",")
    x = np.asarray(wavelength_nm, float)
    if x.ndim != 1 or not ((table[0, 0] <= x) & (x <= table[-1, 0])).all():
        raise ValueError(
            f"CIE table covers {table[0, 0]:g} through {table[-1, 0]:g} nm"
        )
    return x, table


def d65(path, wavelength_nm):
    """Interpolate supplied CIE D65 spectral power, DOI 10.25039/CIE.DS.hjfjmt59."""
    x, table = _cie_table(path, wavelength_nm, D65_SHA256)
    return np.interp(x, table[:, 0], table[:, 1]).tolist()


def cie1931(path, wavelength_nm):
    """Read an unmodified CIE 1931 2° CSV supplied by the caller, DOI 10.25039/CIE.DS.xvudnb9b."""
    x, table = _cie_table(path, wavelength_nm, CIE_SHA256)
    return np.column_stack(
        [np.interp(x, table[:, 0], channel) for channel in table[:, 1:].T]
    ).tolist()


def fractions(wavelength_nm, weights, mode):
    w = np.asarray(wavelength_nm, float)
    f = np.array(weights, float)
    if (
        w.ndim != 1
        or not len(w)
        or f.shape != w.shape
        or not np.isfinite([w, f]).all()
        or np.any(w <= 0)
        or np.any(np.diff(w) <= 0)
        or np.any(f < 0)
        or not f.max() > 0
    ):
        raise ValueError(
            "Expected increasing wavelengths and matching nonnegative spectrum of positive integral"
        )
    f /= f.max()
    if mode == "density":
        if len(w) < 2:
            raise ValueError("Spectral density needs two or more wavelengths")
        dw = np.diff(w)
        f *= 0.5 * (np.r_[0, dw] + np.r_[dw, 0])
    elif mode != "lines":
        raise ValueError("Expected density or lines")
    if not 0 < f.sum() < np.inf:
        raise ValueError("Invalid spectral integral")
    return f / f.sum()


def _sources(model):
    if model.operation == "scene3d":
        return [b.name for b in model.beams] + [
            s.name for s in model.elements if getattr(s, "emission_w_m3", 0) > 0
        ]
    return [
        model.wave.source.name if model.operation == "hybrid" else model.source.name
    ]


def parameter(kind, values, w):
    if kind == "silica":
        return np.array([films.silica(nm) for nm in w])
    if len(values) != len(w):
        raise ValueError("Spectral parameter length does not match wavelength count")
    return np.array(values)


def bands(job):
    """Construct and validate each physical band, preserving the original request."""
    w = job.wavelength_nm
    base = job.scene
    names = _sources(base)
    if set(job.source_weights) - set(names):
        raise ValueError("Unknown source name in spectrum")
    default = fractions(w, job.weights, job.mode)
    spectra = {
        name: fractions(w, job.source_weights[name], job.mode)
        if name in job.source_weights
        else default
        for name in names
    }
    if job.cmf_xyz is not None and len(job.cmf_xyz) != len(w):
        raise ValueError("One observer triple is required per wavelength")
    for name, q in job.quantum_efficiency.items():
        if not name or len(q) != len(w):
            raise ValueError(
                "Each named quantum efficiency needs one sample per wavelength"
            )
    if len({tuple(s.path) for s in job.dispersion}) != len(job.dispersion):
        raise ValueError("Duplicate spectral parameter")
    table = [parameter(s.kind, getattr(s, "values", None), w) for s in job.dispersion]
    if cost(job) > 2**27:
        raise ValueError("Split the spectral calculation into smaller batches")
    pixels = sum(np.prod(obj.pixels_xy) for obj in screens(base).values())
    if (
        pixels
        * (
            1
            + len(job.quantum_efficiency)
            + 3 * (job.cmf_xyz is not None)
            + len(w) * job.save_cube
        )
        > 2**22
    ):
        raise ValueError("Reduce spectral output size")
    ray = ray_stage(base)
    seeds = np.random.SeedSequence(ray.seed).generate_state(len(w)) if ray else None
    for i, nm in enumerate(w):
        request = base.model_dump()
        for series, values in zip(job.dispersion, table, strict=True):
            target, key = locate(request, series.path)
            field = next(k for k in reversed(series.path) if isinstance(k, str))
            if field not in {
                "indices",
                "n",
                "n_out",
                "k",
                "absorption_per_m",
                "scattering_per_m",
                "g",
                "reflectance",
                "retardance_deg",
                "delay_nm",
                "rough_alpha",
                "alpha",
                "opening_radius_mm",
            }:
                raise ValueError("Unsupported spectral parameter")
            if series.kind == "silica" and field not in ("indices", "n", "n_out"):
                raise ValueError("Silica requires a real refractive index parameter")
            target[key] = float(values[i]) + (
                target[key] if series.kind == "offset" else 0.0
            )
        hybrid = base.operation == "hybrid"
        if hybrid:
            request["wave"]["wavelength_nm"] = request["rays"]["wavelength_nm"] = nm
        else:
            request["wavelength_nm"] = nm
        if ray:
            stage = request["rays"] if hybrid else request
            stage["seed"] = int(seeds[i])
            for beam in stage["beams"]:
                if beam["pattern"]:
                    beam["pattern"]["wavelength_nm"] = nm
        active = any(s[i] > 0 for s in spectra.values())
        if active and base.operation == "scene3d":
            for beam in request["beams"]:
                beam["power_w"] *= float(spectra[beam["name"]][i])
            request["beams"] = [b for b in request["beams"] if b["power_w"] > 0]
            for obj in request["elements"]:
                if obj.get("emission_w_m3"):
                    obj["emission_w_m3"] *= float(spectra[obj["name"]][i])
        elif active:
            source = (request["wave"] if hybrid else request)["source"]
            source["power_w"] *= float(spectra[source["name"]][i])
        band = type(base).model_validate(request)
        yield band if active else None


def power_budget(result):
    if "power_w" in result:
        return result["power_w"]
    return dict(
        detected=sum(a["power_w"] for a in result["detectors"].values()),
        pupil_rejected=result["pupil_rejected_w"],
        wave_blocked=sum(result["blocked_w"].values()),
    )


def solve(job):
    sensors = screens(job.scene)
    images = {k: np.zeros(s.pixels_xy[::-1]) for k, s in sensors.items()}
    xyz = (
        {k: np.zeros((*a.shape, 3)) for k, a in images.items()}
        if job.cmf_xyz is not None
        else {}
    )
    channels = {
        k: {name: np.zeros_like(a) for name in job.quantum_efficiency}
        for k, a in images.items()
    }
    samples = []
    totals = {}
    launched = 0.0
    for i, band in enumerate(bands(job)):
        nm = job.wavelength_nm[i]
        result = band.solve() if band is not None else None
        row = dict(
            wavelength_nm=nm,
            launched_w=result["launched_w"] if result else 0.0,
            detector_w={},
        )
        if job.save_cube:
            row["irradiance_w_m2"] = {}
        samples.append(row)
        launched += row["launched_w"]
        if result:
            for key, amount in power_budget(result).items():
                totals[key] = totals.get(key, 0.0) + amount
        for name, obj in sensors.items():
            irradiance = (
                np.array(result["detectors"][name]["irradiance_w_m2"])
                if result
                else np.zeros_like(images[name])
            )
            area = float(np.prod(np.asarray(obj.size_mm) * 0.001) / irradiance.size)
            row["detector_w"][name] = float(irradiance.sum() * area)
            if job.save_cube:
                row["irradiance_w_m2"][name] = irradiance.tolist()
            images[name] += irradiance
            if xyz:
                xyz[name] += 683 * irradiance[..., None] * np.array(job.cmf_xyz[i])
            for channel, qe in job.quantum_efficiency.items():
                channels[name][channel] += (
                    irradiance * area * (E * nm * 1e-9 / (H * C)) * qe[i]
                )
    detectors = {}
    for name, obj in sensors.items():
        image = images[name]
        area = float(np.prod(np.asarray(obj.size_mm) * 0.001) / image.size)
        record = dict(
            power_w=float(image.sum() * area),
            pixel_area_m2=area,
            irradiance_w_m2=image.tolist(),
        )
        if xyz:
            integrated = xyz[name].sum(axis=(0, 1)) * area
            record.update(
                XYZ_per_m2=xyz[name].tolist(),
                XYZ=integrated.tolist(),
                xy=(integrated[:2] / integrated.sum()).tolist()
                if integrated.sum() > 0
                else None,
                luminous_flux_lm=float(integrated[1]),
            )
        record["channels"] = {
            k: dict(current_a=float(a.sum()), pixel_current_a=a.tolist())
            for k, a in channels[name].items()
        }
        detectors[name] = record
    return dict(
        launched_w=launched,
        power_w=totals,
        ledger_residual_w=launched - sum(totals.values()),
        detectors=detectors,
        samples=samples,
    )
