"""Manufacturing variation, with independent replication of packet sampling."""

import math

import numpy as np
from pydantic import ValidationError

from . import volume
from .parameters import cost, locate, ray_stage, screens


def factor(variables, correlation):
    n = len(variables)
    matrix = np.eye(n) if correlation is None else np.asarray(correlation, float)
    if (
        matrix.shape != (n, n)
        or not np.isfinite(matrix).all()
        or np.max(abs(matrix - matrix.T)) > 1e-12
        or np.max(abs(np.diag(matrix) - 1)) > 1e-12
    ):
        raise ValueError("Expected symmetric unit-diagonal correlation matrix")
    values, vectors = np.linalg.eigh(matrix)
    if values.min() < -1e-12:
        raise ValueError("Correlation matrix must be positive semidefinite")
    for j, var in enumerate(variables):
        if var.distribution == "uniform" and np.any(np.delete(matrix[j], j) != 0):
            raise ValueError("Uniform variations must be independent")
    # Symmetric square root leaves independent uniform coordinates unmixed.
    return (vectors * np.sqrt(np.maximum(values, 0))) @ vectors.T


def samples(variables, correlation, size, rng):
    transform = factor(variables, correlation)
    z = rng.standard_normal((size, len(variables))) @ transform
    for j, v in enumerate(variables):
        if v.distribution == "uniform":
            z[:, j] = rng.uniform(-np.sqrt(3), np.sqrt(3), size)
    return z * np.array([v.sigma for v in variables])


def validate(job):
    scene = job.scene
    factor(job.variables, job.correlation)
    if len(set(v.name for v in job.variables)) != len(job.variables) or len(
        {tuple(v.path) for v in job.variables}
    ) != len(job.variables):
        raise ValueError("Expected distinct variable names and paths")
    data = scene.model_dump()
    for v in job.variables:
        parent, key = locate(data, v.path)
        step = v.sigma * job.step_sigma
        if not math.isfinite(step) or parent[key] + step == parent[key]:
            raise ValueError("Sensitivity step outside numerical resolution")
        if "wavelength_nm" in v.path or "pitch_um" in v.path:
            raise ValueError("Keep the wavelength and sampling grids fixed")
        if scene.operation == "spectral_scene" and any(
            v.path == ["scene", *s.path] and s.kind != "offset"
            for s in scene.dispersion
        ):
            raise ValueError(
                "Spectral replacement masks this parameter. Use an offset series."
            )
    if job.detector not in screens(scene):
        raise ValueError("Unknown detector")
    if job.metric == "current_a":
        if (
            scene.operation != "spectral_scene"
            or job.channel not in scene.quantum_efficiency
        ):
            raise ValueError("Expected a calibrated spectral channel")
    elif job.channel is not None:
        raise ValueError("Channel is for current only")
    if job.metric == "luminous_flux_lm" and (
        scene.operation != "spectral_scene" or scene.cmf_xyz is None
    ):
        raise ValueError("Luminous flux requires observer functions")
    if (job.metric == "roi_power_w") != (job.roi_xywh is not None):
        raise ValueError("ROI is required only for roi_power_w")
    if job.roi_xywh:
        x, y, w, h = job.roi_xywh
        nx, ny = screens(scene)[job.detector].pixels_xy
        if w <= 0 or h <= 0 or x + w > nx or y + h > ny:
            raise ValueError("ROI outside detector")
    if job.minimum is None and job.maximum is None:
        raise ValueError("Supply at least one specification limit")
    if (
        job.minimum is not None
        and job.maximum is not None
        and job.minimum > job.maximum
    ):
        raise ValueError("Inverted specification")
    repeats = job.repeats if ray_stage(scene) is not None else 1
    runs = (1 + job.samples + 2 * len(job.variables)) * repeats
    if (
        runs * cost(scene) > 2**29
        or runs
        * (len(scene.wavelength_nm) if scene.operation == "spectral_scene" else 1)
        > 32768
    ):
        raise ValueError("Reduce tolerance study size")


def metric(job, scene, out):
    d = out["detectors"][job.detector]
    if job.metric == "current_a":
        return d["channels"][job.channel]["current_a"]
    if job.metric in ("power_w", "luminous_flux_lm"):
        return d[job.metric]
    image = np.asarray(d["irradiance_w_m2"])
    sx, sy = screens(scene)[job.detector].size_mm
    ny, nx = image.shape
    if job.metric == "roi_power_w":
        x, y, w, h = job.roi_xywh
        return float(image[y : y + h, x : x + w].sum() * sx * sy * 1e-6 / image.size)
    if image.sum() <= 0:
        return None
    # Wave samples sit on the periodic FFT grid, ray bins at pixel centers.
    wave = ray_stage(scene) is None
    x = (np.arange(nx) - (nx // 2 if wave else (nx - 1) / 2)) * sx / nx
    y = (np.arange(ny) - (ny // 2 if wave else (ny - 1) / 2)) * sy / ny
    weights = image / image.sum()
    cx, cy = weights.sum(axis=0) @ x, weights.sum(axis=1) @ y
    if job.metric == "centroid_x_mm":
        return float(cx)
    if job.metric == "centroid_y_mm":
        return float(cy)
    return float(np.sqrt(np.sum(weights * ((x - cx) ** 2 + (y[:, None] - cy) ** 2))))


def _measure(job, delta, seeds):
    data = job.scene.model_dump()
    for variable, shift in zip(job.variables, delta, strict=True):
        parent, key = locate(data, variable.path)
        parent[key] += float(shift)
    values = []
    for seed in seeds:
        model = data.get("scene", data)
        rays = model.get("rays", model)
        if "seed" in rays:
            rays["seed"] = int(seed)
        try:
            scene = type(job.scene).model_validate(data)
            out = scene.solve()
            ledger = out.get("power_w", {})
            if any(
                ledger.get(k, 0) > 0
                for k in (
                    "geometry_unresolved",
                    "facet_limit",
                    "event_limit",
                    "rough_untracked",
                )
            ):
                return dict(status="unresolved")
            value = metric(job, scene, out)
            if value is None:
                return dict(status="dark")
            values.append(value)
        except ValidationError as err:
            return dict(
                status="invalid",
                reason=err.errors(include_input=False, include_context=False)[0]["msg"],
            )
        except (ValueError, ArithmeticError) as err:
            return dict(status="numerical", reason=str(err))
    mean = float(np.mean(values))
    variance = float(np.var(values, ddof=1) / len(values)) if len(values) > 1 else 0.0
    passed = (job.minimum is None or mean >= job.minimum) and (
        job.maximum is None or mean <= job.maximum
    )
    return dict(
        status="pass" if passed else "fail", value=mean, stderr=math.sqrt(variance)
    )


def solve(job):
    variable_rng, transport_rng = np.random.SeedSequence(job.seed).spawn(2)
    draws = samples(
        job.variables, job.correlation, job.samples, np.random.default_rng(variable_rng)
    )
    repeats = job.repeats if ray_stage(job.scene) is not None else 1
    seeds = transport_rng.generate_state((job.samples + 1) * repeats).reshape(
        -1, repeats
    )
    nominal = _measure(job, np.zeros(len(job.variables)), seeds[0])
    sensitivities = {}
    for j, var in enumerate(job.variables):
        step = np.zeros(len(job.variables))
        step[j] = var.sigma * job.step_sigma
        minus, plus = (_measure(job, sign * step, seeds[0]) for sign in (-1, 1))
        slope = None
        if "value" in minus and "value" in plus:
            slope = (plus["value"] - minus["value"]) / (2 * step[j])
        sensitivities[var.name] = dict(
            minus=minus,
            plus=plus,
            derivative=None if slope is None else float(slope),
            change_per_sigma=None if slope is None else float(slope * var.sigma),
        )
    rows = []
    for i, delta in enumerate(draws):
        rows.append(
            dict(index=i, offsets=delta.tolist(), **_measure(job, delta, seeds[i + 1]))
        )
    counts = {
        key: sum(row["status"] == key for row in rows)
        for key in ("pass", "fail", "invalid", "unresolved", "dark", "numerical")
    }
    values = [row["value"] for row in rows if "value" in row]
    summary = None
    if values:
        noise = float(np.mean([row["stderr"] ** 2 for row in rows if "value" in row]))
        variance = float(np.var(values, ddof=1)) if len(values) > 1 else None
        summary = dict(
            resolved=len(values),
            mean=float(np.mean(values)),
            quantiles_05_50_95=np.quantile(values, [0.05, 0.5, 0.95]).tolist(),
            observed_std=None if variance is None else math.sqrt(variance),
            rms_sampling_stderr=math.sqrt(noise),
            estimated_process_std=None
            if variance is None
            else math.sqrt(max(0.0, variance - noise)),
        )
    return dict(
        metric=job.metric,
        detector=job.detector,
        nominal=nominal,
        variables=[v.name for v in job.variables],
        input_mean_offsets=draws.mean(axis=0).tolist(),
        input_covariance=np.atleast_2d(np.cov(draws, rowvar=False)).tolist(),
        repeats=repeats,
        sensitivities=sensitivities,
        counts=counts,
        pass_fraction_bounds=[
            counts["pass"] / job.samples,
            1 - counts["fail"] / job.samples,
        ],
        pass_wilson95=volume._wilson(counts["pass"], job.samples)
        if len(values) == job.samples
        else None,
        statistics=summary,
        trials=rows,
    )
