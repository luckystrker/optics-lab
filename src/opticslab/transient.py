"""Piecewise motion, midpoint optical exposures and causal detector integration."""

import math

import numpy as np

from . import mechanics, spectral
from .parameters import cost, screens


def budget(assembly, n):
    base = assembly.scene
    bands = len(base.wavelength_nm) if base.operation == "spectral_scene" else 1
    if n * bands > 16384 or cost(base) * n > 2**28:
        raise ValueError("Reduce the number of optical samples")


def _pose_vector(pose):
    return (
        np.array([*pose.shift_mm, pose.angle_deg, pose.force_n])
        if pose
        else np.zeros(5)
    )


def interpolate(interval, f):
    a = interval.start
    b = interval.end or a

    def mix(x, y):
        return (1 - f) * x + f * y

    poses = {}
    for name in sorted(a.poses.keys() | b.poses.keys()):
        lpose = a.poses.get(name)
        rpose = b.poses.get(name)

        v = mix(_pose_vector(lpose), _pose_vector(rpose))
        poses[name] = dict(
            shift_mm=v[:3].tolist(), angle_deg=float(v[3]), force_n=float(v[4])
        )
    state = type(a)(temperature_c=mix(a.temperature_c, b.temperature_c), poses=poses)
    gain = interval.gain_start
    if interval.gain_end is not None:
        gain = mix(gain, interval.gain_end)
    return state, gain


def frames(job):
    t = 0.0
    for i, interval in enumerate(job.intervals):
        dt = interval.duration_s / interval.steps
        for j in range(interval.steps):
            mid = t + (j + 0.5) * dt
            if not t + j * dt < mid < t + (j + 1) * dt or not math.isfinite(
                mid + dt / 2
            ):
                raise ValueError("Time samples outside numeric resolution")
            state, gain = interpolate(interval, (j + 0.5) / interval.steps)
            scene, deformation = mechanics.deform(job.assembly, state)
            yield i, mid, dt, gain, scene, deformation
        t += interval.duration_s


def validate(job):
    n = sum(s.steps for s in job.intervals)
    budget(job.assembly, n + 2 * len(job.intervals))
    sensors = screens(job.assembly.scene)
    pixels = sum(math.prod(d.pixels_xy) for d in sensors.values())
    if pixels * (3 + n * job.save_frames) > 2**22 or n * len(sensors) > 65536:
        raise ValueError("Reduce transient image output size")
    for interval in job.intervals:
        mechanics.deform(job.assembly, interval.start)
        if interval.end:
            mechanics.deform(job.assembly, interval.end)
    for _ in frames(job):
        pass


def response(previous, watts, dt, tau):
    """Output at right edge and integral for a held input, initially at previous."""
    if tau == 0:
        return watts, watts * dt
    r = dt / tau
    if r == 0:
        raise ValueError("Response time outside numeric range")
    rise = -math.expm1(-r)
    # Avoid cancellation in dt - tau*(1-exp(-dt/tau)).
    weight = dt * r * (0.5 - r / 6 + r * r / 24) if r < 1e-4 else dt - tau * rise
    return previous * math.exp(-r) + watts * rise, previous * (
        tau * rise
    ) + watts * weight


def solve(job):
    names = screens(job.assembly.scene)
    images = {k: np.zeros(x.pixels_xy[::-1]) for k, x in names.items()}
    filtered = {k: np.zeros_like(x) for k, x in images.items()}
    state = {k: np.zeros_like(x) for k, x in images.items()}
    charges = {k: {} for k in names}
    rows = []
    totals = {}
    duration = sum(s.duration_s for s in job.intervals)
    launched = 0.0
    for idx, mid, dt, gain, scene, deformation in frames(job):
        out = scene.solve()
        launched += gain * dt * out["launched_w"]
        for key, p in spectral.power_budget(out).items():
            totals[key] = totals.get(key, 0.0) + gain * dt * p
        row = dict(
            interval=idx,
            time_s=mid,
            dt_s=dt,
            gain=gain,
            delta_k=deformation["delta_k"],
            detectors={},
        )
        for name, obj in screens(scene).items():
            record = out["detectors"][name]
            incident = np.asarray(record["irradiance_w_m2"]) * gain
            watts = incident * (math.prod(obj.size_mm) * 1e-6 / incident.size)
            images[name] += dt * watts
            state[name], area = response(state[name], watts, dt, job.response_s)
            filtered[name] += area
            for channel, values in record.get("channels", {}).items():
                charges[name][channel] = (
                    charges[name].get(channel, 0.0) + gain * dt * values["current_a"]
                )
            reading = dict(
                power_w=float(watts.sum()), end_response_w=float(state[name].sum())
            )
            if job.save_frames:
                reading["pixel_w"] = watts.tolist()
            row["detectors"][name] = reading
        rows.append(row)
    result = {}
    for k, image in images.items():
        result[k] = dict(
            energy_j=float(image.sum()),
            mean_power_w=float(image.sum() / duration),
            pixel_energy_j=image.tolist(),
            response_integral_j=float(filtered[k].sum()),
            pixel_response_integral_j=filtered[k].tolist(),
            end_response_w=float(state[k].sum()),
            tail_j=float(state[k].sum() * job.response_s),
            charge_c=charges[k],
        )
    return dict(
        duration_s=duration,
        launched_j=launched,
        energy_j=totals,
        ledger_residual_j=launched - sum(totals.values()),
        detectors=result,
        frames=rows,
    )
