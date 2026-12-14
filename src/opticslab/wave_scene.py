"""Coherent scalar transport on centered, folded free-space paths in 3D."""

from graphlib import CycleError, TopologicalSorter

import numpy as np

from . import asphere, pupil, wave
from .geometry3d import EPS, frame
from .scene import unit


def _align(field, axes, target):
    """Change between coincident Cartesian sample grids, including mirror parity."""
    rotation = target @ axes.T
    nearest = np.rint(rotation).astype(int)
    if np.max(abs(rotation - nearest)) > 1e-8 or abs(np.linalg.det(nearest)) != 1:
        raise ValueError(
            "Recombination and sensor grids need matching axes up to signed permutations"
        )
    if field is None:
        return None
    if nearest[0, 1]:
        field = field.T
    # Reflect around floor(N/2). On even periodic grids the Nyquist edge wraps.
    for axis, sign in enumerate(nearest.sum(axis=1)):
        if sign < 0:
            n = field.shape[1 - axis]
            field = np.take(field, (2 * (n // 2) - np.arange(n)) % n, axis=1 - axis)
    return field


def _mask(obj, job):
    n = job.samples
    u = (np.arange(n) - n // 2) * job.pitch_um / 1000
    q = u[:, None] ** 2 + u[None, :] ** 2
    if obj.kind == "lens":
        asphere.check_profiles(obj)
        if any(f.layers or f.rough_alpha is not None for f in obj.faces):
            raise ValueError("Wave lens requires bare smooth profiles")
        aperture = q <= obj.radius_mm**2
        z = np.array(
            [asphere.sag(f, np.minimum(q, obj.radius_mm**2))[0] for f in obj.faces]
        )
        path = np.tensordot(np.array(obj.indices) - 1, np.diff(z, axis=0), axes=1)
        phase = path * (2 * np.pi * 1e6 / job.wavelength_nm)
        for axis in (0, 1):
            pairs = np.diff(phase, axis=axis)
            lit = np.diff(aperture.astype(int), axis=axis) == 0
            lit &= np.take(aperture, np.arange(n - 1), axis=axis)
            if np.any(abs(pairs[lit]) > np.pi):
                raise ValueError("Thin lens phase undersampled. Reduce pitch.")
        return aperture * np.exp(1j * phase)
    if obj.kind == "stop":
        return (q <= obj.opening_radius_mm**2) & (obj.opening_radius_mm > 0)
    if obj.kind == "phase":
        delay = obj.delay_nm
        if obj.delay_map_nm is not None:
            if len(obj.delay_map_nm) != n or any(
                len(row) != n for row in obj.delay_map_nm
            ):
                raise ValueError("Phase map must match the incident grid")
            delay = delay + np.asarray(obj.delay_map_nm)
            for axis in (0, 1):
                if np.any(abs(np.diff(delay, axis=axis)) > job.wavelength_nm / 2):
                    raise ValueError("Phase map undersampled. Reduce pitch.")
        return np.exp(2j * np.pi * (delay / job.wavelength_nm))
    return 1.0


def _next(nodes, sender, d):
    candidates = []
    for name, obj in nodes.items():
        shift = np.subtract(obj.center_mm, sender.center_mm)
        length = shift @ d
        if length > EPS and np.linalg.norm(shift - length * d) < EPS:
            candidates.append((float(length), name))
    if not candidates:
        raise ValueError(f"No centered receiving port downstream from {sender.name}")
    return min(candidates)


def _paths(obj, d, axes, job):
    u = frame(obj.normal, obj.x_axis)
    cosine = abs(u[2] @ d)
    if obj.kind in ("mirror", "splitter"):
        if cosine < 1e-6:
            raise ValueError("Grazing fold")
        # Require full coverage of the incident sampled square on a tilted optic.
        projected = axes - np.outer((axes @ u[2]) / (d @ u[2]), d)
        footprint = abs(u[:2] @ projected.T).sum(axis=1) * job.width_mm
        if np.any(footprint > np.array(obj.size_mm) + EPS):
            raise ValueError("Fold does not cover the wave grid")
        reflect = np.eye(3) - 2 * np.outer(u[2], u[2])
        if obj.kind == "mirror":
            return [(unit(reflect @ d), axes @ reflect, -1.0)]
        return [
            (d, axes, np.sqrt(1 - obj.reflectance)),
            (unit(reflect @ d), axes @ reflect, 1j * np.sqrt(obj.reflectance)),
        ]
    if abs(cosine - 1) > 1e-12:
        raise ValueError(
            "Lens, mask and sensor planes must be normal to the central path"
        )
    if obj.kind == "detector":
        if (
            obj.pixels_xy != [job.samples] * 2
            or np.max(abs(np.array(obj.size_mm) - job.width_mm)) > EPS
        ):
            raise ValueError(
                "Detector pixels and pitch must match the full sampled grid"
            )
        _align(None, axes, u[:2])
        return []
    if obj.kind == "phase" and obj.delay_map_nm is not None:
        _align(None, u[:2], axes)
    if obj.kind == "stop":
        if np.any(
            abs(u[:2] @ axes.T).sum(axis=1) * job.width_mm > np.array(obj.size_mm) + EPS
        ):
            raise ValueError("Stop must cover the sampled square")
    return [(d, axes, 1.0)]


def layout(job):
    """Resolve centered connections once. Edges carry transverse frames."""
    source = job.source
    nodes = {obj.name: obj for obj in job.elements}
    if len(nodes) != len(job.elements) or source.name in nodes:
        raise ValueError("Expected distinct optical names")
    points = np.array([obj.center_mm for obj in [source, *job.elements]])
    for i, point in enumerate(points):
        if np.any(np.linalg.norm(points[:i] - point, axis=1) <= EPS):
            raise ValueError("Coincident optical port centers")
    if hasattr(source, "field") and not source.field.samples().any():
        raise ValueError("A dark field cannot supply incident power")
    if job.samples**2 * len(nodes) > 2**23:
        raise ValueError("Wave network exceeds the grid budget")
    if job.pitch_um < job.wavelength_nm / 1000:
        raise ValueError("Choose pitch at least one wavelength for forward wave ports")
    axes = frame(source.normal, source.x_axis)
    incoming = {name: [] for name in nodes}
    outgoing = {}
    pending = [(source, axes[2], axes[:2])]
    while pending:
        sender, d, basis = pending.pop()
        length, receiver = _next(nodes, sender, d)
        key = (sender.name, receiver)
        if key in outgoing:
            _align(None, basis, outgoing[key][1])
            continue
        outgoing[key] = (length, basis)
        target = nodes[receiver]
        branches = _paths(target, d, basis, job)
        if incoming[receiver] and target.kind != "splitter":
            raise ValueError("Only a splitter accepts two distinct input ports")
        if len(incoming[receiver]) >= 2:
            raise ValueError("Too many inputs at splitter")
        if incoming[receiver]:
            previous = incoming[receiver][0][1]
            reflected = previous - 2 * (previous @ unit(target.normal)) * unit(
                target.normal
            )
            if np.linalg.norm(d - reflected) > 1e-8:
                raise ValueError("Splitter inputs must address the same output pair")
        incoming[receiver].append((sender.name, d, branches))
        pending.extend((target, v, b) for v, b, _ in branches)
    if any(not items for items in incoming.values()):
        raise ValueError("Unreachable wave element")
    try:
        order = list(
            TopologicalSorter(
                {k: [t[0] for t in values] for k, values in incoming.items()}
            ).static_order()
        )
    except CycleError as exc:
        raise ValueError("Closed wave paths are unsupported") from exc
    for obj in job.elements:
        if obj.kind in ("lens", "phase"):
            _mask(obj, job)
    return nodes, incoming, outgoing, order


def _power(a):
    return float(np.sum(abs(a) ** 2))


def solve(job):
    nodes, incoming, edges, order = layout(job)
    source = job.source
    if hasattr(source, "lens"):
        field, profile = pupil.trace(job)
        direct = source.power_w * profile["direct_fraction"]
    else:
        profile = None
        field = source.field.samples()
        direct = source.power_w
    norm = _power(field)
    if not 0 < norm < np.inf:
        raise ValueError("Source power outside numeric range")
    field = field / np.sqrt(norm) * np.sqrt(direct)
    first = next(key for key in edges if key[0] == source.name)
    fields = {first: field}
    screens, losses, legs = {}, {}, []
    for name in order:
        if name == source.name:
            continue
        obj = nodes[name]
        mask = _mask(obj, job)
        for sender, _, branches in incoming[name]:
            edge = sender, name
            length, basis = edges[edge]
            # Fields sharing this edge have already been coherently combined.
            incoming_field = fields.pop(edge)
            arrival = wave.propagate(
                incoming_field, job.pitch_um, job.wavelength_nm, length
            ).field
            legs.append(
                dict(
                    start=sender, end=name, distance_mm=length, power_w=_power(arrival)
                )
            )
            if obj.kind == "detector":
                aligned = _align(arrival, basis, frame(obj.normal, obj.x_axis)[:2])
                screens[name] = dict(
                    power_w=_power(aligned),
                    irradiance_w_m2=(
                        abs(aligned) ** 2 / (job.pitch_um * 1e-6) ** 2
                    ).tolist(),
                    field_real=aligned.real.tolist(),
                    field_imag=aligned.imag.tolist(),
                )
                continue
            if obj.kind == "phase" and obj.delay_map_nm is not None:
                mask = _align(mask, frame(obj.normal, obj.x_axis)[:2], basis)
            if obj.kind in ("lens", "stop"):
                losses[name] = _power(arrival[mask == 0])
            for direction, axes, weight in branches:
                _, receiver = _next(nodes, obj, direction)
                key = name, receiver
                arm = _align(arrival * mask * weight, axes, edges[key][1])
                fields[key] = fields.get(key, 0) + arm
    total = (
        source.power_w
        - direct
        + sum(v["power_w"] for v in screens.values())
        + sum(losses.values())
    )
    if fields or not np.isclose(total, source.power_w, rtol=1e-9, atol=0):
        raise ArithmeticError("Wave port power budget failed")
    return dict(
        detectors=screens,
        ray_pupil=profile,
        pupil_rejected_w=source.power_w - direct,
        blocked_w=losses,
        legs=legs,
        launched_w=source.power_w,
        ledger_residual_w=source.power_w - total,
    )
