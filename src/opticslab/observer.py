"""Independent reference for the orbit viewer. Relative radiance, lengths in mm."""

from dataclasses import replace

import numpy as np

from . import eye, transport
from .scene import EPS, Solid, nearest, unit


def pupil_samples(count):
    """Normalized offsets in units of pupil diameter and area weights."""
    if count == 1:
        return np.zeros((1, 2)), np.ones(1)
    rings = {4: 1, 16: 2, 64: 4}[count]
    return eye.pupil(1, rings, 4 * rings)


def camera(job):
    p = job.pose
    center = np.array(
        [0.0, 0.0, job.center_height_mm - (1 - p.scale) * job.side_mm / 2]
    )
    az, el = np.deg2rad([p.azimuth_deg, p.elevation_deg])
    right = np.array([np.cos(az), np.sin(az), 0])
    out = np.array([np.sin(az) * np.cos(el), -np.cos(az) * np.cos(el), np.sin(el)])
    up = np.cross(out, right)
    origin = center + p.distance_mm * out + p.eye_offset_mm * right
    axis = np.stack((right, up))
    offsets = np.array(job.probes_uv) @ axis * p.field_mm
    slopes = (center - origin + offsets) / p.distance_mm
    focus = 1000 / p.distance_mm if p.focus_dpt is None else p.focus_dpt
    return origin, axis, slopes, focus


def grid(job, emitter, origin, rays, stop):
    """Sort every crossing of a grid plane. Independent of incremental traversal."""
    n = emitter.cells
    h = job.side_mm / n
    low = np.array([0, 0, job.center_height_mm]) - job.side_mm / 2
    values = np.zeros((n**3, 3))
    values[emitter.indices] = emitter.rgb_per_mm
    result = np.zeros((len(rays), 3))
    for k in range(0, len(rays), 256):
        d = rays[k : k + 256]
        m = len(d)
        # A finite cap beyond every possible crossing of the cube.
        far = np.linalg.norm(origin - low) + 2 * job.side_mm
        last = np.minimum(stop[k : k + m], far)
        planes = low + h * np.arange(n + 1)[:, None]
        t = np.divide(
            planes - origin,
            d[:, None, :],
            out=np.zeros((m, n + 1, 3)),
            where=abs(d[:, None, :]) >= 1e-14,
        ).reshape(m, -1)
        t = np.minimum(np.maximum(t, 0), last[:, None])
        t = np.column_stack((np.zeros(m), np.sort(t, axis=1), last))
        mid = (t[:, 1:] + t[:, :-1]) * 0.5
        xyz = (origin - low) + mid[..., None] * d[:, None, :]
        xyz = np.where(abs(d[:, None, :]) < 1e-14, origin - low, xyz)
        cell = np.floor(xyz / h)
        inside = ((cell >= 0) & (cell < n)).all(axis=2)
        idx = np.clip(cell, 0, n - 1).astype(int) @ np.array([n * n, n, 1])
        result[k : k + m] = np.einsum("ij,ijk->ik", np.diff(t) * inside, values[idx])
    return result


def shells(job, emitter, origin, rays, stop):
    """Intersect each sphere independently, including partial chords at blockers."""
    q = origin - [0, 0, job.center_height_mm]
    axis = -(rays @ q)
    b2 = (np.cross(rays, q) ** 2).sum(axis=1)
    x = np.sqrt(np.maximum(np.square(emitter.radii_mm) - b2[:, None], 0))
    chord = np.maximum(
        0,
        np.minimum(stop[:, None], axis[:, None] + x) - np.maximum(0, axis[:, None] - x),
    )
    return np.diff(chord, axis=1, prepend=0) @ np.array(emitter.rgb_per_mm)


def obstacles(job):
    p = job.pose
    solids = [s.solid() for s in job.objects]
    if p.support:
        solids.append(job.support.solid())
    if p.blocker != "off":
        s = getattr(job, "blocker_" + p.blocker).solid()
        shift = np.array([p.slide_mm, 0, 0])
        solids.append(
            replace(
                s,
                low=s.low + shift,
                high=s.high + shift,
                center=None if s.center is None else s.center + shift,
            )
        )
    return solids


def target_rgb(surface, pts):
    """Prescribed linear radiance. Optional pattern in object coordinates."""
    rgb = np.broadcast_to(np.array(surface.color, float), pts.shape).copy()
    tex = surface.pattern
    if tex:
        if tex.inset_rgb is not None:
            inside = np.sum(((pts - surface.center_mm) / surface.radii_mm) ** 2, axis=1)
            mask = (
                (abs(pts[:, 1] - surface.low_mm[1]) <= EPS)
                & (inside < tex.inset_radius_fraction**2)
                & (pts[:, 2] > surface.low_mm[2] + tex.inset_base_mm)
            )
            rgb[mask] = tex.inset_rgb
        rgb *= (
            1
            + tex.contrast
            * np.sin(pts @ tex.sine_rad_mm)
            * np.cos(pts @ tex.cosine_rad_mm)
        )[:, None]
    return rgb


class PatternedSolid(Solid):
    def __init__(self, surface):
        super().__init__(
            surface.name,
            surface.low_mm,
            surface.high_mm,
            surface.color,
            surface.gloss,
            surface.center_mm,
            surface.radii_mm,
        )
        object.__setattr__(self, "surface", surface)

    def material(self, points):
        normals, _ = super().material(points)
        return normals, target_rgb(self.surface, points)


def digital(job, local, d):
    """Trace the digital object, independently of physical obstructions."""
    spec = job.specimens[job.pose.specimen]
    if spec.lighting == "directional":
        image = transport.trace(
            [PatternedSolid(s) for s in spec.reference],
            local,
            d,
            job.toward_light,
            fill=job.fill,
            unit_rays=True,
        )
        return image.depth, image.surface, image.rgb
    depth, label = nearest([surf.solid() for surf in spec.reference], local, d)
    target = np.zeros_like(d)
    for i, surf in enumerate(spec.reference):
        select = label == i
        pts = np.broadcast_to(local, d.shape)[select] + d[select] * depth[select, None]
        target[select] = target_rgb(surf, pts)
    return depth, label, target


def local_position(job, world, rotate):
    """Rotate and scale the virtual object about the center of its bottom face."""
    foot = np.array([0, 0, job.center_height_mm - job.side_mm / 2])
    return ((world - foot) @ rotate) / job.pose.scale + foot


def bin_index(x):
    # Snap a narrow numerical band around each grid line towards the bin on
    # the positive side. Exact geometric aperture edges use transport.aperture.
    return np.floor(np.where(np.abs(x - np.round(x)) <= 1e-10, np.round(x), x))


def panel_signal(job, origin, rays, stops, rotate):
    """Backtrace a fixed array at z=0. Quantization is tied to the panel."""
    panel, p = job.panel, job.pose
    signal = np.zeros_like(rays)
    if origin[2] <= 0:
        return signal
    eligible = np.flatnonzero(rays[:, 2] < -1e-14)
    v = rays[eligible]
    feed = -origin[2] / v[:, 2]
    xy = origin[:2] + feed[:, None] * v[:, :2]
    group = panel.blocks[p.block_index] if p.model == "lenslet" else 1
    count = np.asarray(panel.active_pixels) // group
    pitch = panel.pixel_pitch_mm * group
    tile = bin_index(xy / pitch + count / 2)
    mask = (feed <= stops[eligible] + EPS) & ((tile >= 0) & (tile < count)).all(axis=1)
    if p.model == "lenslet":
        # The panel is one focal length below each thin lens. Invert the
        # outgoing slope to find a pixel. An opaque septum rejects other tiles.
        slopes = v[:, :2] / v[:, 2:]
        pixel = bin_index(group / 2 - p.f_number * group * slopes)
        mask &= ((pixel >= 0) & (pixel < group)).all(axis=1)
        slope = ((group - 1) / 2 - pixel[mask]) / (p.f_number * group)
    else:
        slope = np.zeros((np.count_nonzero(mask), 2))
    if not mask.any():
        return signal
    center = (tile[mask] + 0.5 - count / 2) * pitch
    # Evaluate each *fixed* panel value lazily. Its source view is defined by
    # the lens and pixel centers, independent of the observing pupil.
    top = job.center_height_mm + job.side_mm
    world = np.column_stack((center + top * slope, np.full(len(center), top)))
    d = unit(np.column_stack((-slope, -np.ones(len(center))))) @ rotate
    _, _, color = digital(job, local_position(job, world, rotate), d)
    signal[eligible[mask]] = panel.transmission * np.minimum(color, 1)
    return signal


def trace(job, origin, rays):
    p = job.pose
    spec = job.specimens[p.specimen]
    physical = obstacles(job)
    background = np.full((len(rays), 3), p.backdrop)
    if p.stripes:
        background[np.sin(160 * rays[:, 0]) < 0] *= 0.18
    base = transport.trace(
        physical, origin, rays, job.toward_light, background, job.fill, unit_rays=True
    )
    a = np.deg2rad(p.rotation_deg)
    c, s = np.cos(a), np.sin(a)
    rotate = np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]])
    local = local_position(job, origin, rotate)
    d = rays @ rotate
    depth, label, target = digital(job, local, d)
    depth = depth * p.scale
    visible = depth < base.depth
    target[~visible] = 0
    size = np.array(job.window_mm) * p.window_fraction
    if p.model in ("panel", "lenslet"):
        size = np.array(job.panel.active_pixels) * job.panel.pixel_pitch_mm
    direct = np.zeros(len(rays), bool)
    if (size > 0).all() and visible.any():
        point = origin + rays[visible] * depth[visible, None]
        direct[visible] = transport.aperture(origin, point, size)
        # Objects *behind* the virtual surface can still block the feed.
        direct[direct] &= (-origin[2] / rays[direct, 2]) <= base.depth[direct] + EPS
    if p.model == "volume":
        src = spec.emitters[p.emitter]
        fn = grid if src.kind == "grid" else shells
        signal = fn(job, src, local, d, base.depth / p.scale)
    elif p.model in ("panel", "lenslet"):
        signal = panel_signal(job, origin, rays, base.depth, rotate)
    elif p.model == "window":
        signal = direct[:, None] * target
    elif p.model == "ideal":
        signal = target
    else:
        signal = np.zeros_like(target)
    return (
        {
            "reference": np.where(visible[:, None], target, base.rgb),
            "candidate": base.rgb + signal,
            "target": target,
            "signal": signal,
            "visible": visible,
            "direct": direct,
        },
        depth,
        label,
        base,
    )


def solve(job):
    """Area-weighted pupil average and chief ray diagnostics at each sensor probe."""
    p = job.pose
    center, axes, slopes, focus = camera(job)
    chief, depths, labels, base = trace(job, center, unit(slopes))
    if p.pupil_mm == 0 or p.samples == 1:
        averaged = {k: v.astype(float) for k, v in chief.items()}
    else:
        xy, weights = pupil_samples(p.samples)
        averaged = {k: np.zeros_like(v, dtype=float) for k, v in chief.items()}
        for shift, w in zip(xy @ axes * p.pupil_mm, weights, strict=True):
            batch, *_ = trace(job, center + shift, unit(slopes - shift * focus / 1000))
            for key, value in batch.items():
                averaged[key] += value * w
    props = obstacles(job)
    targets = job.specimens[p.specimen].reference
    rows = []
    for i in range(len(slopes)):
        hit, real = int(labels[i]), int(base.surface[i])
        rows.append(
            {
                **{k: row[i].tolist() for k, row in averaged.items()},
                "chief": {
                    "reference": None if hit < 0 else targets[hit].name,
                    "reference_mm": None if hit < 0 else float(depths[i]),
                    "physical": None if real < 0 else props[real].name,
                    "physical_mm": None if real < 0 else float(base.depth[i]),
                    "visible": bool(chief["visible"][i]),
                    "direct": bool(chief["direct"][i]),
                },
            }
        )
    return {"eye_mm": center.tolist(), "probes": rows}
