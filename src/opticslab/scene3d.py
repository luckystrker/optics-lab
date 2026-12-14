"""Steady single-band analog transport. Distinct from first-hit RGB rendering."""

from collections import Counter

import numpy as np

from . import microsurface, packet, volume
from .geometry3d import Shape, check_layout, dot, frame, nearest
from .scene import unit

OUTCOMES = (
    "detected",
    "escaped",
    "bulk_absorbed",
    "film_absorbed",
    "stop_absorbed",
    "polarizer_absorbed",
    "rough_untracked",
    "event_limit",
    "geometry_unresolved",
    "facet_limit",
    "barrel_absorbed",
)


def _beam_half(beam):
    pattern = beam.pattern
    if pattern is None:
        return [beam.radius_mm, beam.radius_mm, 0.0]
    ny, nx = pattern.fields[0].shape()
    dy = dx = pattern.pitch_um
    if pattern.focal_mm is not None:
        ny, nx = ny * pattern.padding, nx * pattern.padding
        scale = pattern.wavelength_nm * pattern.focal_mm / pattern.pitch_um
        dy, dx = scale / ny, scale / nx
    # Pixel centers, with the on-axis sample at index floor(N/2).
    return [(nx // 2) * dx / 1000, (ny // 2) * dy / 1000, 0.0]


def prepare(job, entrance=None):
    """Check all geometry, source bounds and material domains before tracing."""
    items = job.elements
    names = [obj.name for obj in [*items, *job.beams]]
    if entrance is not None:
        names.append(entrance.name)
    if len(set(names)) != len(names):
        raise ValueError("Beam and element names must be distinct")
    shapes = [Shape.from_item(obj) for obj in items]
    check_layout(items, shapes)
    screens = [obj for obj in items if obj.kind == "detector"]
    if not screens:
        raise ValueError("Expected at least one detector")
    by_name = {obj.name: obj for obj in items}
    pixels = sum(x * y for x, y in (s.pixels_xy for s in screens))
    allowed = {
        "mirror": {"reflected"},
        "rough": {"reflected"},
        "stop": {"passed"},
        "polarizer": {"passed"},
        "retarder": {"passed"},
        "lens": {"entered", "exited", "reflected", "refracted"},
        "block": {"entered", "exited", "scattered", "reflected"},
        "sphere": {"entered", "exited", "scattered", "reflected"},
    }
    for route in job.routes:
        if route.name in names or route.detector not in {s.name for s in screens}:
            raise ValueError("Expected a distinct route name and an existing detector")
        names.append(route.name)
        x, y = by_name[route.detector].pixels_xy
        pixels += x * y
        for step in route.via:
            if step.element not in by_name or step.event not in allowed.get(
                by_name[step.element].kind, ()
            ):
                raise ValueError("Unknown element or unsupported route event")
    if pixels > 2**20:
        raise ValueError("Too many detector and route pixels")
    sources = []
    if entrance is not None:
        if any(not entrance.support.separated(s) for s in shapes):
            raise ValueError("Wave handoff must be clear of all downstream elements")
        sources.append((entrance, -1, entrance.power_w))
    for beam in job.beams:
        basis = frame(beam.normal, beam.x_axis)
        if beam.polarization:
            beam.polarization.normalized()
        if beam.pattern and (
            beam.radius_mm or beam.pattern.wavelength_nm != job.wavelength_nm
        ):
            raise ValueError(
                "Pattern needs zero disk radius and matching wavelength in air"
            )
        support = Shape(beam.center_mm, basis, _beam_half(beam))
        if any(not support.separated(s) for s in shapes):
            raise ValueError("Beam support must start in air, clear of all elements")
        sources.append((beam, -1, beam.power_w))
    for j, (obj, s) in enumerate(zip(items, shapes, strict=True)):
        if obj.kind == "lens":
            for face in obj.faces:
                for film in face.layers:
                    film.layer().at(job.wavelength_nm)
        elif not s.sheet:
            if not np.isfinite(obj.absorption_per_m + obj.scattering_per_m):
                raise ValueError("Extinction outside numeric range")
            for film in obj.layers:
                film.layer().at(job.wavelength_nm)
            if obj.emission_w_m3:
                sources.append((obj, j, obj.emission_w_m3 * s.volume_m3))
    if (
        not sources
        or not all(0 < power / job.paths < np.inf for _, _, power in sources)
        or not np.isfinite(sum(power for _, _, power in sources))
    ):
        raise ValueError("At least one finite positive source is required")
    if len(sources) * job.paths * job.max_events * len(items) > 2**29:
        raise ValueError("Scene exceeds the CLI path budget. Split into smaller runs.")
    return shapes, sources


def _launch(source, j, shapes, size, rng):
    if j < 0:
        if hasattr(source, "sample"):
            return source.sample(size, rng)
        x, y, z = frame(source.normal, source.x_axis)
        d = np.tile(z, (size, 1))
        if source.pattern:
            result = source.pattern.propagate()
            if result.window_norm2 <= 0:
                raise ValueError("Cannot launch power from a dark pattern")
            image = result.intensity
            ids = rng.choice(
                image.size, size=size, p=image.ravel() / result.window_norm2
            )
            v, u = np.unravel_index(ids, image.shape)
            dy, dx = result.pitch_yx_um
            u = (u - image.shape[1] // 2) * dx / 1000
            v = (v - image.shape[0] // 2) * dy / 1000
        else:
            radius = source.radius_mm * np.sqrt(rng.random(size))
            angle = 2 * np.pi * rng.random(size)
            u, v = radius * np.cos(angle), radius * np.sin(angle)
        p = source.center_mm + u[:, None] * x + v[:, None] * y
        if source.polarization:
            a, b = source.polarization.normalized()
            return p, d, np.tile(a * x + b * y, (size, 1))
    else:
        s = shapes[j]
        if s.sphere:
            offsets = (
                unit(rng.normal(size=(size, 3)))
                * np.cbrt(rng.random((size, 1)))
                * s.half[0]
            )
        else:
            offsets = (rng.uniform(-1, 1, size=(size, 3)) * s.half) @ s.basis
        p = s.center + offsets
        d = unit(rng.normal(size=(size, 3)))
    return p, d, packet.unpolarized(d, rng)


class _Batch:
    def __init__(self, job, shapes, source, j, power, stream):
        self.job, self.shapes = job, shapes
        self.rng = np.random.default_rng(stream)
        self.p, self.d, self.e = _launch(source, j, shapes, job.paths, self.rng)
        self.medium = np.full(job.paths, j)
        self.last = np.full(job.paths, -1)
        self.region = np.zeros(job.paths, dtype=np.int16)
        self.live = np.ones(job.paths, bool)
        self.counts = dict.fromkeys(OUTCOMES, 0)
        self.power = power
        self.events = {obj.name: Counter() for obj in job.elements}
        self.pixels = {
            obj.name: np.zeros(obj.pixels_xy[::-1], dtype=np.int64)
            for obj in job.elements
            if obj.kind == "detector"
        }

        # A filter advances at most once per event, including repeated steps.
        self.filters = []
        self.selected = {}
        for route in job.routes:
            steps = [(step.element, step.event) for step in route.via]
            indices = {
                key: np.array([k == key for k in steps] + [False]) for key in set(steps)
            }
            self.filters.append((route, indices, np.zeros(job.paths, dtype=np.int32)))
            self.selected[route.name] = np.zeros_like(self.pixels[route.detector])

    def mark(self, name, event, ids):
        self.events[name][event] += len(ids)
        for _, indices, progress in self.filters:
            match = indices.get((name, event))
            if match is not None:
                progress[ids] += match[progress[ids]]

    def finish(self, ids, reason):
        self.counts[reason] += len(ids)
        self.live[ids] = False

    def flight(self):
        active = np.flatnonzero(self.live)
        medium = self.medium[active]
        dist, hit = nearest(
            self.shapes, self.p[active], self.d[active], medium, self.last[active]
        )
        self.finish(active[(hit < 0) & (medium < 0)], "escaped")
        self.finish(active[(hit < 0) & (medium >= 0)], "geometry_unresolved")
        for j in np.unique(medium[medium >= 0]):
            obj = self.job.elements[j]
            if obj.kind == "lens":
                continue
            k = obj.absorption_per_m + obj.scattering_per_m
            if not k:
                continue
            idx = np.flatnonzero((medium == j) & (hit >= 0))
            # Exponential free path in mm, before the next surface.
            distance = self.rng.exponential(size=len(idx)) * (1000 / k)
            inside = distance < dist[idx]
            idx = idx[inside]
            ids = active[idx]
            hit[idx] = -1
            self.p[ids] += self.d[ids] * distance[inside, None]
            absorb = self.rng.random(len(ids)) < obj.absorption_per_m / k
            self.finish(ids[absorb], "bulk_absorbed")
            scatter = ids[~absorb]
            self.events[obj.name]["absorbed"] += int(absorb.sum())
            self.mark(obj.name, "scattered", scatter)
            self.d[scatter] = packet.scatter(self.d[scatter], obj.g, self.rng)
            self.e[scatter] = packet.unpolarized(self.d[scatter], self.rng)
            self.last[scatter] = -1
        for j in np.unique(hit[hit >= 0]):
            select = hit == j
            ids = active[select]
            self.p[ids] += dist[select, None] * self.d[ids]
            self.last[ids] = j
            if self.job.elements[j].kind == "lens":
                self.lens(j, ids)
            elif self.shapes[j].sheet:
                self.panel(j, ids)
            else:
                self.interface(j, ids)

    def interface(self, j, ids):
        obj = self.job.elements[j]
        n, ambiguous = self.shapes[j].normals(self.p[ids])
        leaving = self.medium[ids] == j
        n[leaving] *= -1
        bad = ambiguous | (-dot(self.d[ids], n) < 2e-8)
        self.finish(ids[bad], "geometry_unresolved")
        for exit_side in (False, True):
            mask = (leaving == exit_side) & ~bad
            if mask.any():
                n1, n2 = (obj.n, 1.0) if exit_side else (1.0, obj.n)
                self.cross(
                    j,
                    ids[mask],
                    n[mask],
                    n1,
                    n2,
                    obj,
                    exit_side,
                    "exited" if exit_side else "entered",
                )

    def lens(self, j, ids):
        obj = self.job.elements[j]
        face, normal, barrel, residual = self.shapes[j].surface(self.p[ids])
        self.finish(ids[barrel], "barrel_absorbed")
        cosine = dot(self.d[ids], normal)
        bad = (abs(cosine) < 2e-8) | (residual > 1e-8)
        self.finish(ids[bad & ~barrel], "geometry_unresolved")
        indices = [1.0, *obj.indices, 1.0]
        for k, f in enumerate(obj.faces):
            for reverse in (False, True):
                mask = ~bad & ~barrel & (face == k) & ((cosine < 0) == reverse)
                if not mask.any():
                    continue
                i, o = (k + 1, k) if reverse else (k, k + 1)
                entry = i in (0, len(indices) - 1)
                exit_side = o in (0, len(indices) - 1)
                event = "entered" if entry else "exited" if exit_side else "refracted"
                group = ids[mask]
                # Check adjacency independently of the intersection routine.
                valid = (
                    (self.medium[group] < 0)
                    if entry
                    else ((self.medium[group] == j) & (self.region[group] == i))
                )
                self.finish(group[~valid], "geometry_unresolved")
                if not valid.any():
                    continue
                transmitted = self.cross(
                    j,
                    group[valid],
                    normal[mask][valid] * (1 if reverse else -1),
                    indices[i],
                    indices[o],
                    f,
                    reverse,
                    event,
                )
                self.region[transmitted] = 0 if exit_side else o

    def cross(self, j, ids, n, n1, n2, finish, reverse, event):
        name = self.job.elements[j].name
        events = self.events[name]
        if finish.rough_alpha is not None:
            out, field, t, order, limit = microsurface.walk(
                self.d[ids],
                self.e[ids],
                n,
                n1,
                n2,
                finish.rough_alpha,
                self.job.max_facet_hits,
                self.rng,
            )
            events.update(
                facet_hits=int(order.sum()), multiple_hits=int((order > 1).sum())
            )
            self.finish(ids[limit], "facet_limit")
            r = ~t & ~limit
            t &= ~limit
        else:
            layers = tuple(f.layer() for f in finish.layers)
            out, field, r, t = packet.boundary(
                self.d[ids],
                self.e[ids],
                n,
                n1,
                n2,
                layers[::-1] if reverse else layers,
                self.job.wavelength_nm,
                self.rng,
            )
            self.finish(ids[~(r | t)], "film_absorbed")
            events["film_absorbed"] += int((~(r | t)).sum())
        self.d[ids], self.e[ids] = out, field
        self.medium[ids[t]] = -1 if event == "exited" else j
        self.mark(name, "reflected", ids[r])
        self.mark(name, event, ids[t])
        return ids[t]

    def panel(self, j, ids):
        obj, s = self.job.elements[j], self.shapes[j]
        kind = obj.kind
        x, _, normal = s.basis
        d, e = self.d[ids], self.e[ids]
        self.events[obj.name]["hits"] += len(ids)
        if kind == "detector":
            uv = ((self.p[ids] - s.center) @ s.basis[:2].T) / obj.size_mm + 0.5
            px, py = np.clip(
                np.floor(uv * obj.pixels_xy).astype(int), 0, np.array(obj.pixels_xy) - 1
            ).T
            np.add.at(self.pixels[obj.name], (py, px), 1)
            for route, _, progress in self.filters:
                if route.detector == obj.name:
                    sel = progress[ids] == len(route.via)
                    np.add.at(self.selected[route.name], (py[sel], px[sel]), 1)
            self.finish(ids, "detected")
        elif kind == "stop":
            r = np.linalg.norm(self.p[ids] - s.center, axis=1)
            passed = (r <= obj.opening_radius_mm) & (obj.opening_radius_mm > 0)
            self.mark(obj.name, "passed", ids[passed])
            self.finish(ids[~passed], "stop_absorbed")
        elif kind == "mirror":
            self.mark(obj.name, "reflected", ids)
            # Perfect conductor, including the sign change of tangential E.
            self.d[ids] = unit(d - 2 * (d @ normal)[:, None] * normal)
            self.e[ids] = -e + 2 * (e @ normal)[:, None] * normal
        elif kind == "rough":
            n = np.where((d @ normal < 0)[:, None], normal, -normal)
            out, field, live = packet.rough_bounce(
                d, e, n, obj.alpha, obj.n_out, self.rng
            )
            self.d[ids], self.e[ids] = out, field
            self.finish(ids[~live], "rough_untracked")
            self.mark(obj.name, "reflected", ids[live])
        elif kind in ("polarizer", "retarder"):
            self.e[ids], passed = packet.plate(
                d, e, x, getattr(obj, "retardance_deg", None), self.rng
            )
            self.mark(obj.name, "passed", ids[passed])
            self.finish(ids[~passed], "polarizer_absorbed")
        else:
            raise ValueError("Unsupported optical panel")

    def run(self):
        for _ in range(self.job.max_events):
            if not self.live.any():
                break
            self.flight()
        self.finish(np.flatnonzero(self.live), "event_limit")
        paths = self.job.paths
        if (
            sum(self.counts.values()) != paths
            or sum(a.sum() for a in self.pixels.values()) != self.counts["detected"]
        ):
            raise ArithmeticError("Packet ledger does not close")
        return dict(
            launched_w=self.power,
            counts=self.counts,
            power_w={k: self.power * (v / paths) for k, v in self.counts.items()},
            fraction_wilson95={
                k: volume._wilson(v, paths) for k, v in self.counts.items()
            },
            route_fraction_wilson95={
                k: volume._wilson(int(a.sum()), paths) for k, a in self.selected.items()
            },
            route_counts={k: int(a.sum()) for k, a in self.selected.items()},
            detector_counts={k: int(a.sum()) for k, a in self.pixels.items()},
            events={k: dict(v) for k, v in self.events.items()},
        )


def trace(job, entrance=None):
    """Run a validated jobs.Scene3D request, with one independent batch per source."""
    shapes, sources = prepare(job, entrance)
    return _run(job, shapes, sources)


def dark(job):
    """Detector and route grids for a completely dark hybrid port."""
    return _run(job, [], [])


def _run(job, shapes, sources):
    streams = np.random.SeedSequence(job.seed).spawn(len(sources))
    images = {
        obj.name: np.zeros(obj.pixels_xy[::-1])
        for obj in job.elements
        if obj.kind == "detector"
    }
    selected = {
        route.name: np.zeros_like(images[route.detector]) for route in job.routes
    }
    batches = {}
    for (source, j, power), stream in zip(sources, streams, strict=True):
        batch = _Batch(job, shapes, source, j, power, stream)
        batches[source.name] = batch.run()
        for name, counts in batch.pixels.items():
            images[name] += counts * (power / job.paths)
        for name, counts in batch.selected.items():
            selected[name] += counts * (power / job.paths)
    screens = {}
    for obj in job.elements:
        if obj.kind == "detector":
            image = images[obj.name]
            area = float(np.prod(np.array(obj.size_mm) / 1000) / image.size)
            screens[obj.name] = dict(
                power_w=float(image.sum()),
                pixel_area_m2=area,
                irradiance_w_m2=(image / area).tolist(),
            )
    routes = {}
    for route in job.routes:
        image = selected[route.name]
        area = screens[route.detector]["pixel_area_m2"]
        routes[route.name] = dict(
            detector=route.detector,
            power_w=float(image.sum()),
            irradiance_w_m2=(image / area).tolist(),
        )
    launched = sum(b["launched_w"] for b in batches.values())
    totals = {k: sum(b["power_w"][k] for b in batches.values()) for k in OUTCOMES}
    return dict(
        launched_w=launched,
        power_w=totals,
        ledger_residual_w=launched - sum(totals.values()),
        detectors=screens,
        routes=routes,
        sources=batches,
    )
