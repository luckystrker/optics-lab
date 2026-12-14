"""One-way field-to-packet conversion by a power-normalized spectrogram."""

import numpy as np

from . import packet, scene3d
from .geometry3d import Shape
from .scene import unit


def tiles(field, window):
    """Return local pixel and Fourier weights and their original grid indices."""
    a = np.asarray(field, complex)
    if (
        a.ndim != 2
        or len(a) < 2
        or a.shape[0] != a.shape[1]
        or not np.isfinite(a).all()
    ):
        raise ValueError("Expected a finite square field")
    n = len(a)
    if window is None:
        idx = np.arange(n * n).reshape(1, n, n)
        part = a[None, :, :]
    else:
        if (
            type(window) is not int
            or not 4 <= window <= n
            or window % 2
            or n % (window // 2)
        ):
            raise ValueError(
                "Even window from 4 to grid width, with half-window dividing the grid"
            )
        # Sine windows with 50% overlap form a squared partition of unity.
        x = np.arange(window)
        w = np.sin(np.pi * (x + 0.5) / window)
        ix = (np.arange(0, n, window // 2)[:, None] + x - window // 2) % n
        idx = (n * ix[:, None, :, None] + ix[None, :, None, :]).reshape(
            -1, window, window
        )
        part = a.ravel()[idx] * np.outer(w, w)
    spatial = abs(part) ** 2
    angular = abs(np.fft.fft2(part, norm="ortho")) ** 2
    if not np.isclose(angular.sum(), np.sum(abs(a) ** 2), rtol=1e-12, atol=0):
        raise ArithmeticError("Window power mismatch")
    return spatial, angular, idx


class Entrance:
    def __init__(self, job, field=None):
        screen = next(
            (
                x
                for x in job.wave.elements
                if x.name == job.port and x.kind == "detector"
            ),
            None,
        )
        if screen is None or job.wave.wavelength_nm != job.rays.wavelength_nm:
            raise ValueError("Expected a wave detector port and matching wavelengths")
        if job.window is not None and (
            job.window > job.wave.samples
            or job.window % 2
            or job.wave.samples % (job.window // 2)
        ):
            raise ValueError("Invalid hybrid window or stride")
        self.name = job.port
        self.n = job.wave.samples
        self.pitch_mm = job.wave.pitch_um / 1000
        self.wavelength_nm = job.wave.wavelength_nm
        self.support = Shape.from_item(screen)
        self.power_w = job.wave.source.power_w
        self.basis = self.support.basis.copy()
        # A two-sided monitor can face against propagation. Its image axes
        # stay fixed while the longitudinal direction follows the arriving leg.
        from .wave_scene import layout

        _, incoming, _, _ = layout(job.wave)
        self.basis[2] = incoming[job.port][0][1]
        if field is not None:
            self.power_w = float(np.sum(abs(field) ** 2))
            self.space, self.angles, self.idx = tiles(field, job.window)
            self.side = self.angles.shape[1]
            self.freq = (
                np.fft.fftfreq(self.side, d=self.pitch_mm) * self.wavelength_nm * 1e-6
            )

    def sample(self, size, rng):
        # Choose a window and direction jointly, then a point from that
        # window's intensity. The exact input pixel marginal is preserved.
        bins = rng.choice(
            self.angles.size, size, p=self.angles.ravel() / self.angles.sum()
        )
        group, fy, fx = np.unravel_index(bins, self.angles.shape)
        order = np.argsort(group)
        points = np.empty(size, dtype=int)
        unique, first, counts = np.unique(group, return_index=True, return_counts=True)
        for k, start, count in zip(unique, first, counts, strict=True):
            prob = self.space[k].ravel()
            points[order[start : start + count]] = rng.choice(
                self.idx[k].ravel(), count, p=prob / prob.sum()
            )
        x, y, z = self.basis
        p = self.support.center + self.pitch_mm * (
            (points % self.n - self.n // 2)[:, None] * x
            + (points // self.n - self.n // 2)[:, None] * y
        )
        u, v = self.freq[fx], self.freq[fy]
        d = unit(
            u[:, None] * x + v[:, None] * y + np.sqrt(1 - u * u - v * v)[:, None] * z
        )
        return p, d, packet.unpolarized(d, rng)

    def diagnostics(self):
        a = self.angles.sum(axis=0)
        if self.power_w == 0:
            return dict(mean_uv=None, rms_sine=None)
        u, v = np.meshgrid(self.freq, self.freq)
        return dict(
            mean_uv=[float((a * f).sum() / self.power_w) for f in (u, v)],
            rms_sine=float(np.sqrt((a * (u * u + v * v)).sum() / self.power_w)),
            angular_pitch_sine=float(self.freq[1] if self.side > 2 else -self.freq[1]),
        )


def prepare(job):
    entrance = Entrance(job)
    if job.rays.beams or any(getattr(x, "emission_w_m3", 0) for x in job.rays.elements):
        raise ValueError("The coupled wave port must be the sole ray source")
    scene3d.prepare(job.rays, entrance)


def solve(job):
    wave = job.wave.solve()
    port = wave["detectors"].pop(job.port)
    entrance = Entrance(
        job, np.array(port["field_real"]) + 1j * np.array(port["field_imag"])
    )
    if entrance.power_w:
        rays = scene3d.trace(job.rays, entrance)
    else:
        # Destructive interference can extinguish a port exactly.
        rays = scene3d.dark(job.rays)
    totals = rays["power_w"].copy()
    totals["other_wave_ports"] = sum(a["power_w"] for a in wave["detectors"].values())
    totals["pupil_rejected"] = wave["pupil_rejected_w"]
    totals["wave_blocked"] = sum(wave["blocked_w"].values())
    return dict(
        launched_w=wave["launched_w"],
        ray_pupil=wave["ray_pupil"],
        handoff_w=entrance.power_w,
        angular=entrance.diagnostics(),
        power_w=totals,
        ledger_residual_w=wave["launched_w"] - sum(totals.values()),
        detectors=rays["detectors"],
        routes=rays["routes"],
        sources=rays["sources"],
    )
