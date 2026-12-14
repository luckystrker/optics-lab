"""Axial ray fans and their optical paths in air. Lengths are in mm."""

from dataclasses import dataclass

import numpy as np

from . import packet, response
from .asphere import LensShape
from .geometry3d import EPS, dot, frame
from .scene import unit


class _Direct:
    """Choose transmission conditionally. Fresnel weights are carried separately."""

    @staticmethod
    def random(count):
        return np.full(count, np.nextafter(1.0, 0.0))


@dataclass(frozen=True)
class Fan:
    """Ray intercept at the final vertex plane and eikonal at its axial origin."""

    height: np.ndarray
    x: np.ndarray
    slope: np.ndarray
    transmission: np.ndarray
    opd: np.ndarray

    @property
    def sine(self):
        return -self.slope / np.hypot(self.slope, 1)


def groups(lenses):
    """Express coaxial groups relative to the first vertex, in propagation order."""
    first = lenses[0]
    axis = frame(first.normal, first.x_axis)
    origin = np.array(first.center_mm) + first.faces[0].z_mm * axis[2]
    shapes = []
    end = -np.inf
    if len({g.name for g in lenses}) != len(lenses):
        raise ValueError("Lens group names must be distinct")
    for g in lenses:
        position = axis @ (g.center_mm - origin)
        if (
            np.linalg.norm(position[:2]) > EPS
            or np.linalg.norm(frame(g.normal, g.x_axis)[2] - axis[2]) > 1e-10
        ):
            raise ValueError("Expected coaxial groups with the same forward axis")
        if any(f.layers or f.rough_alpha is not None for f in g.faces):
            raise ValueError("Axial imaging requires smooth, uncoated lenses")
        shape = LensShape(
            g.model_copy(
                update=dict(
                    center_mm=[0.0, 0.0, position[2]],
                    normal=[0.0, 0.0, 1.0],
                    x_axis=None,
                )
            )
        )
        if position[2] + shape.bounds[0][0] <= end + 4 * EPS:
            raise ValueError("Separate lens groups with a clear axial gap")
        end = position[2] + shape.bounds[-1][1]
        shapes.append(shape)
    return shapes


def trace(lenses, height, object_mm=np.inf, wavelength_nm=550.0, *, regular=False):
    """Launch at heights specified on the first *vertex plane*, before refraction."""
    shapes = groups(lenses)
    front = shapes[0].center[2] + shapes[0].bounds[0][0]
    if -object_mm >= front - 4 * EPS:
        raise ValueError("The object must be in air ahead of the entire first face")
    start = max(front - 1, -object_mm)
    h = np.asarray(height, float)
    d = unit(np.column_stack([h / object_mm, np.zeros_like(h), np.ones_like(h)]))
    p = np.column_stack(
        [h * (1 + start / object_mm), np.zeros_like(h), np.full_like(h, start)]
    )
    # Stable excess distance from the finite point to the launch plane.
    path = np.zeros_like(h)
    if np.isfinite(object_mm):
        path = (1 + start / object_mm) * h * (h / (np.hypot(object_mm, h) + object_mm))
    e = np.tile([0.0 + 0j, 1, 0], (len(h), 1))
    w = np.ones((len(h), 2))
    n = 1.0
    last = start
    for g, shape in zip(lenses, shapes, strict=True):
        for j, index in enumerate([*g.indices, 1.0]):
            distance = shape.distance(p, d, j > 0)
            if not np.all(np.isfinite(distance)):
                raise ArithmeticError(f"Missing intersection at {g.name} face {j + 1}")
            p += d * distance[:, None]
            vertex = shape.center[2] + g.faces[j].z_mm
            path += n * (distance - (vertex - last))
            last = vertex
            f, norm, rim, err = shape.surface(p)
            ci = dot(d, norm)
            if np.any((f != j) | rim | (err > EPS) | (ci < 2e-8)):
                raise ArithmeticError(f"Invalid path at {g.name} face {j + 1}")
            if regular and np.any(np.diff(p[:, 0]) <= 0):
                raise ArithmeticError("Caustic inside the lens train")
            # Keep two meridional polarization products separate until the exit.
            _, t, _ = packet._coefficients(
                ci,
                np.linalg.norm(np.cross(d, norm), axis=1),
                n,
                index,
                (),
                wavelength_nm,
            )
            w *= abs(t) ** 2
            d, e, _, passed = packet.boundary(
                d, e, -norm, n, index, (), wavelength_nm, _Direct()
            )
            if not passed.all() or np.any(d[:, 2] <= 0):
                raise ArithmeticError(f"Direct branch lost at {g.name} face {j + 1}")
            n = index
    slope = d[:, 0] / d[:, 2]
    # Continue the tangent wave of each ray to a common axial point. The
    # distance along a ray to its own axis crossing is a different observable.
    opd = path - p[:, 0] * d[:, 0] + (last - p[:, 2]) * d[:, 2]
    return Fan(h, p[:, 0] + (last - p[:, 2]) * slope, slope, w.mean(axis=1), opd)


@dataclass(frozen=True)
class Projection:
    """The angular coordinates of a pupil seen from one image plane."""

    q2: np.ndarray
    amplitude: np.ndarray
    waves: np.ndarray
    wavelength_mm: float
    samples: int
    stats: dict

    @property
    def cutoff(self):
        return float(2 * np.sqrt(self.q2[-1]) / self.wavelength_mm)

    def spread(self):
        return response.spread(
            self.q2, self.amplitude, self.waves, self.wavelength_mm, self.samples
        )


@dataclass(frozen=True)
class Pupil:
    """Direct angular pupil, including power quadrature and intercepted bundle."""

    q2: np.ndarray
    amplitude: np.ndarray
    power: np.ndarray
    x: np.ndarray
    opd: np.ndarray
    direct: float
    collected: float
    rear_limit_mm: float

    @property
    def slope(self):
        return -np.sqrt(self.q2 / (1 - self.q2))

    @property
    def sag(self):
        return -self.q2 / (1 + np.sqrt(1 - self.q2))

    def focus(self, mode):
        """Numerator and denominator of the least-squares focus distance."""
        x, y = self.x, self.slope
        if mode == "minimum_opd":
            x = self.opd - self.power @ self.opd
            y = self.sag - self.power @ self.sag
        return float(-self.power @ (x * y)), float(self.power @ (y * y))

    def _exit(self, b, exit_plane, wavelength_mm):
        """Reference the exit wave to a sphere centred on the detector.

        rho is an intercept on the chosen plane in air. v is the direction
        cosine from that intercept to the detector centre. For a finite
        pupil this angle changes when the detector moves.
        """
        if exit_plane < self.rear_limit_mm or b <= exit_plane:
            raise ValueError("Put the exit plane beyond the lens and before the image")
        z = b - exit_plane
        rho = self.x + exit_plane * self.slope
        if np.any(np.diff(rho) <= 0):
            raise ValueError("Exit pupil reaches a caustic")
        if rho[-1] < wavelength_mm or z < wavelength_mm:
            raise ValueError(
                "Subwavelength exit pupil or near-field propagation is unsupported"
            )
        q = np.sqrt(self.q2)
        distance = np.hypot(z, rho)
        v = rho / distance
        if np.any(np.diff(v) <= 0) or v[-1] >= 1:
            raise ValueError("Singular projected pupil")
        # Undo the tangent-plane projection at the axial origin, then
        # add the excess spherical path to the detector centre.
        opd = self.opd + exit_plane * self.sag - q * rho + rho**2 / (distance + z)
        # dW/dv = (v - q) drho/dv. Convert the incident annulus power
        # density with the same coordinate change as the phase.
        derivative = (v - q) * distance**3 / z**2
        jac = np.gradient(self.q2, rho**2, edge_order=2) * distance**4 / z**2
        if np.any(jac <= 0):
            raise ValueError("Singular projected power Jacobian")
        return v * v, self.amplitude * np.sqrt(jac), opd, derivative

    def project(self, b, wavelength_mm, samples, exit_plane=None):
        """Axial scalar pupil and geometric statistics at one detector distance."""
        if b <= self.rear_limit_mm:
            raise ValueError("The image must be beyond the last lens surface")
        error = self.x + b * self.slope
        if np.isfinite(self.rear_limit_mm):
            if exit_plane is None:
                exit_plane = self.rear_limit_mm
            q2, amplitude, opd, derivative = self._exit(b, exit_plane, wavelength_mm)
        else:
            # An ideal angular reference has no finite lens surface.
            q2, amplitude = self.q2, self.amplitude
            opd, derivative = self.opd + b * self.sag, error
        waves = (opd - opd[0]) / wavelength_mm
        cycles = float(np.max(abs(derivative)) * 2 * np.sqrt(q2[-1]) / wavelength_mm)
        if cycles >= samples * 0.4:
            raise ValueError(
                "Undersampled pupil phase. Increase samples or reduce defocus."
            )
        stats = dict(
            phase_step_cycles=cycles / samples,
            rms_radius_um=float(np.sqrt(self.power @ (error**2)) * 1000),
            rms_waves=float(np.sqrt(self.power @ ((waves - self.power @ waves) ** 2))),
            pv_waves=float(np.ptp(waves)),
        )
        return Projection(q2, amplitude, waves, wavelength_mm, samples, stats)


def _weights(coordinate, density):
    """Trapezoid rule in the supplied area coordinate."""
    step = np.diff(coordinate) * 0.5
    return (np.r_[step, 0.0] + np.r_[0.0, step]) * density


def circular(na, collection_na, samples):
    edge = min(na, collection_na)
    q2 = np.linspace(0.0, edge * edge, samples + 1)
    return Pupil(
        q2,
        np.ones_like(q2),
        _weights(q2, 1.0 / q2[-1]),
        np.zeros_like(q2),
        np.zeros_like(q2),
        1.0,
        (edge / na) ** 2,
        -np.inf,
    )


def pupil(lenses, radius_mm, object_mm, wavelength_nm, collection_na, samples):
    """Map incident annuli to an image-space disk with a flux Jacobian."""
    h = np.linspace(0.0, radius_mm, samples + 1)
    fan = trace(lenses, h, object_mm, wavelength_nm, regular=True)
    sine = fan.sine
    if np.any(np.diff(sine) <= 0) or sine[-1] >= 1:
        raise ValueError("A converging, monotone angular pupil is required")
    q2 = sine**2
    illumination = (1 + (h / object_mm) ** 2) ** -2
    flux = fan.transmission * illumination
    # Exact cumulative incident power for the cos^4 irradiance law.
    area = h * h / (1 + (h / object_mm) ** 2)
    incident = area[-1]
    direct = float(np.trapezoid(fan.transmission, area) / incident)
    # Use the same convention as a power-normalized scalar Fourier pupil.
    jac = np.gradient(h * h, q2, edge_order=2)
    if np.any(jac <= 0):
        raise ValueError("Singular angular pupil Jacobian")
    amp = np.sqrt(jac * flux)
    x, opd, transmission = fan.x, fan.opd, fan.transmission
    if collection_na < sine[-1]:
        k = np.searchsorted(sine, collection_na)
        if k < 32:
            raise ValueError("Collection aperture unresolved. Increase samples.")
        edge = collection_na**2

        # Retain the exact acceptance boundary instead of rounding to a ray.
        def clipped(v):
            return np.r_[v[:k], np.interp(edge, q2, v)]

        # Interpolate residuals about the neighbouring ray's axial focus.
        # This preserves an exact reference sphere at any collection angle.
        z = -x[k - 1] / fan.slope[k - 1]
        sag = -q2 / (1 + np.sqrt(1 - q2))
        c = np.sqrt(1 - edge)
        x_edge = np.interp(edge, q2, x + z * fan.slope) + z * collection_na / c
        phase_edge = np.interp(edge, q2, opd + z * sag) + z * edge / (1 + c)
        area, amp, transmission = map(clipped, (area, amp, transmission))
        x = np.r_[x[:k], x_edge]
        opd = np.r_[opd[:k], phase_edge]
        q2 = np.r_[q2[:k], edge]
    power = _weights(area, transmission)
    collected = float(power.sum() / incident)
    if not collected > 0:
        raise ValueError("No direct light reaches the pupil")
    rear = LensShape(lenses[-1])
    limit = rear.bounds[-1][1] - rear.faces[-1].z_mm
    return Pupil(q2, amp, power / power.sum(), x, opd, direct, collected, limit)
