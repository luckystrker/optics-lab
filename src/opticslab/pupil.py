"""Direct transmitted branch of a centered lens, reconstructed before any caustic."""

import numpy as np

from . import packet
from .asphere import LensShape
from .geometry3d import EPS, dot, frame
from .scene import unit


def trace(job):
    source = job.source
    lens = source.lens
    shape = LensShape(lens)
    if any(f.layers or f.rough_alpha is not None for f in lens.faces):
        raise ValueError("Ray pupil requires smooth, uncoated, lossless regions")
    if lens.name in [source.name, *(x.name for x in job.elements)]:
        raise ValueError("Ray pupil lens name must be distinct")
    z = frame(source.normal, source.x_axis)[2]
    dz = shape.basis @ (np.subtract(source.center_mm, lens.center_mm))
    if (
        np.linalg.norm(z - shape.basis[2]) > 1e-10
        or np.linalg.norm(dz[:2]) > EPS
        or dz[2] <= shape.bounds[-1][1] + EPS
        or source.radius_mm >= lens.radius_mm - EPS
    ):
        raise ValueError(
            "Expected an on-axis entrance disk and coaxial exit plane after the lens"
        )
    r = np.linspace(0, source.radius_mm, source.radial_samples)
    p = shape.center + r[:, None] * shape.basis[0] + (shape.bounds[0][0] - 1) * z
    d = np.tile(z, (len(r), 1))
    path = np.zeros_like(r)
    power = np.ones((len(r), 2))
    n = 1.0
    for i, n2 in enumerate([*lens.indices, 1.0]):
        distance = shape.distance(p, d, i > 0)
        if not np.isfinite(distance).all():
            raise ValueError("Ray pupil missed a face")
        p += distance[:, None] * d
        path += n * distance
        face, normal, rim, error = shape.surface(p)
        local = (p - shape.center) @ shape.basis.T
        ci = dot(d, normal)
        if np.any((face != i) | rim | (error > EPS) | (ci < 2e-8)) or np.any(
            np.diff(local[:, 0]) <= 0
        ):
            raise ValueError("Vignetted or folded ray pupil")
        tangent = d - ci[:, None] * normal
        si = np.linalg.norm(tangent, axis=1)
        if np.any(n * si >= n2):
            raise ValueError("Total internal reflection in ray pupil")
        _, t, ct = packet._coefficients(ci, si, n, n2, (), job.wavelength_nm)
        power *= abs(t) ** 2
        d = unit((n / n2) * tangent + ct[:, None] * normal)
        if np.any(d @ z <= 0):
            raise ValueError("Backward direction in ray pupil")
        n = n2
    distance = ((np.array(source.center_mm) - p) @ z) / (d @ z)
    path += distance
    rho = (p + distance[:, None] * d - source.center_mm) @ shape.basis[0]
    rho[0] = 0
    if np.any(np.diff(rho) <= 0):
        raise ValueError("Exit pupil reaches a caustic")
    marginal = np.max(np.linalg.norm(np.cross(d, z), axis=1))
    if marginal > job.wavelength_nm / (2000 * job.pitch_um):
        raise ValueError("Ray pupil phase undersampled. Reduce pitch.")
    if rho[-1] >= job.width_mm * 0.5 or rho[-1] < 2 * job.pitch_um * 0.001:
        raise ValueError("Resolve the full exit pupil on a larger or finer grid")
    # Keep both polarization transmissions through all faces before averaging.
    transmitted = power.mean(axis=1)
    direct = float(np.trapezoid(transmitted, r * r) / source.radius_mm**2)
    jacobian = np.gradient(r * r, rho * rho)
    amplitude = np.sqrt(jacobian * transmitted)
    u = (np.arange(job.samples) - job.samples // 2) * job.pitch_um / 1000
    grid = np.hypot(u[:, None], u[None, :])
    # Interpolate unwrapped optical path, never a modulo-2π phase.
    opd = path - path[0]
    phase = np.interp(grid, rho, opd) * 2 * np.pi * 1e6 / job.wavelength_nm
    field = np.interp(grid, rho, amplitude, right=0) * np.exp(1j * phase)
    return field, dict(
        direct_fraction=direct,
        exit_radius_mm=float(rho[-1]),
        edge_opd_mm=float(opd[-1]),
        max_sine=float(marginal),
    )
