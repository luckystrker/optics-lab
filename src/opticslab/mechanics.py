"""Uniform thermal drift, small-load cantilevers and rigid optical groups."""

import numpy as np

from . import spectral
from .geometry3d import frame
from .scene import unit


def components(request):
    """Yield inner optical paths, including a lens supplying a ray pupil."""
    if request.get("operation") == "hybrid":
        for key in ("wave", "rays"):
            for path, item in components(request[key]):
                yield [key, *path], item
        return
    if "source" in request:
        yield ["source"], request["source"]
        if "lens" in request["source"]:
            yield ["source", "lens"], request["source"]["lens"]
    for field in ("elements", "beams"):
        for i, obj in enumerate(request.get(field, [])):
            yield [field, i], obj


def find(request, name):
    hits = [(p, x) for p, x in components(request) if x["name"] == name]
    if len(hits) != 1:
        raise ValueError(f"Unknown or ambiguous component {name}")
    return hits[0]


def scale(cte, delta):
    s = 1 + cte * 1e-6 * delta
    if not 0 < s < np.inf:
        raise ValueError("Nonpositive or nonfinite thermal scale")
    return s


def expand(obj, s):
    if obj.get("kind") not in {
        "sphere",
        "block",
        "lens",
        "stop",
        "detector",
        "mirror",
        "splitter",
        "retarder",
        "polarizer",
        "rough",
    }:
        raise ValueError("Expected a physical component for thermal expansion")
    for key in ("radius_mm", "opening_radius_mm"):
        if key in obj:
            obj[key] *= s
    if "size_mm" in obj:
        obj["size_mm"] = [d * s for d in obj["size_mm"]]
    for f in obj.get("faces", []):
        f["z_mm"] *= s
        f["curvature_per_mm"] /= s
        for order in (4, 6, 8):
            f[f"a{order}_per_mm{order - 1}"] /= s ** (order - 1)


def indices(obj):
    return obj.get("indices", [obj["n"]] if "n" in obj else [])


def drift(data, path, obj, law, delta):
    s = scale(law.cte_ppm_k, delta)
    expand(obj, s)
    n = indices(obj)
    changes = []
    if law.dn_per_k or law.d2n_per_k2:
        if len(law.dn_per_k) != len(n) or (
            law.d2n_per_k2 and len(law.d2n_per_k2) != len(n)
        ):
            raise ValueError("One thermo-optic coefficient per index required")
        for i, dn in enumerate(law.dn_per_k):
            change = dn * delta
            if law.d2n_per_k2:
                change += 0.5 * law.d2n_per_k2[i] * delta**2
            changes.append(change)
            if "indices" in obj:
                obj["indices"][i] += change
                key = [*path, "indices", i]
            else:
                obj["n"] += change
                key = [*path, "n"]
            # Absolute dispersion tables replace the base n. Shift them too.
            for j, series in enumerate(data.get("dispersion", [])):
                if change and key == series["path"] and series["kind"] != "offset":
                    values = spectral.parameter(
                        series["kind"], series.get("values"), data["wavelength_nm"]
                    )
                    data["dispersion"][j] = dict(
                        kind="values", path=key, values=(values + change).tolist()
                    )
    return dict(scale=s, delta_n=changes)


def rotation(axis, theta):
    u = unit(axis)
    x, y, z = u
    skew = np.array([[0, -z, y], [z, 0, -x], [-y, x, 0]])
    return np.eye(3) + np.sin(theta) * skew + (1 - np.cos(theta)) * (skew @ skew)


def cantilever(beam, force):
    if beam is None:
        if force:
            raise ValueError("Force requires a cantilever")
        return 0.0, 0.0, np.zeros(3), np.eye(3)
    axis = unit(beam.axis)
    direction = unit(beam.load_direction)
    if abs(axis @ direction) > 1e-10:
        raise ValueError("Cantilever load must be transverse")
    rigidity = 1000 * beam.young_gpa * beam.inertia_mm4
    slope = force * beam.length_mm**2 / (2 * rigidity)
    if abs(slope) > 0.07:
        raise ValueError("Small-slope model limited to 0.07 rad")
    displacement = 2 * beam.length_mm * slope / 3
    return (
        displacement,
        slope,
        displacement * direction,
        rotation(np.cross(axis, direction), slope),
    )


def deform(assembly, state):
    """Rebuild from the unloaded reference for every sample. Never accumulate drift."""
    data = assembly.scene.model_dump()
    base = data["scene"] if data["operation"] == "spectral_scene" else data
    delta = state.temperature_c - assembly.reference_c
    materials = {}
    for law in assembly.materials:
        if law.component in materials:
            raise ValueError("Duplicate material law")
        path, obj = find(base, law.component)
        materials[law.component] = drift(data, path, obj, law, delta)
    mounts = {}
    used = set()
    for mount in assembly.mounts:
        if mount.name in mounts:
            raise ValueError("Duplicate mount")
        pose = state.poses.get(mount.name)
        force = pose.force_n if pose else 0
        tip, slope, bend, tilt = cantilever(mount.cantilever, force)
        turn = rotation(mount.axis, np.deg2rad(pose.angle_deg if pose else 0))
        pivot = np.array(mount.pivot_mm)
        shift = (np.array(pose.shift_mm) if pose else np.zeros(3)) + turn @ bend
        rot = turn @ tilt
        s = scale(mount.cte_ppm_k, delta)
        for name in mount.members:
            if name in used:
                raise ValueError("Each component can belong to one mount")
            used.add(name)
            _, obj = find(base, name)
            if s != 1 or np.any(shift) or not np.array_equal(rot, np.eye(3)):
                obj["center_mm"] = (
                    pivot + shift + s * (rot @ (obj["center_mm"] - pivot))
                ).tolist()
            if "normal" in obj and not np.array_equal(rot, np.eye(3)):
                x, _, z = frame(obj["normal"], obj["x_axis"])
                obj["normal"] = (rot @ z).tolist()
                obj["x_axis"] = (rot @ x).tolist()
        mounts[mount.name] = dict(
            scale=s,
            tip_mm=tip,
            slope_rad=slope,
            shift_mm=shift.tolist(),
            rotation=rot.tolist(),
        )
    if set(state.poses) - mounts.keys():
        raise ValueError("Unknown mount in state")
    return type(assembly.scene).model_validate(data), dict(
        delta_k=delta, materials=materials, mounts=mounts
    )
