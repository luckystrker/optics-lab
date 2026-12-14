"""Address validated numerical inputs using explicit field names and list indices."""

import numpy as np


def locate(data, path):
    value = data
    try:
        for key in path:
            if not (
                (isinstance(value, dict) and isinstance(key, str))
                or (isinstance(value, list) and type(key) is int and key >= 0)
            ):
                raise ValueError(f"Invalid parameter path {path}")
            parent = value
            value = parent[key]
    except (KeyError, IndexError) as err:
        raise ValueError(f"Unknown parameter {path}") from err
    if type(value) is not float or not np.isfinite(value):
        raise ValueError(f"Expected a real scalar parameter at {path}")
    return parent, key


def screens(model):
    if model.operation == "spectral_scene":
        model = model.scene
    if model.operation == "hybrid":
        model = model.rays
    return {
        element.name: element
        for element in model.elements
        if element.kind == "detector"
    }


def ray_stage(model):
    if model.operation == "spectral_scene":
        model = model.scene
    return (
        model.rays
        if model.operation == "hybrid"
        else model
        if model.operation == "scene3d"
        else None
    )


def cost(model):
    if model.operation == "spectral_scene":
        return len(model.wavelength_nm) * cost(model.scene)
    ray = ray_stage(model)
    w = (
        model.wave
        if model.operation == "hybrid"
        else model
        if model.operation == "wave_scene"
        else None
    )
    work = 0
    if w:
        work += w.samples**2 * len(w.elements)
    if ray:
        sources = len(ray.beams) + sum(
            getattr(e, "emission_w_m3", 0) > 0 for e in ray.elements
        )
        work += max(1, sources) * ray.paths * len(ray.elements)
    return work
