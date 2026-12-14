import copy
import json
from pathlib import Path

import numpy as np
import pytest

from opticslab import mechanics, spectral
from opticslab.jobs import ADAPTER, simulate


def load(name="thermomechanical"):
    return json.loads(Path(f"examples/{name}.json").read_text())


def test_unloaded_recovery_and_pose():
    q = load()
    reference = copy.deepcopy(q)
    out = simulate(q)
    stage = out["deformation"]["mounts"]["stage"]
    np.testing.assert_allclose(stage["tip_mm"], 40**3 / (3 * 70000 * 8))
    np.testing.assert_allclose(stage["slope_rad"], 40**2 / (2 * 70000 * 8))
    plate, screen = out["scene"]["elements"]
    assert plate["size_mm"][2] == pytest.approx(1.00002)
    assert plate["n"] == pytest.approx(1.46036)
    assert screen["center_mm"][0] == pytest.approx(
        -50 + 50.04 * np.cos(stage["slope_rad"]) + stage["tip_mm"]
    )
    assert q == reference
    cold = simulate(q | dict(state=dict(temperature_c=20)))
    assert cold["scene"] == ADAPTER.validate_python(q["assembly"]["scene"]).model_dump()
    assert cold["optical"] == simulate(q["assembly"]["scene"])


def test_transformed_detector_and_source_preserve_local_frame():
    q = load()
    a = q["assembly"]
    mount = a["mounts"][0]
    mount.update(axis=[0.3, 1, 0.4], members=["probe", "plate", "screen"])
    out = simulate(q | dict(state=dict(temperature_c=20)))
    q["state"] = dict(
        temperature_c=20, poses=dict(stage=dict(angle_deg=54, shift_mm=[1, 2, -3]))
    )
    moved = simulate(q)
    r = np.asarray(moved["deformation"]["mounts"]["stage"]["rotation"])
    np.testing.assert_allclose(r.T @ r, np.eye(3), atol=1e-14)
    np.testing.assert_allclose(
        moved["optical"]["detectors"]["screen"]["irradiance_w_m2"],
        out["optical"]["detectors"]["screen"]["irradiance_w_m2"],
    )


def test_asphere_similarity():
    q = load()
    a = q["assembly"]
    a.update(
        scene=load("assemblies/doublet"),
        mounts=[],
        materials=[dict(component="doublet", cte_ppm_k=100, dn_per_k=[1e-5, -2e-5])],
    )
    q["state"] = dict(temperature_c=60)
    model = ADAPTER.validate_python(q)
    scene, _ = mechanics.deform(model.assembly, model.state)
    obj = scene.elements[0]
    s = 1.004
    assert obj.radius_mm == pytest.approx(4 * s)
    assert obj.faces[0].a4_per_mm3 == pytest.approx(-0.00002 / s**3)
    assert obj.faces[0].curvature_per_mm == pytest.approx(0.06 / s)
    assert obj.faces[0].z_mm == pytest.approx(-2 * s)
    assert obj.indices == pytest.approx([1.5004, 1.6492])


@pytest.mark.parametrize("kind", ["silica", "values", "offset"])
def test_spectral_index_perturbed_once(kind):
    q = load()
    a = q["assembly"]
    scene = load("spectral_scene")
    series = scene["dispersion"][0]
    if kind != "silica":
        series.update(kind=kind, values=[1.525] * 5 if kind == "values" else [0.01] * 5)
    a.update(scene=scene, mounts=[])
    q["state"] = dict(temperature_c=60)
    model = ADAPTER.validate_python(q)
    changed, _ = mechanics.deform(model.assembly, model.state)
    for before, after in zip(
        spectral.bands(model.assembly.scene), spectral.bands(changed), strict=True
    ):
        assert after.elements[0].n - before.elements[0].n == pytest.approx(0.00036)


@pytest.mark.parametrize(
    "name", ["wave_scene", "studies/exit_pupil", "hybrid", "studies/production"]
)
def test_wrapped_inputs(name):
    q = load(name)
    if name == "studies/production":
        q = q["scene"]
    out = simulate(
        dict(
            operation="thermomechanical",
            assembly=dict(scene=q),
            state=dict(temperature_c=20),
        )
    )
    assert abs(out["optical"]["ledger_residual_w"]) < 1e-12


@pytest.mark.parametrize(
    "case",
    [
        "duplicate",
        "missing",
        "force",
        "axis",
        "force_limit",
        "temperature",
        "negative_size",
        "n",
        "name",
        "material",
        "overlap",
    ],
)
def test_invalid_assembly(case):
    q = load()
    a = q["assembly"]
    mount = a["mounts"][0]
    mat = a["materials"][0]
    pose = q["state"]["poses"]["stage"]
    if case == "duplicate":
        mount["members"] *= 2
    if case == "missing":
        mount["members"] = ["null"]
    if case == "force":
        del mount["cantilever"]
    if case == "axis":
        mount["cantilever"]["load_direction"] = [1, 0, 1]
    if case == "force_limit":
        pose["force_n"] = 100
    if case == "temperature":
        q["state"]["temperature_c"] = -274
    if case == "negative_size":
        mat["cte_ppm_k"] = -1e6
    if case == "n":
        mat["dn_per_k"] = [0, 1]
    if case == "name":
        mount["name"] = "stage2"
    if case == "material":
        mat["component"] = "probe"
    if case == "overlap":
        pose.update(force_n=0, shift_mm=[0, 0, -45])
    with pytest.raises(ValueError):
        simulate(q)
