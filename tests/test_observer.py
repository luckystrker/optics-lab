"""Independent geometry controls and Python vs browser ray comparisons."""

import json
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

from opticslab import observer, transport
from opticslab.jobs import Observer, simulate
from opticslab.viewer import HERE, quadrature

ROOT = Path(__file__).resolve().parents[1]
EXAMPLE = ROOT / "examples/observer.json"


def job(**pose):
    data = json.loads(EXAMPLE.read_text())
    data["pose"].update(azimuth_deg=0, elevation_deg=0, samples=1)
    data["pose"].update(pose)
    return data


def center(config):
    return simulate(config)["probes"][0]


def test_shell_chords_and_aperture():
    case = job()
    rgb = np.array([0.14, 0.56, 0.84])
    np.testing.assert_allclose(center(case)["signal"], rgb)
    # Choose a slope giving impact parameter 21 mm, hence chord 56 mm.
    u = 580 / 146 * 21 / np.sqrt(580**2 - 21**2)
    case["probes_uv"] = [[u, 0]]
    np.testing.assert_allclose(center(case)["signal"], rgb * 0.8)
    np.testing.assert_allclose(center(job(emitter=1))["signal"], rgb)
    assert center(job(model="window"))["direct"] == 0
    assert center(job(model="window", elevation_deg=90))["direct"] == 1
    assert (
        center(job(model="window", elevation_deg=90, window_fraction=0))["direct"] == 0
    )
    # From below the base, only the real substrate can be seen on axis.
    ray = center(job(elevation_deg=-90))
    assert ray["visible"] == 0
    assert ray["chief"]["physical"] == "base"
    assert ray["reference"] == ray["candidate"]
    assert ray["signal"] == [0] * 3
    assert ray["chief"]["physical_mm"] == pytest.approx(520)


def test_transparent_background_and_blockers():
    blocked = center(job(blocker="front", samples=16))
    assert blocked["chief"]["physical"] == "stop A"
    assert blocked["visible"] == blocked["direct"] == 0
    assert blocked["signal"] == [0] * 3
    assert blocked["reference"] == blocked["candidate"]
    visible = center(job(blocker="back", samples=16))
    assert visible["visible"] == pytest.approx(1)
    assert np.all(np.array(visible["candidate"]) > visible["reference"])
    clear = center(job(blocker="front", slide_mm=50, model="ideal", backdrop=0.11))
    np.testing.assert_allclose(
        np.subtract(clear["candidate"], clear["reference"]), 0.11
    )
    assert center(job(model="off", backdrop=0.11))["candidate"] == [0.11] * 3
    # A stop behind the reference yet in front of the window cuts the feed.
    data = job(model="window", elevation_deg=90)
    data["objects"].append(
        {
            "name": "foil",
            "low_mm": [-4, -4, 2],
            "high_mm": [4, 4, 4],
            "color": [0.2, 0.2, 0.2],
        }
    )
    row = center(data)
    assert row["visible"] == 1 and row["direct"] == 0


def test_partial_chords_and_flattening():
    data = job(emitter=2)
    # The positive octant is cell 7. A ray on x=z'=0 is in its low faces.
    expected = np.array([0.002, 0.01, 0.02])
    np.testing.assert_allclose(center(data)["signal"], 40 * expected)
    data["objects"].append(
        {
            "name": "stop",
            "low_mm": [-1, 12, 43],
            "high_mm": [1, 13, 45],
            "color": [0, 0, 0],
        }
    )
    np.testing.assert_allclose(center(data)["signal"], 12 * expected)
    data["pose"]["emitter"] = 0
    np.testing.assert_allclose(
        center(data)["signal"], 47 * np.array([0.002, 0.008, 0.012])
    )
    data["pose"]["emitter"] = 2
    data["probes_uv"] = [[0.4, 0.4]]
    assert center(data)["signal"] == [0] * 3


def test_uniform_grid_diagonal_and_pupil():
    data = job(emitter=2)
    src = data["specimens"][0]["emitters"][2]
    src.update(indices=list(range(8)), rgb_per_mm=[[0.01, 0.03, 0]] * 8)
    config = Observer.model_validate(data)
    rays = np.array([[1.0, 1.0, 1.0]]) / np.sqrt(3)
    rgb = observer.grid(
        config,
        config.specimens[0].emitters[2],
        np.array([-100.0, -100.0, -56.0]),
        rays,
        np.array([np.inf]),
    )
    np.testing.assert_allclose(rgb, [np.array([0.8, 2.4, 0]) * np.sqrt(3)])
    for n in (1, 4, 16, 64):
        xy, w = observer.pupil_samples(n)
        assert len(w) == n and w.sum() == pytest.approx(1)
        np.testing.assert_allclose(w @ xy, 0, atol=1e-14)
        if n > 1:
            assert w @ (xy**2).sum(axis=1) == pytest.approx(1 / 8)


def test_identity_with_geometric_eye_and_direct_window():
    data = job(model="window", elevation_deg=75, eye_offset_mm=41, azimuth_deg=27)
    config = Observer.model_validate(data)
    origin, axes, slopes, _ = observer.camera(config)
    result = config.solve()
    for slope, row in zip(slopes, result["probes"], strict=True):
        if row["visible"]:
            depth = row["chief"]["reference_mm"]
            point = origin + depth * slope / np.linalg.norm(slope)
            assert (
                row["direct"]
                == transport.aperture(origin, point[None, :], config.window_mm)[0]
            )
    assert np.dot(axes[0], axes[1]) == pytest.approx(0, abs=1e-14)
    assert axes[0, 2] == 0
    a = center(job(focus_dpt=0, pupil_mm=8, samples=64))
    b = center(job(focus_dpt=6, pupil_mm=8, samples=64))
    assert a["signal"][0] > b["signal"][0]
    assert center(job(focus_dpt=0, pupil_mm=0, samples=16)) == center(job(samples=1))


@pytest.mark.parametrize(
    "patch",
    [
        {"emitter": 3},
        {"specimen": 1},
        {"model": "random"},
        {"samples": 8},
        {"pupil_mm": -1},
        {"distance_mm": 50},
        {"eye_offset_mm": np.inf},
        {"elevation_deg": 90.1},
        {"window_fraction": 1.02},
        {"support": True},
        {"unknown": 1},
        {"rotation_deg": 600},
    ],
)
def test_bad_pose(patch):
    with pytest.raises(ValueError):
        simulate(job(**patch))


def test_bad_fields():
    for patch in (
        dict(indices=[7, 7]),
        dict(indices=[7, 8]),
        dict(rgb_per_mm=[[0, 0, 1]]),
        dict(rgb_per_mm=[[-0.1, 0, 1]] * 2),
    ):
        data = job()
        data["specimens"][0]["emitters"][2].update(patch)
        with pytest.raises(ValueError):
            simulate(data)
    for radii in ([35, 32], [32, 32], [32, 42]):
        data = job()
        data["specimens"][0]["emitters"][1]["radii_mm"] = radii
        with pytest.raises(ValueError):
            simulate(data)


def test_export_cli(tmp_path):
    data = job()
    data["title"] = "</script><img src=x onerror=alert(1)> {{kernel.js}}"
    req = tmp_path / "case.json"
    req.write_text(json.dumps(data))
    out = tmp_path / "page"
    command = [
        sys.executable,
        "-m",
        "opticslab.cli",
        "view",
        str(req),
        "--lang",
        "ru",
        "--out",
        str(out),
    ]
    actual = subprocess.check_output(command, text=True)
    assert json.loads(actual)["result"] == simulate(data)
    page = (out / "index.html").read_text(encoding="utf-8")
    assert '<html lang="ru">' in page and data["title"] not in page
    assert r"\u003c/script>" in page and "connect-src 'none'" in page
    assert "{{ui.js}}" not in page and "{{worker.js}}" not in page
    assert subprocess.run(command, capture_output=True).returncode == 2
    command[4] = str(ROOT / "examples/mirror.json")
    assert (
        "observer request"
        in subprocess.run(command, capture_output=True, text=True).stderr
    )


def compare(actual, expected, path=""):
    if isinstance(expected, dict):
        assert actual.keys() == expected.keys()
        for key in expected:
            compare(actual[key], expected[key], path + "/" + str(key))
    elif isinstance(expected, list):
        for i, (a, b) in enumerate(zip(actual, expected, strict=True)):
            compare(a, b, f"{path}/{i}")
    elif isinstance(expected, float):
        assert actual == pytest.approx(expected, abs=1e-9, rel=1e-10), path
    else:
        assert actual == expected, path


@pytest.mark.skipif(
    not shutil.which("node"), reason="requires Node for the browser kernel"
)
def test_viewer_matches_numpy():
    rng = np.random.default_rng(42)
    cases = []
    for i in range(40):
        data = job(
            azimuth_deg=float(rng.uniform(-180, 180)),
            elevation_deg=[90, -90, 0, float(rng.uniform(-80, 80))][i % 4],
            samples=[1, 4, 16, 4, 64][i % 5],
            pupil_mm=6,
            eye_offset_mm=float(rng.uniform(-115, 115)),
            focus_dpt=None if i % 2 else 4.5,
            rotation_deg=float(rng.uniform(-180, 180)),
            blocker=["front", "back", "off", "off"][i % 4],
            slide_mm=3.5,
            backdrop=0.27,
            stripes=i % 2 == 1,
            model=["volume", "window", "volume", "ideal", "off"][i % 5],
            emitter=i % 3,
        )
        data["specimens"][0]["reference"][0]["pattern"] = {
            "sine_rad_mm": [1, 2, 3],
            "cosine_rad_mm": [-1, 0.2, 0.1],
            "contrast": 0.12,
        }
        if i >= 24:
            data["pose"].update(
                scale=0.25 + 0.75 * (i % 3) / 2,
                model=["volume", "lenslet", "panel", "lenslet"][i % 4],
                elevation_deg=[45, 84, 76, 87][i % 4],
                block_index=i % 4,
            )
            data["specimens"][0]["lighting"] = "directional"
            data["specimens"][0]["reference"][0]["gloss"] = 0.22
        data["objects"][0]["gloss"] = 0.33
        data["probes_uv"] = rng.uniform(-0.45, 0.45, (32, 2)).tolist() + [[0, 0]]
        cases.append(Observer.model_validate(data))
    code = """const O=require(process.argv[1]),fs=require("fs");
    const {jobs,q}=JSON.parse(fs.readFileSync(0,'utf-8'));
    for(const j of jobs){
      const scene=O.prepare(j,j.pose,q);
      if(j.pose.model!=="volume")continue;
      for(const uv of j.probes_uv) {
        const path=O.path(scene,...uv);
        for(let k=0;k<3;k++){
          const sum=path.segments.reduce((s,p)=>s+(p.far-p.near)*p.rgb[k],0);
          if(Math.abs(sum-path.rgb[k])>1e-10) throw Error("Emission profile mismatch");
        }
      }
    }
    console.log(JSON.stringify(jobs.map(j=>O.solve(j,j.pose,q))))"""
    args = {"jobs": [c.model_dump() for c in cases], "q": quadrature()}
    output = subprocess.check_output(
        ["node", "-e", code, str(HERE / "kernel.js")], input=json.dumps(args), text=True
    )
    for i, (actual, case) in enumerate(zip(json.loads(output), cases, strict=True)):
        compare(actual, case.solve(), str(i))


def test_fixed_panel_value_and_quantization():
    # 0.5 mm lens, f = 1 mm. Pixel one place to the left gives slope +0.1.
    # A thin target sits exactly on this representative ray at z = 21 mm.
    data = job(model="lenslet")
    data["specimens"][0]["reference"] = [
        dict(
            name="patch",
            low_mm=[2.30, 0.20, 20],
            high_mm=[2.40, 0.30, 21],
            color=[0.7, 0.3, 0.1],
        )
    ]
    data["panel"]["transmission"] = 0.5

    def view(slope, stop=np.inf):
        cfg = Observer.model_validate(data)
        origin = np.array([0.25 + 100 * slope, 0.25, 100.0])
        v = np.array([[-slope, 0.0, -1.0]])
        return observer.panel_signal(
            cfg, origin, v / np.linalg.norm(v), np.array([stop]), np.eye(3)
        )[0]

    np.testing.assert_allclose(view(0.1), [0.35, 0.15, 0.05])
    np.testing.assert_allclose(view(0.12), view(0.1))
    assert not view(0.1, 50).any()
    assert not view(0.18).any()
    assert not view(-0.1).any()
    data["pose"]["model"] = "panel"
    assert not view(0.1).any()


def test_panel_fov_and_uniform_scaling():
    cube = job(model="lenslet", elevation_deg=90)
    np.testing.assert_allclose(center(cube)["signal"], [0.14, 0.56, 0.84])
    assert not any(center(job(model="lenslet", elevation_deg=65))["signal"])
    assert any(center(job(model="panel", elevation_deg=65))["signal"])
    assert not any(center(job(model="panel", elevation_deg=-90))["signal"])
    for k in (0.15, 0.5, 1.0):
        data = job(scale=k)
        assert center(data)["chief"]["reference_mm"] == pytest.approx(580 - 35 * k)
        np.testing.assert_allclose(center(data)["signal"], [0.14, 0.56, 0.84])
        assert simulate(data)["eye_mm"][2] == pytest.approx(4 + 40 * k)


def test_invalid_panel_registration():
    for patch in (dict(blocks=[3]), dict(blocks=[8, 8]), dict(pixel_pitch_mm=0.2)):
        data = job()
        data["panel"].update(patch)
        with pytest.raises(ValueError):
            simulate(data)
    for patch in (dict(block_index=8), dict(scale=1.2), dict(f_number=0)):
        with pytest.raises(ValueError):
            simulate(job(**patch))
    data = job(model="lenslet")
    del data["panel"]
    with pytest.raises(ValueError):
        simulate(data)
