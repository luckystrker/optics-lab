import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest
from pydantic import ValidationError

from opticslab.cli import encode
from opticslab.jobs import ADAPTER, OPERATIONS, simulate

ROOT = Path(__file__).resolve().parents[1]


def example(name):
    return json.loads((ROOT / "examples" / f"{name}.json").read_text())


def cli(*args, stdin=None, success=True):
    p = subprocess.run(
        [sys.executable, "-m", "opticslab.cli", *args],
        input=stdin,
        capture_output=True,
        text=True,
        check=False,
    )
    assert p.returncode == (0 if success else 2), (p.stdout, p.stderr)
    assert not (p.stderr if success else p.stdout)
    return json.loads(p.stdout if success else p.stderr)


def test_discovery():
    assert set(cli("list")) == set(OPERATIONS)
    schema = cli("schema")
    assert set(schema["discriminator"]["mapping"]) == set(OPERATIONS)
    assert cli("schema", "interface")["additionalProperties"] is False
    assert "error" in cli("schema", "other", success=False)


@pytest.mark.parametrize("name", OPERATIONS)
def test_example(name):
    request = example(name)
    assert request["operation"] == name
    # Compare canonical encodings, since 0 and 0.0 compare equal in Python
    # but would change the request hash on replay.
    canonical = encode(ADAPTER.validate_python(request).model_dump())
    assert (
        encode(ADAPTER.validate_python(json.loads(canonical)).model_dump()) == canonical
    )
    data = simulate(request)
    assert json.loads(json.dumps(data, allow_nan=False)) == data


def test_output_and_replay(tmp_path):
    payload = json.dumps(example("interface"))
    meta = cli("validate", "-", stdin=payload)
    d = tmp_path / "out"
    record = cli("run", "--out", str(d), stdin=payload)
    assert record["input_sha256"] == meta["input_sha256"]
    assert meta["valid"] is True
    assert cli("run", str(d / "input.json")) == record
    assert "error" in cli("run", "--out", str(d), stdin=payload, success=False)
    assert json.loads((d / "result.json").read_text()) == record


@pytest.mark.parametrize(
    "bad",
    [
        "{",
        '{"operation":"mask","operation":"scene"}',
        '{"operation":"mirror","normal":[NaN,0,0],"directions":[[0,0,1]]}',
        '{"operation":"unknown"}',
    ],
)
def test_malformed(bad):
    assert "error" in cli("run", stdin=bad, success=False)


@pytest.mark.parametrize(
    "name,patch",
    [
        ("aperture", {"size_mm": [0, 2]}),
        ("interface", {"n_in": True}),
        ("interface", {"n_out": -1}),
        ("mirror", {"normal": [0] * 3}),
        ("scene", {"directions": []}),
        ("focus", {"sectors": 5}),
        ("mask", {"background": [-1, 0, 0]}),
        ("spectrum", {"wavelength_nm": [3, 2, 1]}),
        ("spectrum", {"cmf_xyz": []}),
        ("scene", {"unknown": True}),
    ],
)
def test_bad_request(name, patch):
    with pytest.raises(ValidationError):
        simulate(example(name) | patch)


def test_physics():
    assert simulate(example("aperture")) == {"passes": [True, True, False], "count": 2}
    assert simulate(example("focus"))["best_sample_dpt"] == 2.5
    assert simulate(example("spectrum"))["Y_cd_m2"] == 683
    assert simulate(example("mask"))["transmission"] == 0.25
    assert simulate(example("mirror"))["directions"][0] == [0, 0, 1]
    rays = simulate(example("interface"))["rays"]
    assert rays[0]["R"] == pytest.approx(0.04)
    assert rays[-1]["branch"] == "tir" and rays[-1]["transmitted_deg"] is None
    samples = simulate(example("scene"))["rays"]
    assert [r["surface"] for r in samples] == ["sphere", "wall", None]
    assert samples[0]["distance_mm"] == pytest.approx(8)
    assert samples[-1]["distance_mm"] is None
    np.testing.assert_array_less(0, samples[0]["linear_rgb"])


@pytest.mark.parametrize(
    "name,patch",
    [
        ("uniform_path", {"emission_w_m3_sr": -1}),
        ("slab", {"g": -1}),
        ("slab", {"paths": True}),
        ("slab", {"paths": 2**20, "max_scatter": 4096}),
        ("rough", {"incidence_deg": 90}),
        ("rough", {"alpha": 0}),
        ("coherence", {"covariance_real": [[1, 2], [2, 1]]}),
        ("coherence", {"covariance_imag": [[0, 1], [1, 0]]}),
        ("coherence", {"covariance_imag": [[0, 0], [0, 0], [0, 0]]}),
        (
            "coherence",
            {
                "fields": [
                    {"field_real": [[0, 0], [0, 0]]},
                    {"field_real": [[0, 0, 0], [0, 0, 0]]},
                ]
            },
        ),
        ("coherence", {"padding": 9999}),
        ("coherence", {"distance_mm": 0}),
    ],
)
def test_invalid_transport_jobs(name, patch):
    with pytest.raises(ValidationError):
        simulate(example(name) | patch)
