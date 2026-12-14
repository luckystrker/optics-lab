"""Run from an isolated Python environment containing the built wheel."""

import json
import subprocess
import sys
import tempfile
from pathlib import Path

import opticslab
from opticslab import verification


def cli(cwd, *args):
    return subprocess.check_output(
        [sys.executable, "-I", "-m", "opticslab.cli", *args], cwd=cwd
    )


def main():
    repo = Path(__file__).resolve().parents[1]
    if repo / "src" in Path(opticslab.__file__).resolve().parents:
        raise RuntimeError("Install the built wheel into a separate environment first")
    for filename in ("Optics.lean", "Oracle.lean", "lean-toolchain"):
        assert (verification.HERE / filename).is_file()
    with tempfile.TemporaryDirectory() as tmp:
        operations = json.loads(cli(tmp, "list"))
        schema = json.loads(cli(tmp, "schema"))
        assert set(operations) == set(schema["discriminator"]["mapping"])
        for name in sorted(operations):
            source = repo / "examples" / (name + ".json")
            record = cli(tmp, "run", source, "--out", name)
            folder = Path(tmp) / name
            result = json.loads(record)
            assert result["operation"] == name
            assert result["version"] == opticslab.__version__
            assert record == (folder / "result.json").read_bytes()
            replay = cli(tmp, "run", folder / "input.json")
            assert replay == record, name
            if name == "observer":
                assert cli(tmp, "view", source, "--out", "viewer") == record
                html = (Path(tmp) / "viewer" / "index.html").read_text(encoding="utf-8")
                assert result["input_sha256"] in html and "Optics.render" in html
                assert "{{kernel.js}}" not in html and "{{PAYLOAD}}" not in html
    print(json.dumps(dict(version=opticslab.__version__, replays=len(operations))))


if __name__ == "__main__":
    main()
