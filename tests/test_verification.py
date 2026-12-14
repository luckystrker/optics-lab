import os
from pathlib import Path

import pytest

from opticslab import verification


def test_proof_resources():
    for name in ("Optics.lean", "Oracle.lean", "lean-toolchain"):
        assert (verification.HERE / name).is_file()


def test_audit_rejects_new_axioms(tmp_path):
    (tmp_path / "Probe.lean").write_text("theorem neutral : True := by trivial\n")

    def fake(*args):
        return "'Probe.neutral' depends on axioms: [sorryAx]\n"

    with pytest.raises(ValueError, match="Unexpected dependencies"):
        verification.compile_proofs(fake, tmp_path, "Probe", {"neutral"})
    with pytest.raises(ValueError, match="Missing proofs"):
        verification.compile_proofs(fake, tmp_path, "Probe", {"another"})


@pytest.mark.skipif(
    not os.environ.get("LEAN"), reason="Set LEAN to test the optional compiler"
)
def test_local_extension(tmp_path):
    source = Path(tmp_path) / "Probe.lean"
    source.write_text("""import Optics
namespace Probe
theorem identity (r : Rat) : Optics.project 0 1 r 0 = r := by
  unfold Optics.project
  grind
end Probe
""")
    result = verification.check(
        extension=source, required={"identity"}, records=[("ray", (0, 4, 2, 1, 3))]
    )
    assert result["cases"] == {"ray": 1}
    assert result["max_abs_error"] == {"ray": 0.0}
