"""Run the same proof checks that ship in the Python distribution."""

import json
import os
from pathlib import Path

from opticslab.verification import check

if __name__ == "__main__":
    local = Path(__file__).resolve().parent / ".toolchain/bin/lean"
    lean = os.environ.get("LEAN") or (local if local.exists() else None)
    print(json.dumps(check(lean=lean), indent=2))
