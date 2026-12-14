# Replay and verification

## Inspect one run

Use an unused output directory. With a checkout, run from its root.

```sh
uv run --locked optics-lab validate examples/interface.json
uv run --locked optics-lab run examples/interface.json --out runs/glass
uv run --locked optics-lab run runs/glass/input.json
```

The CLI prints a JSON envelope to stdout. Only `run` creates artifacts when `--out` is present. Validation checks the request, including cross-field constraints. Exit 2 carries diagnostics on stderr for malformed input or file errors. Correct the indicated field or choose a fresh directory. Preserve earlier runs.

The input SHA-256 covers canonical JSON after defaults, not source code or output. Compare the version, NumPy version and the physical conditions as well. A replay should agree within a tolerance chosen for the observable. For a convergence study change only the sampling density and report the maximum absolute difference across matched samples.

## Verify the implementation

Run `uv run --locked pytest -q` for numerical and CLI regressions. Use `uv run --locked python formal/check.py` for theorem dependencies and comparisons against exact rational inputs. Lean is optional. Its pinned version and installation instructions are in `formal/`. The checker also accepts an absolute compiler path in LEAN. For a trusted downstream module, use the installed Python function opticslab.verification.check with the extension and required arguments.

If a comparison fails, reduce it to one request and preserve both values with their units and tolerances. Distinguish a violated theorem hypothesis, numerical disagreement and an empirical discrepancy. Exact arithmetic on binary floating-point inputs cannot remove measurement uncertainty.
