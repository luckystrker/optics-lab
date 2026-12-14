# Optics Lab

For simulation requests, start with the [repository skill](.agents/skills/optics-lab/SKILL.md). Load the reference for the selected operation only.

For code changes, the request models in `src/opticslab/jobs.py` define both the CLI contract and the generated JSON Schema. Keep one neutral request per operation in `examples/`. Exercise known limits and failure branches in tests. Keep generated output in `runs/`.

Run `uv run --locked pytest -q`, `uv run --locked ruff check` and `uv run --locked ruff format --check`. When changing a formalized relation, compare the kernel against the [Lean reference](formal/README.md).
