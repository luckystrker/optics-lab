"""JSON in, JSON out. Validation and execution use one schema."""

import argparse
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
from pydantic import ValidationError

from . import __version__
from .jobs import ADAPTER, OPERATIONS


def encode(value):
    return json.dumps(value, allow_nan=False, sort_keys=True, separators=(",", ":"))


def unique(pairs):
    obj = {}
    for key, value in pairs:
        if key in obj:
            raise ValueError(f"Duplicate key {key!r}")
        obj[key] = value
    return obj


def execute(args):
    if args.command == "list":
        return {key: model.__doc__ for key, model in OPERATIONS.items()}
    if args.command == "schema":
        if args.operation is None:
            return ADAPTER.json_schema()
        if args.operation not in OPERATIONS:
            raise ValueError(f"Unknown operation {args.operation!r}")
        return OPERATIONS[args.operation].model_json_schema()
    text = (
        sys.stdin.read()
        if args.input == "-"
        else Path(args.input).read_text(encoding="utf-8")
    )
    with np.errstate(over="raise", invalid="raise", divide="raise"):
        request = ADAPTER.validate_python(json.loads(text, object_pairs_hook=unique))
    data = request.model_dump()
    digest = hashlib.sha256(encode(data).encode()).hexdigest()
    info = {
        "schema_version": 1,
        "version": __version__,
        "numpy": np.__version__,
        "operation": request.operation,
        "input_sha256": digest,
    }
    if args.command == "validate":
        return {**info, "valid": True}
    if args.command == "view" and request.operation != "observer":
        raise ValueError("The viewer requires an observer request")
    # Some validators trace complete pupils. Solve the already validated job.
    with np.errstate(over="raise", invalid="raise", divide="raise"):
        result = request.solve()
    output = {**info, "result": result}
    payload = encode(output)
    if args.command == "view":
        from .viewer import page

        html = page(data, output, args.lang)
    if args.out:
        directory = Path(args.out)
        directory.mkdir(parents=True, exist_ok=False)
        (directory / "input.json").write_text(encode(data) + "\n", encoding="utf-8")
        (directory / "result.json").write_text(payload + "\n", encoding="utf-8")
        if args.command == "view":
            (directory / "index.html").write_text(html, encoding="utf-8")
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--version", action="version", version=__version__)
    commands = parser.add_subparsers(dest="command", required=True)
    commands.add_parser("list", help="Discover operations")
    commands.add_parser("schema", help="Print a JSON Schema").add_argument(
        "operation", nargs="?"
    )
    for name in ("validate", "run", "view"):
        cmd = commands.add_parser(name)
        cmd.add_argument(
            "input", nargs="?", default="-", help="Request file or - for stdin"
        )
        if name == "view":
            cmd.add_argument("--lang", choices=("en", "ru"), default="en")
            cmd.add_argument(
                "--out", required=True, help="New directory for an offline viewer"
            )
        if name == "run":
            cmd.add_argument(
                "--out", help="New directory for normalized input and result"
            )
    try:
        args = parser.parse_args()
        print(encode(execute(args)))
        return 0
    except ValidationError as exc:
        error = {
            "error": "validation",
            "issues": exc.errors(
                include_input=False, include_url=False, include_context=False
            ),
        }
    except (ValueError, OSError, ArithmeticError) as exc:
        error = {"error": type(exc).__name__, "message": str(exc)}
    print(encode(error), file=sys.stderr)
    return 2


if __name__ == "__main__":
    sys.exit(main())
