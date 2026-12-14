"""Build a standalone offline viewer from a validated observer job."""

import json
from pathlib import Path

import numpy as np

from .. import observer

HERE = Path(__file__).parent


def quadrature():
    rules = {}
    for count in (1, 4, 16, 64):
        xy, weights = observer.pupil_samples(count)
        rules[count] = np.column_stack((xy, weights)).tolist()
    return rules


def page(data, record, lang="en"):
    """Bundle only the normalized request and its numerical reference."""
    if data["operation"] != "observer" or lang not in ("en", "ru"):
        raise ValueError("Expected an observer job and a supported viewer language")
    bundle = json.dumps(
        {"job": data, "record": record, "quadrature": quadrature()},
        ensure_ascii=True,
        allow_nan=False,
        separators=(",", ":"),
    )
    # JSON goes last. Even an untrusted title containing HTML, script end tags
    # or template placeholder text remains inert data in a raw text element.
    body = (HERE / "layout.html").read_text(encoding="utf-8").replace("{{LANG}}", lang)
    for name in ("theme.css", "kernel.js", "worker.js", "ui.js"):
        body = body.replace(
            "{{" + name + "}}", (HERE / name).read_text(encoding="utf-8")
        )
    return body.replace("{{PAYLOAD}}", bundle.replace("<", r"\u003c"))
