"""Compile the proofs, audit dependencies and compare Python with Lean on exact inputs."""

import os
import re
import shutil
import subprocess
from collections import Counter
from fractions import Fraction
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from opticslab.eye import point, stereo_point
from opticslab.interface import boundary, reflect
from opticslab.photometry import incoherent_plate
from opticslab.transport import aperture, ideal_mask

HERE = Path(__file__).resolve().parent / "proofs"
VERSION = (HERE / "lean-toolchain").read_text().strip().split(":v")[1]
AXIOMS = {"propext", "Classical.choice", "Quot.sound"}


def executable(lean=None):
    lean = lean or os.environ.get("LEAN") or shutil.which("lean")
    if not lean:
        raise RuntimeError("Lean not found. Set LEAN to the path of the compiler.")
    version = subprocess.check_output([lean, "--version"], cwd=HERE, text=True)
    if f"version {VERSION}," not in version:
        raise RuntimeError(f"Expected Lean {VERSION}, got {version.strip()}")
    return lean


REQUIRED = {
    "inside_iff",
    "interval_filter",
    "span",
    "ray_iff",
    "mask_optimal",
    "balance",
    "additive_minimum",
    "chief_ray",
    "matched_focus_iff",
    "bounce_norm",
    "bounce_normal",
    "bounce_tangent",
    "bounce_twice",
    "snell",
    "total_internal_reflection",
    "critical_normal",
    "forward_unique",
    "fresnel_balance",
    "plate_balance",
    "plate_series",
    "axial_minimum",
    "conic_focus",
    "bar_modulation",
    "grating_orders",
    "grating_centres",
    "wave_modulus",
    "wave_phase",
    "film_flux",
    "quarter_match",
    "stokes_pure",
    "wave_butterfly",
}


def compile_proofs(run, folder, module, required):
    source = folder / f"{module}.lean"
    run("-o", folder / f"{module}.olean", source.name)
    names = re.findall(r"^theorem (\w+) ", source.read_text(), re.MULTILINE)
    if not names:
        raise ValueError(f"No theorem declarations in {source.name}")
    if not required.issubset(names):
        raise ValueError(f"Missing proofs {required - set(names)}")
    audit = folder / "Audit.lean"
    audit.write_text(
        f"import {module}\n" + "".join(f"#print axioms {module}.{n}\n" for n in names)
    )
    lines = run(audit).splitlines()
    for name, line in zip(names, lines, strict=True):
        prefix = f"'{module}.{name}'"
        if line == f"{prefix} does not depend on any axioms":
            continue
        match = re.fullmatch(re.escape(prefix) + r" depends on axioms: \[(.*)\]", line)
        if not match or not set(match[1].split(", ")) <= AXIOMS:
            raise ValueError(f"Unexpected dependencies for {name}: {line}")
    return len(names)


def cases():
    rng = np.random.default_rng(42)
    for e in (-15.0, 0.0, 18.0):
        h = 80.0
        for z in (-1.0, 0.0, 13.0, 79.0, 80.0, 90.0):
            for edge in (-6.0, 6.0):
                x = (edge * (h - z) + e * z) / h
                for v in (np.nextafter(x, -np.inf), x, np.nextafter(x, np.inf)):
                    yield "ray", (e, h, v, z, 6.0)
    for _ in range(256):
        yield "ray", tuple(rng.uniform([-20, 5, -12, -1, 1], [20, 90, 12, 30, 10]))
    for row in rng.integers(0, 32, size=(256, 6)) / 16:
        yield "rgb", tuple(row)
    for row in rng.normal(size=(128, 6)):
        yield "mirror", (*row[:3], *(row[3:] / np.linalg.norm(row[3:])))
    for a, b in [
        (1.0, 1.0),
        (1.0, 1.5),
        (1.5, 1.0),
        (2.0, 1.0),
        (1.6, 1.0),
        (1.51, 1.33),
    ]:
        for s in np.linspace(-1, 1, 65):
            yield "snell", (a, b, s)
        if b < a:
            v = b / a
            for sign in (-1, 1):
                for x in (np.nextafter(v, 0), v, np.nextafter(v, 1)):
                    yield "snell", (a, b, sign * x)
    for n in np.linspace(1.0, 4.0, 129):
        yield "plate", (n,)
    for e in (-30.0, 30.0):
        for d in (250.0, 400.0, 800.0):
            for u in (-1.0, 0.0, 1.0):
                for f in (1.0, 2.0, 3.0, 1000 / d):
                    yield "eye", (e, 400.0, d, u, f)


def python_values(kind, args):
    if kind == "ray":
        e, h, x, z, r = args
        # Check both transverse axes with different widths.
        hits = [
            aperture([e, 0, h], [[x, 0, z]], [2 * r, 1])[0],
            aperture([0, e, h], [[0, x, z]], [1, 2 * r])[0],
        ]
        if hits[0] != hits[1]:
            raise ValueError(f"Axis mismatch {args}")
        return [int(hits[0])]
    if kind == "rgb":
        b, r = np.array(args).reshape(2, 3)
        t, _, emission = ideal_mask(b, r)
        return [*t, *emission, *np.maximum(0, b - r)]
    if kind == "mirror":
        return reflect(np.array(args[:3]), np.array(args[3:]))
    if kind == "snell":
        hit = boundary(*args)
        if hit.branch == "tir":
            return [-1, 0.0, 0.0]
        return [int(hit.branch == "forward"), hit.sine, hit.cosine**2]
    if kind == "plate":
        return [v[0] for v in incoherent_plate(args, 0)]
    e, s, d, u, f = args
    pixels, _ = stereo_point(abs(e) * 2, d, s)

    def shift(distance):
        return point(np.array([[u, 0]]), np.ones(1), distance, f, [0])[0][0, 0]

    return [pixels[int(e > 0)], shift(d), shift(s)]


def compare(run, records):
    records = list(records)
    if not records:
        raise ValueError("Expected at least one numeric case")

    def encode(v):
        n, d = float(v).as_integer_ratio()
        return f"{n}/{d}"

    payload = "".join(
        k + " " + " ".join(map(encode, args)) + "\n" for k, args in records
    )
    lines = run("--run", "Oracle.lean", stdin=payload).splitlines()
    errors = {}
    for (kind, args), line in zip(records, lines, strict=True):
        exact = [float(Fraction(s)) for s in line.split()]
        actual = python_values(kind, args)
        tol = 0 if kind == "ray" else 1e-13
        np.testing.assert_allclose(
            actual, exact, atol=tol, rtol=0, err_msg=f"{kind} {args}", equal_nan=False
        )
        errors[kind] = max(
            errors.get(kind, 0.0), float(np.max(np.abs(np.subtract(actual, exact))))
        )
    return {"cases": dict(Counter(k for k, _ in records)), "max_abs_error": errors}


def check(*, lean=None, extension=None, required=(), records=None):
    """Verify installed kernels and optionally a trusted downstream Lean module.

    A downstream module imports Optics and uses its own file stem as namespace.
    Optional records replace the standard numerical fixtures for this invocation.
    Lean source can execute code. Only load trusted local modules.
    """
    compiler = executable(lean)
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        for file in ("Optics.lean", "Oracle.lean", "lean-toolchain"):
            shutil.copyfile(HERE / file, folder / file)

        def run(*args, stdin=""):
            proc = subprocess.run(
                [compiler, "-DwarningAsError=true", *args],
                check=False,
                cwd=folder,
                env={**os.environ, "LEAN_PATH": tmp},
                text=True,
                input=stdin,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
            )
            if proc.returncode:
                raise RuntimeError(
                    proc.stdout or f"Lean failed with code {proc.returncode}"
                )
            return proc.stdout

        count = compile_proofs(run, folder, "Optics", REQUIRED)
        if extension is not None:
            source = Path(extension)
            if not re.fullmatch(
                r"[A-Za-z][A-Za-z0-9_]*\.lean", source.name
            ) or source.stem in {"Optics", "Oracle", "Audit"}:
                raise ValueError("Expected a distinct Lean module name")
            shutil.copyfile(source, folder / source.name)
            count += compile_proofs(run, folder, source.stem, set(required))
        elif required:
            raise ValueError("Expected extension for the specified theorem names")
        return {
            "lean": VERSION,
            "theorems": count,
            **compare(run, cases() if records is None else records),
        }
