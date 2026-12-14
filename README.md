# Optics Lab

A small Python lab for geometric optics and spectral photometry. Send a JSON request, get a numerical result, and replay the same inputs from a terminal, notebook or coding agent.

## Try a boundary crossing

Requires Python 3.11+ and [uv](https://docs.astral.sh/uv/).

```sh
git clone https://github.com/luckystrker/optics-lab.git
cd optics-lab
uv run --locked optics-lab list
uv run --locked optics-lab schema interface
uv run --locked optics-lab validate examples/interface.json
uv run --locked optics-lab run examples/interface.json --out runs/first
```

The example sends rays from an index of 1.5 into an index of 1.0. At normal incidence the reflected power fraction is 0.04. At 45° the ray undergoes total internal reflection. Check `result.rays` for the two branches.

You can also install from a checkout with `python -m pip install .` inside a virtual environment and use `optics-lab` directly.

## Operations

| Request | Inputs | Outputs |
|---|---|---|
| [interface](examples/interface.json) | Two indices, signed angles from the normal | Transmission for each polarization, reflected fraction and branch |
| [mirror](examples/mirror.json) | Incident directions and surface normal | Reflected unit directions |
| [aperture](examples/aperture.json) | Observer, points and rectangular opening at z = 0 | Inclusive pass flags and count |
| [scene](examples/scene.json) | Boxes or clipped ellipsoids, light and camera rays | First hits, distances, hard shadows and linear RGB |
| [mask](examples/mask.json) | Background and target in linear RGB | Maximum neutral transmission, required addition and excess |
| [focus](examples/focus.json) | Pupil diameter, depth, focus grid and frequencies | Geometric RMS blur and horizontal MTF |
| [spectrum](examples/spectrum.json) | Wavelengths, spectral radiance and observer weights | XYZ, luminance and chromaticity |
| [extinction](examples/extinction.json) | Uniform coefficient in m⁻¹ and path lengths in mm | Direct-beam fraction removed |
| [exposure](examples/exposure.json) | Transmission samples and exposure duration in seconds | Equivalent blackout time and bounds on mean removal |

Extinction uses the Beer–Lambert law. Exposure integrates linear segments under constant incident light. Missing time can be anywhere between opaque and transparent. Both operations exclude light added to the detector by the medium. See [the measurement guide](.agents/skills/optics-lab/references/medium.md).

### Machine interface

`schema` without an operation emits a discriminated JSON Schema for all requests. `validate` and `run` read a single JSON object from a path or stdin. Unknown fields and duplicate JSON keys are rejected. For example, pipe a mirror request directly into the CLI.

```sh
echo '{"operation":"mirror","normal":[0,1,0],"directions":[[0,-1,0]]}' | uv run --locked optics-lab run -
```

The result envelope carries `schema_version`, package and NumPy versions, `operation`, `input_sha256` and `result`. The hash covers normalized input including defaults. Input errors produce JSON on stderr and exit code 2. CLI flag errors use standard argparse help. Omit `--out` for stdout only. With `--out`, choose a new directory. Optics Lab writes `input.json` and `result.json` and refuses to replace an existing directory.

```sh
uv run --locked optics-lab run runs/first/input.json
```

### Python

```python
from opticslab.jobs import simulate

result = simulate(
    {
        "operation": "focus",
        "pupil_mm": 3,
        "distance_mm": 400,
        "focus_dpt": [2, 2.5, 3],
        "cycles_per_mrad": [0, 0.25],
    }
)
assert result["best_sample_dpt"] == 2.5
```

The Python API returns the result body. Lower-level modules expose [finite-pupil refocusing](src/opticslab/eye.py), [light transport](src/opticslab/transport.py), [interfaces](src/opticslab/interface.py) and [photometric integration](src/opticslab/photometry.py).

### Coding agents

The repository includes an [Optics Lab skill](.agents/skills/optics-lab/SKILL.md) with task-specific references and [agent instructions](AGENTS.md). In a compatible agent, open the repository and try this prompt.

> Use $optics-lab to sweep incidence from 0° to 60° for glass to air. Check normal incidence, bracket the critical angle and save a replayable request.

For use outside the checkout, copy the complete `.agents/skills/optics-lab` directory to the agent's skill directory and make the CLI available on PATH.

## Physical scope

- Lengths are in mm unless marked otherwise. Ray directions point along propagation. Scene lights point toward a distant source. Visibility uses opaque surfaces, direct lighting and constant fill. Linear RGB may exceed one.
- Interfaces are lossless and isotropic. T and R describe power. A neutral mask computes a per-ray bound. Combining independent per-ray solutions into a single optical system needs further checks.
- The eye model is geometric and paraxial. Diffraction, visual adaptation and optical aberrations are outside its scope.
- Spectral radiance is in W/(m² sr nm). Supply the matching observer functions on the same nanometre grid. The example uses synthetic weights for a unit test. Absolute photometry requires calibrated input. No third-party spectral datasets are bundled.

## Verification

```sh
uv run --locked pytest -q
uv run --locked ruff check
uv run --locked ruff format --check
```

[Optional Lean checks](formal/README.md) verify general mathematical relations and compare numerical kernels with rational calculations. These checks cover model assumptions and arithmetic. Physical validation requires independent measurements.

## Using the library in other simulations

The Python ray tracer accepts a uniform RGB value, a color per ray or an environment function. A function sees world origins and normalized directions, both shaped (N, 3). The same environment can be passed to `eye.refocus` for finite-pupil sampling. JSON scene requests continue to accept plain data only.

```python
from opticslab.transport import trace


def environment(origins, directions):
    return (directions[:, 2:3] + 1) / 2


image = trace([], [0, 0, 0], [[0, 0, 1]], [0, 0, 1], background=environment)
assert image.rgb.tolist() == [[1, 1, 1]]
```

By default, `trace` normalizes input directions. Pass `unit_rays=True` to validate and preserve directions that are already normalized. The [Lean checker](formal/README.md) is available in the installed package for projects that add their own mathematical constraints.

## License

[MIT](LICENSE)
