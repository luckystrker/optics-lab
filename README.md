# Optics Lab

A Python lab for rays, scalar wave optics, polarization, scattering and spectral photometry. Send a JSON request, get a numerical result, and replay the same inputs from a terminal, notebook or coding agent.

[Roadmap](ROADMAP.md) · [Verification benchmarks](benchmarks/README.md) · [Agent skill](.agents/skills/optics-lab/SKILL.md)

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

## Inspect an optical scene in a browser

```sh
uv run --locked optics-lab view examples/observer.json --out runs/inspection
```

Open `runs/inspection/index.html` in a browser. Drag to orbit, click to inspect the light along a ray and use the eye controls for focus or stereo. Motion uses a lower resolution and one central pupil ray. Pausing enables the requested pupil quadrature. The file works offline. It includes the complete scene, reference readings and source fields, so share it only with people allowed to see the inputs. Use `--lang ru` for the Russian interface.

The [observer guide](.agents/skills/optics-lab/references/observer.md) explains the radiance models, the field of view of sampled panels and how to reproduce a selected probe. This viewer uses geometric optics and relative RGB.

## Operations

| Request | Inputs | Outputs |
|---|---|---|
| [interface](examples/interface.json) | Two indices, signed angles from the normal | Transmission for each polarization, reflected fraction and branch |
| [mirror](examples/mirror.json) | Incident directions and surface normal | Reflected unit directions |
| [aperture](examples/aperture.json) | Observer, points and rectangular opening at z = 0 | Inclusive pass flags and count |
| [scene](examples/scene.json) | Boxes or clipped ellipsoids, light and camera rays | First hits, distances, hard shadows and linear RGB |
| [observer](examples/observer.json) | Digital surfaces, physical stops, source fields, panel sampling, camera and pupil | Linear reference and model values, visibility, window access and an optional offline viewer |
| [scene3d](examples/scene3d.json) | Beams, finite materials, films, panels and pixel detectors | Forward power transport, route images, event counts and a power budget |
| [wave_scene](examples/wave_scene.json) | Monochromatic complex source, aligned 3D ports, mirrors, splitters and phase delays | Interference, complex detector fields, irradiance and power by segment |
| [hybrid](examples/hybrid.json) | Named wave detector, optional FFT window and downstream 3D assembly | Direction cosines, power at the handoff, packet images and a joint energy ledger |
| [spectral_scene](examples/spectral_scene.json) | Wave, packet or hybrid system, spectra, material curves, optional observer and QE | Integrated irradiance, optional spectral cube, XYZ, flux and sensor currents |
| [tolerances](examples/tolerances.json) | Optical scene, variation distributions, correlations and acceptance limits | Paired sensitivities, trial outcomes, process and sampling spread, pass rate bounds |
| [thermomechanical](examples/thermomechanical.json) | Assembly, uniform temperature, rigid mounts and cantilever loads | Transformed scene, deformation and optical prediction |
| [transient](examples/transient.json) | Motion, temperature, gain intervals and response time | Frame powers, pixel energies, charge and detector response |
| [measurement_check](examples/measurement_check.json) | Labeled observations, provenance and operating conditions | Residuals, bias, RMSE and optional acceptance test on held-out rows |
| [lens_imaging](examples/lens_imaging.json) | Clear angular pupil or coaxial refracting groups, bands, detector planes and slit width | Radial PSF, signed transfer, MTF, incoherent and finite-source grating contrast, collected power |
| [optical_validation](examples/optical_validation.json) | Bundled protocol and optional numerical refinement | Glass angle residuals, slit positions, objective focus, spot widths and contrast |
| [mask](examples/mask.json) | Background and target in linear RGB | Maximum neutral transmission, required addition and excess |
| [focus](examples/focus.json) | Pupil diameter, depth, focus grid and frequencies | Geometric RMS blur and horizontal MTF |
| [spectrum](examples/spectrum.json) | Wavelengths, spectral radiance and observer weights | XYZ, luminance and chromaticity |
| [extinction](examples/extinction.json) | Uniform coefficient in m⁻¹ and path lengths in mm | Direct-beam fraction removed |
| [uniform_path](examples/uniform_path.json) | Absorption, scattering, incident radiance and directional emission | Unscattered radiance from each source along a path |
| [slab](examples/slab.json) | Thickness, absorption, scattering, anisotropy, beam and isotropic emission | Multiple scattering, face fluxes, absorption, unresolved paths and sampling errors |
| [rough](examples/rough.json) | Dielectric indices, GGX slope parameter, incidence and views | Single-reflection BRDF and hemispherical reflectance |
| [coherence](examples/coherence.json) | Scalar fields, coefficient correlations and propagation plane | Mean intensity, sampling pitch and squared norms |
| [propagate](examples/propagate.json) | Complex field, pitch, wavelength, distance and padding | Forward field, evanescent content, squared norms and axial flux |
| [diffraction](examples/diffraction.json) | Complex pupil, pitch, wavelength and focal length | Intensity PSF, incoherent MTF, physical sampling and Parseval ratio |
| [polarization](examples/polarization.json) | Jones vector and sequence of optical elements | Jones and Stokes states, reflected and transmitted branches |
| [coating](examples/coating.json) | Layer materials and thicknesses, wavelengths and angles | Complex amplitudes, polarized powers and loss by layer |
| [wave_focus](examples/wave_focus.json) | Axial distance, coated pupil zones, spectral bands, focus and angular frequencies | Throughput, relative axial intensity, wave MTF and clear geometric reference |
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

### Trace a three-dimensional optical assembly

```sh
uv run --locked optics-lab validate examples/scene3d.json
uv run --locked optics-lab run examples/scene3d.json --out runs/assembly
uv run --locked python benchmarks/scene3d.py
```

A collimated beam enters a ball lens, then a finite emitting and scattering block. A tilted rough dielectric redirects some of the light to a pixel detector. The detector also sees other paths. Compare its total power with the subset that followed the requested route.

```python
import json
from pathlib import Path

from opticslab.jobs import simulate

job = json.loads(Path("examples/scene3d.json").read_text())
out = simulate(job)
print(out["power_w"])
print(out["detectors"]["sensor"]["power_w"], out["routes"]["folded"]["power_w"])
assert abs(out["ledger_residual_w"]) < 1e-12
```

The example gives about 56 mW at the detector and 32 mW through the specified lens, sample and reflector sequence. Filters can overlap. The single-bounce rough model leaves about 645 mW untracked. See [layout and power conventions](.agents/skills/optics-lab/references/scene3d.md) and [independent controls](benchmarks/README.md#three-dimensional-scene).

### Aspheric lenses, rough transmission and coherent paths

```sh
uv run --locked optics-lab run examples/assemblies/doublet.json
uv run --locked optics-lab run examples/assemblies/rough_window.json
uv run --locked optics-lab run examples/wave_scene.json
uv run --locked python benchmarks/assemblies.py
```

The [doublet](.agents/skills/optics-lab/references/lenses.md) has three faces with two indices. The ray solver intersects the actual profiles, switches material at the shared face and follows reflected paths. The [rough window](.agents/skills/optics-lab/references/rough.md#transmission-through-a-solid) uses a Smith random walk to follow reflection and refraction on both sides of finite glass. Check `facet_limit` and `event_limit` independently.

For a centered interferometer, [wave_scene](.agents/skills/optics-lab/references/wave-scene.md) propagates complex fields through a directed network. This example switches the output by varying the optical path delay in one arm.

```python
import json
from pathlib import Path

from opticslab.jobs import simulate

job = json.loads(Path("examples/wave_scene.json").read_text())
plate = next(e for e in job["elements"] if e["name"] == "delay")
for delay in (0, 125, 250):
    plate["delay_nm"] = delay
    result = simulate(job)
    print(delay, result["detectors"]["A"]["power_w"])
```

At 500 nm, the expected sequence is 0, 0.5 and 1 W. See the [control calculations](benchmarks/README.md#assemblies).

## From an exit pupil to production tolerances

```sh
uv run --locked optics-lab run examples/studies/exit_pupil.json --out runs/pupil
uv run --locked optics-lab run examples/hybrid.json --out runs/grating
uv run --locked optics-lab run examples/spectral_scene.json --out runs/bands
uv run --locked optics-lab run examples/studies/production.json --out runs/study
uv run --locked python benchmarks/studies.py
```

[Hybrid transport](.agents/skills/optics-lab/references/hybrid.md) can start with refracted rays through a centered thick lens and reconstruct a scalar pupil before focus. A wave detector can also launch unpolarized packets by sampling its angular spectrum. Coherence ends at this handoff. Compare window widths and sampling refinements before inferring angular resolution.

The [combined example](examples/studies/production.json) sends nine lines through a periodic field ramp and tilted glass plate onto a detector with 10 µm pixels. A [spectral request](.agents/skills/optics-lab/references/spectral-scene.md) evaluates each wavelength separately. A [tolerance study](.agents/skills/optics-lab/references/tolerances.md) varies plate thickness and sensor position, measuring collected power in ten columns. The 5 mW limit and both standard deviations are synthetic. The small example exercises the workflow. Use more samples and independent measurements for process estimates. See [verification](benchmarks/README.md#coupled-studies).

## Image a point or grating through a lens

```sh
uv run --locked optics-lab run examples/lens_imaging.json --out runs/imaging
uv run --locked python benchmarks/lens_imaging.py
```

The [two-band example](examples/lens_imaging.json) places a point 500 mm before a thick singlet and samples three image planes with a 3 µm integrating slit. All wavelengths share the same detector. For an ideal reference with a known cutoff, try a clear pupil.

```sh
echo '{"operation":"lens_imaging","pupil":{"kind":"circular","na":0.2},"bands":[{"wavelength_nm":532,"weight":1}],"cycles_per_mm":[100,400,800]}' | uv run --locked optics-lab run -
```

Expect a 1.369 µm central width and zero contrast at 800 cycles/mm. Use the signed OTF to check reversals, the MTF for sinusoids and square CTF for equal-width bars. Check collected power before comparing stopped-down lenses. See the [request guide](.agents/skills/optics-lab/references/lens-imaging.md) and [independent numerical controls](benchmarks/lens-imaging.md).

For a transmissive binary grating, the example also supplies `"bar_source":{"sigma":0.25,"samples":512}`. This models an angular source disk with a quarter of the projected pupil radius. Inspect `planes[].illuminated_bars` for the resulting intensity harmonics and Michelson contrast. The ordinary `contrast` array remains the incoherent reference. See [source controls and through-focus observations](benchmarks/through-focus.md).

## Compare the optical core with published experiments

```sh
uv run --locked optics-lab run examples/optical_validation.json --out runs/core
uv run --locked python benchmarks/optical_core.py
```

The [offline protocol](benchmarks/optical-core.md) compares calculations with published glass, slit, seven-surface lens, point-image and star-target observations. The same page describes a separate [window transmission and color check](benchmarks/optical-core.md#optional-transmission-and-color-check) using external CIE tables.

The seven-surface model reproduces a published focal length calculation closely. At finite distance its full-aperture incoherent square-wave contrast is 3.31% versus 71% observed. The difference survives numerical refinement. The source profile, microscope acceptance and focus strongly affect the prediction. The historical setup remains underdetermined. Check the [dataset attributions](src/opticslab/validation/references.json) and original sources before redistributing data.

## Operating conditions and measurements

```sh
uv run --locked optics-lab run examples/thermomechanical.json --out runs/loaded
uv run --locked optics-lab run examples/transient.json --out runs/scan
uv run --locked optics-lab run examples/measurement_check.json --out runs/expansion
uv run --locked optics-lab run examples/studies/silica.json --out runs/silica
uv run --locked python benchmarks/environment.py
```

[Mounts and materials](.agents/skills/optics-lab/references/mechanics.md) act on packet, wave, hybrid and spectral assemblies. A 40 K rise expands the example's 50 mm support spacing by 40 µm. A transverse force of 1 N adds 38.1 µm of cantilever tip displacement and 1.43 mrad of tilt. The inputs describe a synthetic fixture. The calculation assumes prescribed uniform temperature, free expansion and small elastic deflection.

[Moving exposures](.agents/skills/optics-lab/references/transient.md) integrate quasi-static optical snapshots and a first-order response. The scan deposits 1 mJ in each of eight pixels before four milliseconds of darkness. Check the remaining response tail and refine the time grid. This method neglects light travel time, mechanical dynamics and changing temperatures within a part.

[Measurement checks](.agents/skills/optics-lab/references/measurements.md) retain source details, calibration labels and individual residuals. The [environment benchmark](benchmarks/README.md#operating-conditions) includes interlaboratory index changes, certified thermal expansion and measured beam deflection. Some experimental residuals are large. Passing the software tests does not establish accuracy on a new assembly.



### Sampled fields

Use [wave optics](src/opticslab/wave.py) directly for large NumPy arrays. This example calculates the incoherent modulation transfer at 24 cycles/mm, half the theoretical cutoff of the lens.

```python
from opticslab.wave import circular_pupil, diffraction

pupil = circular_pupil(256, pitch_um=5, diameter_mm=0.96)
result = diffraction(pupil, pitch_um=5, wavelength_nm=500, focal_mm=40)
iy, ix = (n // 2 for n in result.psf.shape)
offset = round(24 / result.frequency_step_per_mm)
assert abs(result.mtf[iy, ix + offset] - 0.391) < 0.001
```

See the [sampling guide](.agents/skills/optics-lab/references/waves.md) for units, FFT boundaries and convergence, and the [polarization guide](.agents/skills/optics-lab/references/polarization.md) for phase conventions.

### Coatings and focus

Run the two examples to compare a quarter-wave coating with a patterned pupil.

```sh
uv run --locked optics-lab run examples/coating.json
uv run --locked optics-lab run examples/wave_focus.json
uv run --locked python benchmarks/coated_focus.py
```

The example with a central silica disk passes about 99.54% of the incident weighted power. At 1 cycle/mrad the in-focus MTF falls from 0.768 for the clear pupil to 0.650. The phase varies across the pupil. See the [analytic check](benchmarks/README.md#coated-pupil), [material formats](.agents/skills/optics-lab/references/films.md) and [sampling instructions](.agents/skills/optics-lab/references/wave-focus.md).

In Python, construct a film stack in incident-to-exit order. Each response reports complex flux-normalized r and t, the power fractions R, T and A and the contribution of every layer to A.

```python
from opticslab.films import Layer, silica, stack

layers = [Layer(silica, 90), Layer(1.7 + 0.04j, 60)]
s, p = stack(layers, wavelength_nm=550, angle_deg=35, n_out=1.5)
for channel in (s, p):
    assert abs(channel.R + channel.T + sum(channel.absorption_by_layer) - 1) < 1e-12
```

### Scattering and partial coherence

Run four synthetic examples and their [numerical controls](benchmarks/README.md#scattering-and-partial-coherence).

```sh
uv run --locked optics-lab run examples/uniform_path.json
uv run --locked optics-lab run examples/slab.json
uv run --locked optics-lab run examples/rough.json
uv run --locked optics-lab run examples/coherence.json
uv run --locked python benchmarks/scattering.py
```

The [volume guide](.agents/skills/optics-lab/references/volume.md) distinguishes a single unscattered ray from flux through a slab. In the example slab, the direct beam contributes 16.53% of incident power. Including scattered light raises the total through the back to about 53.6%. Internal emission has its own budget.

```python
from opticslab.volume import slab

result = slab(10, absorption_per_m=30, scattering_per_m=150, g=0.6, seed=0)
beam = result["incident"]
assert sum(beam["counts"].values()) == 65536
print(beam["fraction"], beam["fraction_wilson95"])
```

The [rough surface example](.agents/skills/optics-lab/references/rough.md) uses outward source and viewing directions. The [coherence example](.agents/skills/optics-lab/references/coherence.md) predicts fringe visibility from two correlated pinholes. The Python entry points are `volume.uniform_path`, `volume.slab`, `rough.brdf`, `rough.reflectance` and `coherence.propagate` under `opticslab`.

### Coding agents

The repository includes an [Optics Lab skill](.agents/skills/optics-lab/SKILL.md) with task-specific references and [agent instructions](AGENTS.md). In a compatible agent, open the repository and try this prompt.

> Use $optics-lab to sweep incidence from 0° to 60° for glass to air. Check normal incidence, bracket the critical angle and save a replayable request.

For use outside the checkout, copy the complete `.agents/skills/optics-lab` directory to the agent's skill directory and make the CLI available on PATH.

## Physical scope

- Lengths are in mm unless marked otherwise. Ray directions point along propagation. In `scene`, lights point toward a distant source. Visibility uses opaque surfaces, direct lighting and constant fill. Linear RGB may exceed one.
- The single-interface operation is lossless and isotropic. T and R describe power. A neutral mask computes a per-ray bound. Combining independent per-ray solutions into a single optical system needs further checks.
- The geometric eye and wave pupil share a paraxial focus convention. Coated zones assume normal incidence in air. The model omits visual adaptation.
- Coherent film stacks allow passive complex indices and real exterior media. Each layer is uniform, smooth and isotropic. The incidence angle can vary across cases. No rough-surface scattering is included.
- The standalone slab has open faces. In `scene3d`, separated homogeneous blocks and spheres support refractive boundaries, thin films, absorption, emission and scattering. For multiple GGX encounters specify `rough_alpha` on a solid or a lens face. The legacy `rough` panel models one microfacet bounce. The remaining rough-surface power has an explicit untracked category.
- Each `scene3d` request uses one wavelength and analog Monte Carlo in air. Jones polarization follows each packet until a depolarizing bulk scatter. A coherent source pattern can set the launch intensity. The solver omits interference between separate ray paths.
- `wave_scene` uses coherent scalar propagation on periodic square grids and centered, acyclic paths. Each in-network lens acts as a thin phase plate. The optional ray pupil follows only the direct transmitted branch of a centered lens. Interference in a volume containing rough or scattering materials remains outside this model.
- Partial spatial coherence uses scalar fields at one frequency. The user supplies their statistical correlations.
- Scalar propagation assumes parallel planes in a homogeneous medium. Focal-plane diffraction is paraxial. Jones chains use a single fully polarized input and aligned incidence planes. The models omit polarization mixing in propagation and depolarizing materials.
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
