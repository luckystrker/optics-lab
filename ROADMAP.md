# Optics Lab roadmap

Optics Lab is a general-purpose simulation toolkit. A model is available when it has a documented domain, explicit units, a Python API and reproducible controls. CLI operations also provide a JSON Schema, a small example and replay tests. Independent measurements are a separate milestone for each model.

## Current coverage

| Area | Available | Open work and acceptance checks |
|---|---|---|
| Geometric optics | Local frames, ball lenses, rotational aspheres, cemented groups, finite refractive blocks, apertures, mirrors, opaque solids and shadows | Extend to inflected profiles, freeforms and nested volumes. Check reversibility, finite boundaries and grazing contacts. Return numerical failures separately from physical misses. |
| 3D transport | Forward polarized packets, coatings, finite media, pixel detectors, filters by path and local angular spectra from wave ports | Validate field-to-packet angular spread against measured data. Quantify window dependence and include polarization at the handoff. |
| Imaging | Geometric refocus, complex pupil PSF, spectral MTF through focus, concentric film masks | Compare calibrated aberrations with measured PSFs at held-out focus settings. |
| Interactive observer | Offline geometric ray viewer, fixed spatial sources, sampled planar and thin lens controls, independent probe replay | Add calibrated spectra and compare measured angular responses with predicted panel signals. Validate pupil sampling through focus. |
| Spectral radiometry | Per-source lines and densities, dispersive wave and packet scenes, XYZ maps, QE currents and bounded detector readings | Calibrated source and detector spectra with provenance. Predict held-out measurements and propagate uncertainty. |
| Media | Unscattered radiance, passive exposures, scattering and emission in slabs and finite refractive volumes | Add heterogeneous densities and measured scattering kernels. Check escape and boundary losses against independent transport solutions. |
| Wave optics | Direct thick lens pupil reconstruction, scalar angular spectrum, coherent 3D port networks, finite-conjugate axial imaging with PSF, OTF, MTF and binary gratings under finite illumination, partial spatial coherence | Extend the finite-pupil checks to off-axis fields and vector diffraction. Add temporal coherence with delay and bandwidth controls. |
| Materials and polarization | Jones elements, coherent stacks, complex indices, multiple reflections and individual layer losses. GGX reflection and rough dielectric transmission with repeated microfacet encounters | Mixed coherent and incoherent layers, depolarization and measured scattering. Compare independent reflectance spectra. |
| Time | Moving quasi-static scenes, source gain ramps, pixel exposure, QE charge, first-order detector lag and fixed-probe bounds | Measure a detector impulse response. Add flight-time transport, adaptive sampling near visibility events and shutter timing. |
| Thermal and mechanical effects | Uniform free expansion, index drift, rigid mounts and static end-loaded cantilevers | Resolve experimental geometry discrepancies. Add nonuniform temperature, measured mount compliance, elastic surface distortion and dynamic loads. |
| Tolerances | Seeded correlated Gaussian and independent uniform errors, paired sensitivities, repeat noise, pass bounds | Compare joint specifications against measured lot distributions and assembly covariance. Add rigid group perturbations and calibration uncertainty. |

## Optical validation status

The [optical core protocol](benchmarks/optical-core.md) covers reflection, slit positions, compound-lens contrast, measured point images and a star target. A separate six-pane transmittance and chromaticity check takes standard CIE inputs. [Axial imaging controls](benchmarks/lens-imaging.md) compare independent numerical methods in and around focus.

The historical objective gives 3.31% full-aperture incoherent wave contrast versus 71% reported. Aperture, illumination and refocusing change the result materially. A [through-focus comparison](benchmarks/through-focus.md) on another instrument shows that the location of contrast minima and the absolute contrast can favour different illumination models. An exploratory fit to outer frequencies fails to account for the middle of the curve. Obtain the actual lens prescription by wavelength, illumination profile, focus, acceptance and slit response before claiming predictive contrast. The glass trace, rough materials, scattering volumes and hybrid field conversion still need independent measurements.

## Next integration checkpoints

1. Extend [coated pupils](benchmarks/README.md#coated-pupil) to calibrated aberration maps. Compare with clear and phase-only controls.
2. Validate [interferometers, lenses and rough boundaries](benchmarks/README.md#assemblies) against measured data. Compare the [reconstructed pupil](benchmarks/README.md#coupled-studies) against measured through-focus PSFs and finite-thickness diffraction.
3. Extend [measurement checks](benchmarks/README.md#operating-conditions) to measured detector transients and deformed wavefronts. Account for covariance, packet noise and uncertainty of fitted parameters.

## Verification

- [Numerical tests](tests) cover analytic limits, invalid inputs, conservation, CLI replay and grid refinement. [Wave benchmark](benchmarks/wave.py) records numerical errors across four grid sizes. The [scattering benchmark](benchmarks/scattering.py) compares independent numerical methods and analytic fringes. [Assembly controls](benchmarks/assemblies.py) check spatial interference, geometric focus and rough transmission.
- [Lean](formal/README.md) checks selected algebraic identities and exact rational cases. Future checks include frame transformations, interval bounds and normalized discrete sums. FFT libraries and physical material laws remain outside the proofs.
- A future event scheduler should specify causality and exposure ordering before adding formal state-machine checks. A calculation that lacks a measured input must preserve that uncertainty.
