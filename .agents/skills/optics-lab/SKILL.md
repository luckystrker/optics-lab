---
name: optics-lab
description: Run and verify Optics Lab JSON simulations for refraction, mirrors, apertures, scene visibility, hybrid ray-wave transport, spectral scenes, detector quantum efficiency, thermal expansion, cantilever deflection, moving exposures, detector response, optical validation, measured residuals, manufacturing tolerances, 3D optical assemblies, aspheres, cemented lenses, rough refraction, interferometers, detector images, stray light, neutral masks, paraxial focus, spectral photometry, beam extinction, absorption, volume emission, multiple scattering, rough dielectric BRDF, partial spatial coherence, time-resolved transmission, diffraction, PSF, MTF, complex fields, Jones polarization, thin-film coatings, complex indices or polychromatic focus. Use for preparing requests, comparing sweeps, interpreting results and checking the lab's Lean proofs.
---

# Optics Lab

Use `optics-lab` from PATH, or `uv run --locked optics-lab` at the repository root. Discover available models with `list`. Inspect `schema <operation>` for the one you need.

1. State the observable and choose a control with a known outcome. Keep physical inputs distinct from assumptions. Ask for missing information only when it changes the requested result.
2. Load the relevant guide below and build one JSON object. Preserve units in field names. The CLI accepts a file or stdin.
3. Run `validate` before an expensive sweep. Use `run` with a fresh `--out` directory when you need replayable artifacts. Inspect stderr on exit 2.
4. Report the result with units, control, model limits and any unresolved inputs. For repeatability include the normalized input hash or a path to the saved request.

## Read on demand

- [Interfaces, mirrors and apertures](references/rays.md) for signs, propagation branches and boundary cases.
- [3D power transport](references/scene3d.md) for optical assemblies, material boundaries, detector pixels and path filters.
- [Scenes and masks](references/scenes.md) for hits, shadows and relative RGB.
- [Coherent optical paths](references/wave-scene.md) for phase maps, beam splitters and interference at detectors.
- [Hybrid transport](references/hybrid.md) for a thick lens exit pupil and conversion of fields to packets.
- [Spectral scenes](references/spectral-scene.md) for source spectra, dispersion, sensor current and XYZ maps.
- [Manufacturing tolerances](references/tolerances.md) for correlations, sensitivities and pass rates.
- [Thermomechanical scenes](references/mechanics.md) for temperature, supports, load and rigid poses.
- [Moving exposures](references/transient.md) for time samples, modulation and sensor lag.
- [Measurement checks](references/measurements.md) for held-out residuals, provenance and uncertainty.
- [Optical validation](references/optical-validation.md) for the published glass, slit and objective comparisons.
- [Lenses](references/lenses.md) for signed sag profiles, cemented interfaces, stops and geometric versus wave focus.
- [Focus and spectra](references/sampling.md) for pupil quadrature, frequencies and photometric units.
- [Extinction and exposure](references/medium.md) for path loss, pulse integration and missing time.
- [Volume transport](references/volume.md) for emitting paths, scattering slabs, statistical intervals and unresolved energy.
- [Rough surfaces](references/rough.md) for GGX reflection, transmission and multiple facet encounters.
- [Partial coherence](references/coherence.md) for field correlations, mean intensity and interference visibility.
- [Waves and diffraction](references/waves.md) for angular spectra, complex pupils, sampling, PSF and MTF.
- [Polarization](references/polarization.md) for Jones vectors, retarders, Stokes output and Fresnel phase.
- [Coatings](references/films.md) for dispersion, interference and absorption in individual layers.
- [Through-focus imaging](references/wave-focus.md) for coated pupils, spectral weighting and the geometric reference.
- [Replays and verification](references/verification.md) for multiple runs, failures, numerical checks or Lean.

The lab computes idealized models. A favorable simulation alone cannot establish measured performance.
