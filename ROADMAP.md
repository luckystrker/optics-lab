# Optics Lab roadmap

Optics Lab is a general-purpose simulation toolkit. A model is available when it has a documented domain, explicit units, a Python API and reproducible controls. CLI operations also provide a JSON Schema, a small example and replay tests. Independent measurements are a separate milestone for each model.

## Current coverage

| Area | Available | Open work and acceptance checks |
|---|---|---|
| Geometric optics | Planar apertures, mirrors, one dielectric interface, opaque analytic solids and shadows | Local coordinate frames and curved optical surfaces. Check reversibility, finite boundaries and grazing contacts. Return numerical failures separately from physical misses. |
| Imaging | Geometric pupil quadrature, paraxial refocus, sampled complex pupil PSF and MTF | Connect wave and geometric models at a common pupil. Compare defocus through focus, convergence in pupil pitch and agreement in the geometric limit. |
| Spectral radiometry | Sampled XYZ, single plate, bounded detector readings | Calibrated source and detector spectra with provenance. Predict held-out measurements and propagate uncertainty. |
| Media | Homogeneous direct extinction and time integration of passive transmission | Separate absorption, scattering and emission. Check the uniform-source slab solution, phase-function normalization and a full energy budget. |
| Wave optics | Scalar forward angular spectrum and paraxial Fourier imaging | Quantify aliasing with an independent diffraction integral. Add partial coherence and validated spectral superposition. |
| Materials and polarization | Jones elements and single lossless Fresnel splits | Coatings, complex indices, multiple reflections, depolarization and measured scattering. Check passive power balance and benchmark normal and oblique incidence. |
| Time | Finite exposure bounds for a constant probe | Time-varying input, moving geometry, detector integration and impulse response. Check step and impulse limits, order of events and convergence in time. |
| Thermal and mechanical effects | Planned | Thermal expansion and rigid mounts. Verify uniform heating, zero-load recovery and frame invariance. |
| Tolerances | Planned | Seeded correlated variation and sensitivities. Recover analytic means and covariances before reporting yield estimates. |

## Next integration checkpoints

1. Couple a sampled pupil to the focus model. Use monochromatic ideal and aberrated cases at multiple wavelengths. Keep geometric and diffraction predictions separately inspectable.
2. Add absorbing and emitting layers with explicit incident and outgoing flux, then a lossless thin-film stack with phase. Exercise transparent, opaque and zero-thickness limits.
3. Add a reusable validation report with model version, dataset license, calibrated inputs, held-out rows, uncertainty and residuals. Keep examples independent of private downstream fixtures.

## Verification

- [Numerical tests](tests) cover analytic limits, invalid inputs, conservation, CLI replay and grid refinement. [Wave benchmark](benchmarks/wave.py) records numerical errors across four grid sizes.
- [Lean](formal/README.md) checks selected algebraic identities and exact rational cases. Future checks include frame transformations, interval bounds and normalized discrete sums. FFT libraries and physical material laws remain outside the proofs.
- A future event scheduler should specify causality and exposure ordering before adding formal state-machine checks. A calculation that lacks a measured input must preserve that uncertainty.
