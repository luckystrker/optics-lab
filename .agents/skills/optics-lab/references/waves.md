# Scalar wave optics

Use `schema propagate` for complex amplitude on parallel planes and `schema diffraction` for an ideal lens receiving a complex pupil. Both accept rectangular grids in [row y, column x] order, square sample pitch in µm and in-medium wavelength in nm. Real and optional imaginary matrices must have matching shapes. Use complex amplitude, taking the square root of intensity when phase is known. A measured intensity alone leaves the phase undetermined.

## Parallel planes

Run `examples/propagate.json` first. The solver uses the exp(−iωt) convention and multiplies each spatial frequency by exp(i 2π z sqrt(1 − λ²(fx² + fy²)) / λ). The forward square root decays above cutoff. Negative distances are excluded. At zero distance both field components must be recovered. A single propagating mode on the discrete frequency grid changes phase only.

The FFT domain is periodic. Integer padding multiplies both dimensions with zeros before propagation. The returned field is cropped to the input window. Compare input and output axial flux on the padded grid. Each propagating mode is weighted by its direction cosine. Squared norms are discrete sums and can decrease for evanescent components. The cropped norm can decrease further as light leaves the window. None of these diagnostics certifies spatial sampling.

For an isolated field, increase padding at fixed pitch to check wraparound. Next halve the pitch at fixed physical extent and compare aligned samples. A plane wave intended to be periodic should use padding 1. Avoid chaining cropped results when significant amplitude has left the window. Use a larger explicit domain instead.

## Focal plane

Run `examples/diffraction.json` to obtain the normalized intensity PSF and incoherent MTF. The center index is floor(N/2) along each axis. Coordinates are index offsets multiplied by the returned image spacing in µm or frequency step in cycles/mm. Padding at least 2 prevents wraparound in the pupil autocorrelation. It refines focal-plane spacing without refining the pupil itself.

Check PSF sum, MTF at zero frequency and the Parseval ratio against 1. A phase ramp shifts the PSF and preserves MTF. Use the Python `opticslab.wave.diffraction` result for complex OTF. The JSON paths accept at most 2²⁰ padded samples to limit serialization overhead. Use NumPy arrays directly for larger runs.

The circular-pupil benchmark uses 0.96 mm diameter, 40 mm focal length and 500 nm wavelength. Incoherent cutoff is 48 cycles/mm. Run `uv run --locked python benchmarks/wave.py` for the grid sweep and Gaussian propagation check. See the [benchmark notes](https://github.com/luckystrker/optics-lab/blob/main/benchmarks/README.md) for formulas.
