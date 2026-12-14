# Numerical wave controls

Run `uv run --locked python benchmarks/wave.py` from the checkout. The command emits JSON with library versions and errors. The test suite also exercises analytic phase, grazing incidence, evanescent decay, axial flux, pupil shifts, transfer normalization and wraparound controls.

## Circular aperture

For a uniform 0.96 mm circular pupil, 40 mm focal length and 500 nm wavelength, the incoherent cutoff D/(λf) is 48 cycles/mm. The analytic MTF is the normalized area of overlap of two equal disks. With u equal to absolute spatial frequency divided by cutoff, the value is 2(acos u − u√(1−u²))/π for u ≤ 1 and zero above cutoff. See the [Fourier optics treatment of pupil overlap](https://bpb-us-w2.wpmucdn.com/blogs.iu.edu/dist/e/267/files/2021/11/Fourier-Analysis-for-Beginners.pdf#page=174).

We sample the complex pupil across a 1.2 mm square, double the array size with zeros, transform it to the focal plane, square the modulus and normalize the intensity. The Fourier magnitude of that normalized PSF gives the incoherent MTF. The test compares the positive horizontal half-axis including DC. The Parseval ratio uses the energy before PSF normalization.

| Samples across the input | Maximum absolute MTF error |
|---:|---:|
| 64 | 0.001248 |
| 128 | 0.000799 |
| 256 | 0.000331 |
| 512 | 0.000095 |

These values are a regression example from Optics Lab 0.4.0 with NumPy 2.5.5. Sampling a hard edge can give nonmonotone errors on other grids.

## Free propagation

A 500 nm Gaussian starts with amplitude exp(−r²/w₀²) at waist w₀ = 30 µm on a 600 µm square. At 10 mm the [paraxial reference](https://www.physics.umd.edu/courses/Phys375/GammonSpring08/lab0.pdf#page=2) predicts w(z) = w₀√(1 + (λz/(πw₀²))²) = 60.94651 µm. Recover the radius from twice the intensity-weighted standard deviation along x. The [angular spectrum model](https://interactivetextbooks.tudelft.nl/tn2421/content/Chap6_Diffraction/DiffractiveOptics_2022_01Clean.html) gives 60.94716 µm. The models differ slightly even after grid refinement because the reference is paraxial.

The full-grid axial flux is conserved to within 10⁻¹³ relative error for these cases. This is a numerical consistency check. It cannot detect every periodic alias. Always vary both sampling pitch and domain extent before interpreting a new field.

## Polarized light

[Lossless dielectric amplitudes](https://interactivetextbooks.tudelft.nl/tn2421/content/Chap1_Basics/Basics_2022_01Clean.html) use a common s direction and p = k̂ × s on each path. The Python tests check Brewster extinction, normal reflection signs, Malus' law, quarter-wave conversion, phase on total internal reflection and comparison with independently computed scalar power coefficients. The interface calculation uses local angles and does not trace a ray between components.

## Coherent films

Run `uv run --locked python benchmarks/films.py` with development dependencies. The independent solver [tmm](https://arxiv.org/abs/1603.02720) is pinned at 0.2.0 for this benchmark. The installed Optics Lab package requires no external thin-film solver. The seeded comparison covers 160 stacks at both polarizations, zero to six films, 410–800 nm and angles up to 77°. The exterior media are lossless. The benchmark compares complex reflection, transmitted flux amplitude for propagating outputs, reflectance, transmittance and the fraction absorbed in each layer. It fails above 10⁻¹⁰ absolute error. In the 0.5.0 reference run the largest difference across all quantities was below 7 × 10⁻¹⁵.

The implementation propagates a field and its dual backward from the exit boundary. For transverse index u = n_in sin θ the longitudinal index is q = √(n² − u²), taking the passive branch. The s channel uses electric amplitude with admittance q. The p channel uses magnetic amplitude with admittance q/n². The real part of the conjugate field times its dual is proportional to the net normal flux. Differences between successive boundary fluxes give absorption by layer. The code scales each propagation matrix by exp(iδ), δ = 2πqd/λ, then normalizes the state to avoid growing exponentials. It uses the limiting off-diagonal term at q = 0.

Additional tests cover reciprocal propagation, a split homogeneous layer, transparent and opaque limits, frustrated total internal reflection and a matched quarter wave. In the [coating example](../examples/coating.json), at 600 nm the first reflected amplitude cancels the internally reflected sum at normal incidence. The uncoated boundary reflects about 14.79% and the ideal coated boundary reflects less than 10⁻²⁸. The example uses nondispersive ideal indices. The optional silica model instead uses [Malitson's refractive-index fit](https://opg.optica.org/josa/abstract.cfm?uri=josa-55-10-1205) over 210–3710 nm at 20 °C.

## Coated pupil

Run `uv run --locked python benchmarks/coated_focus.py`. The [example](../examples/wave_focus.json) places a 200 nm ideal silica film over the inner half-radius of an otherwise clear 3 mm pupil. It treats this pattern as a thin optical mask in air. The 480, 550 and 620 nm bands have integrated incident weights 1, 2 and 1. The source is on axis at 400 mm. The matched focus is 2.5 diopters.

For each zone the solver removes the phase of the displaced air path from the transmitted wave. An axial point contributes the paraxial [quadratic defocus phase](https://opg.optica.org/ol/abstract.cfm?uri=ol-42-24-5254) π × 1000 × (1000/d − F) × r²/λ for d and pupil radius coordinate r in mm, F in diopters and λ in nm. For each band the FFT yields a normalized intensity PSF and a complex OTF. Interpolate the OTF on a common angular frequency grid, weight by transmitted power, sum and take the modulus after normalization. The on-axis intensity ratio uses the clear matched-focus reference for the same spectrum, including its 1/λ² peak scaling. This ratio can differ from throughput even when integrated power is nearly unchanged.

The independent matched-focus calculation uses an analytic internal-reflection sum and disk overlap areas. Write the pupil as a full disk plus a central disk multiplied by Δ = t − 1. Its autocorrelation is the full disk overlap plus |Δ|² times the central overlap plus 2 Re(Δ) times the mixed overlap. For angular frequency f in cycles/mrad the displacement in mm is f λ/1000. This check shares the silica fit and input data with the FFT path.

| Observable | Analytic | Sampled, 512 × 512 |
|---|---:|---:|
| Weighted throughput | 0.995356 | 0.995352 |
| Relative on-axis intensity | 0.792841 | 0.792743 |
| MTF at 0.5 cycles/mrad | 0.823324 | 0.823359 |
| MTF at 1 cycle/mrad | 0.649713 | 0.649722 |
| MTF at 3 cycles/mrad | 0.246033 | 0.245991 |

The largest absolute MTF error for the four sampled frequencies was 0.000335 at 64 samples per side and 0.000043 at 512. The 512-grid check fails if any of the three error families exceeds 0.0005. The thresholds apply to this example. Refining a hard boundary can give nonmonotone errors. These checks do not validate the optical properties of any manufactured film.
