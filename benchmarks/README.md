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
