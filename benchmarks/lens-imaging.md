# Axial imaging checks

```sh
uv run --locked optics-lab run examples/lens_imaging.json --out runs/singlet
uv run --locked python benchmarks/lens_imaging.py
```

[Request and result guide](../.agents/skills/optics-lab/references/lens-imaging.md) · [Published observations](optical-core.md) · [Reconstruction code](../src/opticslab/axial.py) · [Transfer calculation](../src/opticslab/response.py)

## What is propagated

All lens groups are in air. The direct branch follows the same finite surfaces and dielectric refraction as the packet scene. The two meridional polarization powers accumulate separately until the exit. Their mean supplies the weight of an unpolarized axial ray. A scalar field represents that power. The field has no polarization rotation, ghost paths, absorption, scatter or coating phase. The approximation is local to the axis. It cannot predict wide-field imagery, arbitrary stops or vector focusing at high NA.

The incident disk coordinate h lies on the first vertex plane. For an axial point at distance u the irradiance on the plane scales as (1 + h²/u²)⁻². The cumulative incident power is proportional to h²/(1 + h²/u²). Its limit for collimated light is h². Truncate the outgoing fan at the requested collection NA. Interpolate the boundary ray relative to its neighbour's reference sphere so an aberration-free sphere stays aberration-free.

For a signed intercept x at the last vertex and slope s, the spot at distance b is x + bs. For q equal to minus the outgoing transverse direction cosine, the tangent-wave optical path at the axis is W(b) = W(0) + b(√(1−q²) − 1). Subtract the on-axis optical path while tracing. At any b the derivative dW/dq equals x + bs. The two automatic focus choices minimize either the mean squared spot radius or the variance of W. Each objective is a quadratic in b. Remove piston separately by band in the latter objective. Sum quadratics using transmitted spectral power before minimizing.

For a finite exit disk the detector sees a changing solid angle. Reconstruct the field in a plane e after the last vertex. Let ρ = x + es, z = b − e and v = ρ/√(z² + ρ²). The path relative to the axis for the Fourier calculation is

    L(v) = W(e) − qρ + √(z² + ρ²) − z

Use the stable expression ρ²/(√(z² + ρ²) + z) for the final difference. The transverse phase term about the detector centre is linear to first order in displacement with direction cosine v. The amplitude squared is the incident irradiance times Fresnel power times d(h²)/d(v²). This convention conserves integrated scalar image power. The local frequency cutoff is 2 max(v)/λ. A clear angular reference has a specified NA and no finite exit surface.

The method assumes regular ray maps and propagation distances large compared with the wavelength. It rejects folds, loss of a direct path, subwavelength exit radii and distances below one wavelength. These guards do not establish accuracy for every geometry. The field reconstructed at e omits diffraction inside the train and up to e. Place the reconstruction close to the physical exit. Compare with [angular spectrum propagation](../src/opticslab/wave.py) from the same plane when operating far from focus.

## What is measured

The intensity point-spread function (PSF) describes a point imaged through this pupil. The optical transfer function (OTF) is its Fourier transform normalized to one at zero frequency. This on-axis model has a real, even OTF. Its magnitude is the modulation transfer function (MTF). Negative OTF means a sinusoid inverts. A rectangular integrating slit of image width w contributes sinc(fw), where sinc(t) = sin(πt)/(πt). No spatial sampling or electronic noise is modeled.

For equal-width, unit-contrast bars, an odd harmonic m of a fundamental f contributes

    (4/π) × (−1)^((m−1)/2) × OTF(mf) × sinc(mfw) × cos(2πmfx)/m

The series terminates at the optical cutoff. A half-period translation reverses the modulated term. The peak over phase gives Michelson contrast, and the sum at x = 0 gives the signed centre contrast. These can differ, particularly near a reversal. See [Coltman, JOSA 44 (1954)](https://opg.optica.org/josa/abstract.cfm?uri=josa-44-6-468) and the [MITRE analysis of harmonic conversion](https://www.mitre.org/sites/default/files/pdf/nill_conversion.pdf). Incoherent spectra combine by detected power before taking any magnitude.

The scalar transform uses cell-centred rows and twice the pupil width in the scan dimension. Parseval's identity integrates away the orthogonal dimension to obtain a line spread. The OTF at each requested frequency is its signed cosine moment. Summing the complex pupil columns and transforming once gives an oversampled PSF cut for the width. The output spans the common radial window at eight points per shortest transmitted intensity period. At least one target period must fit in the Fourier window, and the largest estimated pupil phase step must stay below 0.4 cycles. Repeat on a finer grid to check remaining sampling error.

## Independent numerical controls

The [benchmark](lens_imaging.py) exercises the following checks on version 0.12.0. Bounds in the script concern numerical implementation only.

| Control | Result |
|---|---:|
| Analytic disk-overlap OTF over 1,001 frequencies, 1,024 samples | Maximum absolute error 2.70 × 10⁻⁵ |
| Circular FWHM in units of λ/NA | 0.51453 versus 0.51450 |
| Explicit spatial convolution of equal bars, 0.079 cutoff | Absolute contrast difference 8.98 × 10⁻⁶ |
| Same singlet through angular spectrum propagation at −0.45, 0 and +0.45 mm | Maximum OTF difference 0.000493 over 21 points |
| Seven surfaces, first five odd harmonics versus direct shifted-pupil integration, 2,304 samples | Maximum OTF difference 7.70 × 10⁻⁶ |
| Seven surfaces, numerical path derivative versus ray intercept | Maximum difference 1.09 × 10⁻⁷ mm |

The singlet check uses the [existing exit pupil](../examples/studies/exit_pupil.json), a 512 × 512 detector, 1.5 µm pitch and the same reconstruction plane in both methods. In the three detector planes the projected cutoffs are 120.94, 104.57 and 92.11 cycles/mm. Freezing the angular support to the traced ray directions produced errors up to 0.056 in this check. The finite-plane calculation removes most of that discrepancy.

The shifted-pupil integral evaluates the real product of the pupil and the conjugate of its translated copy over their common support. Gauss–Legendre quadrature uses 128 and 192 nodes per dimension. The absolute change at 2,304 samples is below 1.2 × 10⁻⁷. The corresponding seven-surface square-wave contrasts at 576, 1,152 and 2,304 samples are 0.03316, 0.03315 and 0.03314.

[Tests](../tests/test_lens_imaging.py) also use a plano-hyperboloid with exit radius of curvature −f(n−1) and conic constant −n². The optical path through the glass and on to f is constant. Both focus criteria recover 25 mm for this fixture, including a rotated frame. [Lean checks](../formal/README.md) cover the corresponding algebra.
