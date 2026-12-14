# Coherent coatings

Use `schema coating` for smooth, isotropic, nonmagnetic, plane-parallel films. Angles are measured in the incident medium from the surface normal. Wavelength and physical thickness are in vacuum nm and nm respectively. Each wavelength and angle is independent. The two exterior indices are real positive constants. List layers in propagation order.

## Material inputs

- `{"kind":"constant","n":1.7,"k":0.02}` uses n + i k with exp(−iωt). The field decays as exp(−2π k z / λ) at normal incidence. The power exponent is twice as large.
- `{"kind":"table","wavelength_nm":[450,650],"n":[1.6,1.5],"k":[0.02,0.04]}` is a synthetic example. Supply all three columns. The solver interpolates n and k linearly inside a strictly increasing wavelength grid. It rejects extrapolation. Keep the material source, temperature, uncertainty and preparation method with the run.
- `{"kind":"silica"}` uses the real-index fit for fused silica at 20 °C from Malitson (1965), valid from 210 to 3710 nm. Absorption is set to zero as a model assumption. Use a table for measured losses.

## Controls

1. Run `examples/coating.json`. At 600 nm, 100 nm of n = 1.5 is a quarter wave. The layer index squared matches the product of the exterior indices. Expect R near zero at normal incidence.
2. Repeat with an empty layer list for the bare interface. Compare against `interface`. A zero-thickness layer should leave that result unchanged.
3. For each polarization check R + T + A ≈ 1 and sum(absorption_by_layer) ≈ A. Each layer loss is relative to incident power. Losses near numerical roundoff do not establish absorption.
4. Refine wavelength and angle spacing around fringes. Use measured source weights to average intensities across independent wavelengths. A coarse grid can miss narrow resonances.

The pairs r and t are [real, imaginary] flux-normalized amplitudes at the stack boundaries. Use the same s and p convention as [Jones optics](polarization.md). An evanescent exit has zero outgoing power and no transmitted phase in this representation. Internal evanescent fields are retained. The unpolarized columns average s and p powers. Scattering, wedge, partial coherence and emitted light require separate models.
