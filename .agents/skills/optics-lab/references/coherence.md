# Partial spatial coherence

Use `schema coherence` for a scalar field E = Σ aᵢ Uᵢ at one in-medium wavelength. The JSON interface accepts 2 to 64 fields on a common rectangular array with square sampling pitch. Each element of `fields` contains `field_real` and optional `field_imag`. Retain the absolute relative amplitude of each field.

Supply the real and optional imaginary matrices of Cᵢⱼ = ⟨aᵢ conj(aⱼ)⟩ in field order. Include the mean contribution in this second moment. Diagonal terms weight field powers. A diagonal matrix describes incoherent addition. A rank-one matrix aa† describes a coherent superposition. Hermitian symmetry and positive semidefiniteness are required. The implementation factors C = BB†, propagates each column combination of fields and adds their intensities. It retains modal power differences.

Choose exactly one plane.

- `distance_mm` uses angular-spectrum propagation. The intensity is cropped to the input window, with the original pitch. Compare `window_norm2` with `output_norm2` on the full padded domain. Check periodic wraparound and evanescent decay as in the [wave guide](waves.md).
- `focal_mm` uses a paraxial lens and padding at least 2. Read the full centered intensity with `pitch_yx_um`. The sum equals `input_norm2` up to rounding. These discrete intensities carry relative units. Absolute detector irradiance requires calibration and pixel-area scaling.

In `examples/coherence.json` two equal pinholes have correlation 0.6. A row ranges from 0.025 to 0.100, giving visibility (max − min)/(max + min) = 0.6. Set both off-diagonal entries to zero for a flat row and to one for perfect fringes. Complex correlations shift the fringes. Use a sufficiently fine grid to capture the extrema. A dark field has undefined visibility.

The calculation holds at one frequency. It does not infer a coherence matrix from intensity, synthesize temporal dynamics or propagate vector polarization.
