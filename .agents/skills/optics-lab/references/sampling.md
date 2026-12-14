# Focus and photometry

## Focus

Distances and pupil diameter use mm, focus uses diopters and frequency uses cycles per milliradian. Include 1000/distance_mm in the focus grid as an analytic control. Include zero frequency to check MTF normalization.

```json
{"operation":"focus","distance_mm":250,"pupil_mm":3,"focus_dpt":[3,4,5],"cycles_per_mrad":[0,0.25]}
```

At 4 D the geometric blur radius should be zero. At other settings the ideal uniform disk has RMS radius pupil_mm × |focus_dpt − 1000/distance_mm| / (2√2) mrad. The best sample is limited to the requested grid and ties return the first sample. Verify MTF stability by doubling rings and sectors at fixed pupil, distances and frequencies. Sectors must be divisible by four. The point model omits diffraction, aberrations and human response.

## Spectrum

Use one spectral radiance in W/(m² sr nm) and one observer [x-bar,y-bar,z-bar] triple per wavelength in strictly increasing nm. Record the observer, source of the functions and normalization with the run. Supply a common grid. The solver uses trapezoidal integration and a factor of 683. Check units, wavelength coverage and convergence before reporting absolute Y in cd/m². A relative spectral distribution alone leaves the absolute scale unknown. The repository's example uses synthetic weights for arithmetic only.

With zero stimulus expect Y = 0 and null xy. When the input doubles, XYZ should double and nonzero chromaticity should stay fixed. For sharp features compare against a finer measured grid. Interpolation alone cannot recover unresolved lines.
