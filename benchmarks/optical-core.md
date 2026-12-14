# Optical core validation

```sh
uv run --locked optics-lab run examples/optical_validation.json --out runs/core
echo '{"operation":"optical_validation","refine":true}' | uv run --locked optics-lab run - --out runs/core-fine
uv run --locked python benchmarks/optical_core.py
```

[Versioned observations](../src/opticslab/validation/references.json) accompany the wheel. The bundle records source URLs, PDF SHA-256 values, units and rights. Original PDFs are separate. The result includes a digest of the installed reference file. The nominal optical inputs are fixed. Neither pass limits for physical instruments nor per-reading uncertainties are inferred. Residuals are prediction minus observation. Absolute differences in a fraction are multiplied by 100 to express percentage points.

| Observations | Quantity | v0.11.0 refined result | Scope |
|---|---|---|---|
| 12 glass angles | Absolute reflectance RMSE | 0.1142 percentage points | Digitized curve after one-point index calibration |
| 4 unambiguous off-axis maxima | Position RMSE | 0.0812 mm | Central peak supplies the origin |
| 6 broad minima | Position RMSE | 0.7758 mm | Single-slit envelope of the same experiment |
| One square-wave measurement | Geometric modulation | 0.0302 predicted versus 0.71 measured | Substantial unresolved discrepancy |

## Glass reflection

[Hsia and Richmond, 1976, section 5.9 and Figure 5.2](https://nvlpubs.nist.gov/nistpubs/jres/80A/jresv80An2p189_A1b.pdf#page=12) measured specular reflected flux from polished black glass at 632.8 nm. The solid line is measured reflectance. The dashed difference curve was excluded from the input.

To inspect the digitization, render PDF page 12 with PyMuPDF at 3 pixels per point with the page-space clip (99, 24, 451, 280). Read the solid line center at the stored pixel columns. Use zero-based pixel centers measured from the top left. The stored graph top and bottom ordinates vary linearly across the crop to allow for scan tilt. The vertical scale is about 0.000247 of reflected fraction per pixel. The final point lies at the frame boundary. Digitization, curve drawing and instrument errors are not individually known.

Infer a real refractive index in air by solving for mean s,p reflectance at 7.5° only. The result is approximately 1.52495. At 67.5° the model gives 0.147235 and the digitized trace gives 0.149876. Moving only the calibration ordinate by one pixel gives 0.146901–0.147567. This sensitivity range does not account for the difference. We cannot reproduce the paper's stated absolute discrepancy of at most 0.0002 from its plotted reflectance. Raw readings would be needed to distinguish digitization and instrument effects. No later angles were used to adjust the index.

Two additional paths check internal consistency. The empty film stack agrees with the interface kernel within 10⁻¹². A circularly polarized 1 W beam strikes a synthetic absorbing block in `scene3d`. A detector on the specular axis counts reflected packets. The block dimensions and 5000 m⁻¹ extinction suppress rear returns. They do not characterize the measured glass. The benchmark checks the packet estimate against the deterministic fraction within five binomial standard errors, independently of the physical residual.

## Slit positions

[Antti J. Nurminen, Diffraction of Light, Aalto University laboratory report, Zenodo v1](https://doi.org/10.5281/zenodo.18390835), Tables 1–4, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The selected numerical entries were transcribed and units converted. The comparison uses the fourth measurement with nominal width 80 µm, center spacing 500 µm, wavelength 635 nm and propagation distance 950 mm. The fitted dimensions in Table 6 are excluded. Both slit axes are treated as infinitely long under uniform illumination.

The central maximum sets the coordinate origin at 70.89 mm. The 73.29 and 74.42 mm entries both carry order +3 in Table 4. They remain visible as ambiguous entries with the printed order and do not enter the statistics. The four remaining noncentral maxima use the full two-slit angular spectrum field. Sample the local peak around each nominal order with three-point quadratic interpolation. The broad minima in Table 3 are compared with the Fraunhofer envelope of one slit at the same scale. The minima of individual narrow fringes are a different observable.

The numerical check varies domain and pitch separately. A 262.144 mm domain becomes 524.288 mm at 2 µm pitch, then the pitch becomes 1 µm. The largest position changes are about 0.00000053 and 0.0000141 mm. The refined CLI expands the latter domain again to 1048.576 mm. A closed-form first envelope null provides a separate scale check. Actual slit dimensions, illumination, sensor width and manual peak selection remain uncertain. The report is a student experiment with shared systematics across orders.

## Seven-surface objective

[BBC Research Department report T.040, 1953/24](https://downloads.bbc.co.uk/rd/pubs/reports/1953-24.pdf), Tables 2–3, section 2 and Figure 12. The data file contains selected numerical facts. No source figures or article text are distributed.

Table 2 mixes measured and inferred quantities. In particular the authors inferred an internal radius using focal information. LensShape intersects the seven spherical surfaces. The packet kernel follows the direct transmitted branch conditional on transmission with s and p Fresnel power products computed separately. Clearances of 35.6 and 30 mm bound the front and rear groups for the axial bundle. The modeled entrance radius is 35 mm. Every ray must cross the expected faces.

| Quantity | Simulated mm | Table 3 mm |
|---|---:|---:|
| Effective focal length | 147.584 | 147.53 |
| Back focal length | 76.843 | 76.75 |
| Longitudinal aberration at 35 mm | −0.453 | −0.49 |
| Longitudinal aberration at 17.5 mm | −0.259 | −0.21 |

Table 3 is a ray calculation. A separate two-dimensional reference uses analytic line-circle intersections and signed Snell angles for 73 heights at two conjugates. The maximum final-plane coordinate difference was below 4 × 10⁻¹⁴ mm. This comparison checks the tracing code for the same prescription.

The independent photoelectric observation is 71% square-wave modulation in blue light. We use 0.045 mm per element, a 0.090 mm period, a 50% duty cycle and a 7:1 object-to-image size ratio. For a paraxial matrix with equal exterior indices the object distance u satisfies Cu + D = −7. The inferred u is 1127.86 mm ahead of the first vertex. The focus plane minimizes the power-weighted mean squared spot radius. Equal-area rings have a cos⁴ illumination factor for an axial point source and direct Fresnel weights. A ring of radius r projects onto one axis with an arcsine distribution. Folding by period and integrating a sliding bright half-period gives the peak and trough for Michelson contrast. Explicit azimuth sampling cross-checks this calculation.

The refined finite-conjugate prediction is 3.02%. The diagnostic scan over ±1.5 mm in steps of 0.1 mm peaks near 35.3%. No scan setting replaces the baseline. A collimated source gives about 89.7% and describes a different experiment. The photoelectric result remains unexplained. The exact focus, aperture, spectral indices, detector aperture and test-target transfer are unavailable here. The on-axis geometric approximation omits diffraction, ghost paths and field variation. The result cannot certify contrast prediction for this objective or other systems.
