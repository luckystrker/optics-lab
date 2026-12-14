# Optical core validation

```sh
uv run --locked optics-lab run examples/optical_validation.json --out runs/core
echo '{"operation":"optical_validation","refine":true}' | uv run --locked optics-lab run - --out runs/core-fine
uv run --locked python benchmarks/optical_core.py
```

[Versioned observations](../src/opticslab/validation/references.json) accompany the wheel. The bundle records source URLs, PDF SHA-256 values, units and rights. Original PDFs are separate. The result includes a digest of the installed reference file. The nominal optical inputs are fixed. Neither pass limits for physical instruments nor per-reading uncertainties are inferred. Residuals are prediction minus observation. Absolute differences in a fraction are multiplied by 100 to express percentage points.

| Observations | Quantity | v0.12.0 refined result | Scope |
|---|---|---|---|
| 12 glass angles | Absolute reflectance RMSE | 0.1142 percentage points | Digitized curve after one-point index calibration |
| 4 unambiguous off-axis maxima | Position RMSE | 0.0812 mm | Central peak supplies the origin |
| 6 broad minima | Position RMSE | 0.7758 mm | Single-slit envelope of the same experiment |
| Seven-surface lens | Square-wave modulation | 0.0302 geometric and 0.0331 wave versus 0.71 measured | Substantial unresolved discrepancy |
| Four measured spot widths | FWHM RMSE | 0.245 µm | Clear pupil at constant cutoff |
| Sixteen MTF samples | Absolute RMSE | 0.0816 | Same point images as the widths |
| Eleven star-target samples | Michelson contrast RMSE | 0.1320 | Clear pupil and an integrating pixel |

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

The refined finite-conjugate geometric prediction is 3.02%. The diagnostic geometric scan over ±1.5 mm in steps of 0.1 mm peaks near 35.3%. No scan setting replaces the baseline. A collimated source gives about 89.7% and describes a different experiment.

### Wave and instrument controls

The [1953 measurement method](https://downloads.bbc.co.uk/rd/pubs/reports/1953-20.pdf#page=9) used equal-width bars, a microscope and a scanning slit. The [axial imaging calculation](lens-imaging.md) uses 446 nm as a proxy. The original paper gives this centre wavelength for the recording application. Its blue test spectrum is unknown. The nominal reconstruction retains the Table 2 real indices, accepts the full direct bundle and uses an infinitesimal slit. It assumes an incoherent target and a locally shift-invariant image.

At 11.111 cycles/mm the refined scalar wave prediction is 3.31% versus 71% observed. Numerical refinement from 576 to 1,152 pupil samples changes the answer by 0.0014 percentage points. The very low fundamental and nonzero odd harmonics matter here. A signed centre response and the maximum contrast over phase can even have opposite signs. The refined result keeps `bench` and `residual` for the original geometric model. Use `wave.full_aperture` for the scalar result.

| Diagnostic at 7:1 | Plane after final vertex, mm | Collected / incident | Square contrast | Curve RMSE |
|---|---:|---:|---:|---:|
| Full acceptance, minimum spot RMS | 96.791 | 0.748 | 0.033 | 0.423 |
| Full acceptance, minimum path variance | 97.016 | 0.748 | 0.132 | 0.411 |
| NA 0.15, original plane | 96.791 | 0.353 | 0.347 | 0.392 |
| NA 0.15, minimum spot RMS | 97.303 | 0.353 | 0.674 | 0.148 |
| NA 0.15, minimum path variance | 97.448 | 0.353 | 0.657 | 0.057 |

The curve error uses ten approximate readings from Figure 12 at 2 through 20 cycles/mm. They share the original measurement and its systematic errors. On the 2,984 × 2,363 scan, horizontal limits are about 579 and 2,956 pixels. Local zero and unit levels vary across the page, from roughly 2,209 and 1,031 pixels on the left to 2,203 and 1,026 on the right. Values are rounded to hundredths. The textual 71% is retained separately.

The collection limits are hypothetical. The [revised BBC bench of 1954](https://downloads.bbc.co.uk/rd/pubs/reports/1954-34.pdf#page=13) describes an objective with NA 0.30. This would pass the full modeled cone of about 0.219. It does not specify the earlier instrument. Slit widths of 5, 10 and 20 µm are sensitivities at the image plane. A dispersion sensitivity uses Table 1 values for the front crown and flint, linearly interpolated in inverse squared wavelength between the assumed [H and F lines](https://grundpraktikum.physik.uni-saarland.de/gpalt/Anleitungen/Ergaenzungen/Versuche/Photometrische%20Analyse%20und%20Franck-Hertz/SpectraLab_Handbook.pdf#page=29). For the rear meniscus and positive lens, the fractional changes of n−1 follow the flint and crown respectively. These assumed materials give 28.3% at refocused full acceptance. The collimated wave control gives 89.5%.

### Can the rest of the curve explain 71%?

```sh
uv run --locked python benchmarks/objective_scan.py --workers 3
```

This optional [inverse study](objective_scan.py) is separate from the fixed validation protocol. It selects parameters using only 2, 4, 6, 16, 18 and 20 cycles/mm. The sweep has two index models, 25 acceptance settings, 33 planes, three slit widths and two contrast scales. That gives 9,900 combinations. The plane offsets run from −0.4 to +0.4 mm relative to minimum path variance. The 0.95 scale approximates the low-frequency intercept of Figure 12. The other scale is unity. The script re-evaluates the selected rows on a finer numerical grid.

| Index assumption and acceptance | Outer RMSE | Middle RMSE at 8, 10, 12 and 14 | Prediction at 11.111 |
|---|---:|---:|---:|
| Nominal, full | 0.243 | 0.599 | 0.033 |
| Nominal, variable | 0.033 | 0.076 | 0.592 |
| Blue proxy, full | 0.111 | 0.356 | 0.274 |
| Blue proxy, variable | 0.033 | 0.112 | 0.549 |

The best variable-acceptance rows have almost identical outer errors and different central predictions. Among rows within 0.01 absolute RMSE of each respective minimum the central predictions range from 0.484 to 0.648 and 0.470 to 0.617. These are grid sensitivities. The endpoints have no statistical coverage guarantee. The middle of this same curve provides an interpolation check only. The focus, spectrum, glass prescription, illumination, entrance pupil, microscope acceptance and slit response would need independent characterization to attribute the discrepancy.

## Point images and MTF

[Seong et al., Nature Communications 17, 7908 (2026)](https://www.nature.com/articles/s41467-026-74547-2) report focal widths at four wavelengths. [Supplementary Figure 17c](https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-026-74547-2/MediaObjects/41467_2026_74547_MOESM1_ESM.pdf#page=20) gives measured MTF traces derived from the same PSFs. Only numerical facts are included. The [source article license](https://creativecommons.org/licenses/by-nc-nd/4.0/) is separate from the code license.

For the reference, use the design NA of 0.20 at 532 nm and scale NA with wavelength to maintain the reported constant cutoff of about 752 cycles/mm. The modeled FWHM is 1.369 µm. Measured values at 320, 450, 532 and 635 nm are 1.482, 1.516, 1.455 and 1.813 µm. The UV sample differs from the visible sample. For each trace, read the solid curve at 0.2, 0.4, 0.6 and 0.8 of cutoff to about two decimal places. Absolute errors grow at the red end. This compares a uniform circular pupil with real devices. It excludes nanostructure physics, manufacturing variation and imaging-train aberrations.

## Star target

[Frye-Arndt et al., Optics Express 34 (2026)](https://elib.dlr.de/222510/1/Frye-Arndt_Focus_2026.pdf#page=5), section 3 and Figures 2d and 5b, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Use the nearest vertices on the incoherently illuminated trace at 10 cycles/mm intervals up to 110. Use the textual 0.420 at 100 cycles/mm. The graph abscissa in PDF points is approximately 317.255 to 481.478 for 0 to 250 cycles/mm. The ordinate runs from 281.968 to 145.583 for contrast 0 to 1. Rounding to 0.001 describes the extraction, with no inference about the instrument precision. The target cuts off around 115 cycles/mm.

The published observable averages maxima and minima of the radial sectors. Use a local equal-bar approximation. The nominal 250 cycles/mm optical cutoff at 780 nm gives NA 0.0975. A 3.45 µm sensor pixel and approximate magnification of 1.56 give an object-space width of 2.21 µm. At 100 cycles/mm the ideal sine MTF is 0.505, the optical square contrast 0.643 and the pixel-averaged square contrast 0.592. The latter exceeds the observed value by 0.172. The ideal reference omits the real lens, target transfer, pixel orientation, sampling and polar reconstruction.

The [finite illumination study](through-focus.md) also checks defocus scans at six frequencies. It records both minimum locations and absolute contrast errors.

## Optional transmission and color check

[Kim et al., NASA/TM-20240007129 (2024), Figures 17–22](https://ntrs.nasa.gov/api/citations/20240007129/downloads/NASA-TM-20240007129FINAL.pdf#page=33) report luminous transmission and chromaticity for six uncoated 33.02 mm fused silica panes. The optional [script](windows.py) takes two original CIE tables as arguments. Both remain external to the software. See the [observer](https://cie.co.at/datatable/cie-1931-colour-matching-functions-2-degree-observer) and [illuminant](https://cie.co.at/datatable/cie-standard-illuminant-d65) metadata and [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/).

```sh
mkdir -p data
curl -fLsS https://files.cie.co.at/Publications-datasets/CIE_xyz_1931_2deg.csv -o data/observer.csv
curl -fLsS https://files.cie.co.at/Publications-datasets/CIE_std_illum_D65.csv -o data/daylight.csv
uv run --locked python benchmarks/windows.py data/observer.csv data/daylight.csv
```

Each table is checked against its SHA-256. Use the CIE 1931 2° observer under D65, 380–800 nm in 5 nm steps, followed by 1 nm steps. For one polarization with single-interface transmission t, summing lossless incoherent round trips gives t/(2−t). Use the two polarizations separately and collect all transmitted beams. The calculation uses the generic Malitson fused silica index at 20 °C, normal incidence and zero bulk loss. It excludes the reported derived index and reflectance as inputs. Luminous transmission is the ratio of filtered to unfiltered Y.

The single pass gives 93.134% and the repeated passes give 93.247%. The reported panes span 93.3–93.4%. RMSE is 0.128 percentage points. Predicted chromaticity is (0.31288, 0.32920) with x and y RMSE of 0.000085 and 0.000130. The six panes share a measurement setup and the published readings are rounded. The spread does not establish a general uncertainty bound.
