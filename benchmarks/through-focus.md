# Finite illumination and grating contrast

```sh
uv run --locked optics-lab run examples/lens_imaging.json --out runs/finite-source
uv run --locked python benchmarks/through_focus.py
```

[Axial imaging](lens-imaging.md) gives the incoherent response to a sinusoid and to equal-width bars. Adding an optional `bar_source` to [the same request](../examples/lens_imaging.json) evaluates a transmissive binary amplitude grating under a finite angular source. The existing `contrast`, PSF, focus and full-bundle power outputs are retained. The new `illuminated_bars` array of contrasts is normalized to an otherwise identical clear mask. Its values describe this object and illumination.

## Model

For wavelength λ in mm, grating frequency f in cycles/mm and source direction s, order m samples the complex pupil at s + (m λ f, 0). The Fourier coefficients of the centred, unit-height amplitude grating are a₀ = 1/2 and aₘ = sin(πm/2)/(πm). The intensity at x in mm is proportional to

    mean over s of |Σₘ aₘ P(s + (m λ f, 0)) exp(2π i m f x)|².

See [Yamazoe, Mochi and Goldberg, equations 2–4](https://www.osti.gov/servlets/purl/1170607#page=4) for the shifted-pupil source integral and [the analysis of periodic objects under defocus](https://www.mdpi.com/1424-8220/24/21/6885). The [implementation](../src/opticslab/grating.py) keeps every order through the pupil edge. Distinct source directions add in intensity. An FFT of length greater than four times the highest possible order avoids overlap in the intensity harmonics. Source symmetry allows a cosine expansion. Its even harmonics can be nonzero.

The disk radius equals `sigma` times the projected angular pupil radius of each band and plane. A ratio of zero selects an axial plane wave. A ratio of one fills the pupil with a uniform source disk. A filled finite source can still give different contrasts from spatially incoherent emission. The comparison assumes the same fractional illumination across the spectral bands and small changes in focus.

The full-pupil spectral weights already include transmitted and collected power. Multiply each by the ratio of mean squared pupil amplitude on the source disk to its mean over the full disk. Normalize these products to get the spectral weights of the blank. Combine the intensity coefficients with these weights and multiply harmonic j by sinc(j f w) for a slit of image width w. The returned cosine coefficients reconstruct intensity relative to the blank. Values above unity at an individual image point are possible. The mean is the first entry. The signed centre comparison uses the intensities at x = 0 and x = 1/(2f). A dense search followed by local refinement estimates both intensity extrema.

The model assumes smooth coaxial lenses, paraxial image invariance over the test region, scalar fields and an ideal binary amplitude mask. It excludes finite chart boundaries, imperfect transmittance, scatter, polar reconstruction, a measured lamp profile, detector sampling and noise. The reported collection fractions continue to describe the point-source reference. A change in the source disk alone gives no absolute brightness prediction.

## Independent numerical controls

With coherent axial illumination and only orders 0 and ±1 transmitted, the field has the form d + 2 b exp(iϕ) cos(2π f x). At a relative phase of π/2 the centre difference vanishes. The second harmonic survives. [Two Lean identities](../src/opticslab/proofs/Optics.lean) check this expansion and the centre difference. The [tests](../tests/test_grating.py) check actual intensities, slit averaging, cutoff, spectral addition, phase reversal and the incoherent reference.

The [benchmark](through_focus.py) integrates three orders directly at 41 spatial phases using 16 radial Gauss nodes in squared radius and 64 azimuths. A 780 nm clear pupil of NA 0.0975, source ratio 0.2 and 60 cycles/mm keep ±1 inside and ±3 outside for every source point. The direct calculation evaluates exact longitudinal phase at 0, 0.18, 0.35 and 0.55 mm. A second check uses a filled disk. Only interference between the zero order and the two first orders contributes to the first cosine in this binary grating. The overlap integral therefore gives the signed incoherent OTF multiplied by 2/π before slit averaging. This check spans five frequencies at three planes.

| Directions per quadrant | Max intensity error relative to blank | Max OTF error from first cosine |
|---:|---:|---:|
| 1,024 | 0.000623 | 0.001374 |
| 4,096 | 0.0000356 | 0.000690 |
| 16,384 | 0.0000126 | 0.000162 |

The implementation samples one quadrant with an equal-area spiral and reflects it. Defocus, an abrupt order cutoff or rapid pupil phase variation may require many directions. Refine both `samples` and `bar_source.samples` independently.

## Star target through focus

[Frye-Arndt et al., Optics Express 34 (2026), section 4, Figure 3e](https://elib.dlr.de/222510/1/Frye-Arndt_Focus_2026.pdf#page=7), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The [selected measurements](star-profiles.json) were digitized, averaged across positive and negative object displacements, and rounded to 0.01. The paper describes approximately 10 µm scan steps. The positions and colours on the printed map have finite resolution. These six profiles share one instrument and its systematic errors.

The optional [extraction script](read_star.py) checks the source PDF digest, reads the underlying tiles and colour scale and uses the vector tick positions. It accepts a local copy of the cited paper. Run the following to reproduce the profile file.

```sh
uv run --locked --with pymupdf python benchmarks/read_star.py paper.pdf > reproduced.json
cmp benchmarks/star-profiles.json reproduced.json
```

Use the [same object-space assumptions](optical-core.md#star-target) as for Figure 2d. The source disk alternatives were explored after viewing the map. A supposed radius ratio of 0.2 is a sensitivity test. There is no independent measurement of the angular intensity distribution. Compute the first three-point-smoothed minimum followed by a contrast gain greater than 0.03 in the next 0.1 mm. Apply the same rule to the measurements and the simulation.

| Frequency in cycles/mm | Observed first minimum, mm | Incoherent, mm | Disk ratio 0.2, mm |
|---:|---:|---:|---:|
| 40 | 0.43 | 0.19 | 0.39 |
| 45 | 0.34 | 0.18 | 0.32 |
| 50 | 0.29 | 0.16 | 0.26 |
| 55 | 0.23 | 0.15 | 0.22 |
| 60 | 0.20 | 0.14 | 0.18 |
| 65 | 0.17 | 0.14 | 0.16 |

| Assumption | Minimum position RMSE, mm | Absolute contrast RMSE | Off-focus RMSE after separate in-focus scaling |
|---|---:|---:|---:|
| Incoherent | 0.136 | 0.191 | 0.196 |
| Disk ratio 0.2 | 0.024 | 0.213 | 0.104 |
| Disk ratio 1 | 0.136 | 0.191 | 0.190 |

The unscaled RMSE covers 61 positions per frequency. The small disk brings the minima closer yet overestimates near-focus contrast. The last column uses a separate empirical gain at each frequency. Interpolate the in-focus readings of Figure 2d, divide by the predicted in-focus contrast and apply that ratio at the 60 nonzero offsets in Figure 3e. This calibration assumes a fixed multiplicative loss through focus. It does not isolate a physical cause. A dip in measured Michelson contrast alone does not determine the phase.

## Full-collection sensitivity of the historical objective

```sh
uv run --locked python benchmarks/source_scan.py --workers 3
```

This [additional study](source_scan.py) preserves the [nominal BBC comparison](optical-core.md#seven-surface-objective) as the incoherent baseline. It asks whether angular source extent could affect the discrepancy while collecting the entire transmitted pupil. The illumination in this model is a centred uniform disk applied to a transmissive grating. The historical radiance distribution is unknown.

At the nominal minimum RMS plane the incoherent model gives 3.31% contrast at 11.111 cycles/mm. Holding the glass and detector fixed, a disk with σ = 0.1 gives about 80.8%, σ = 0.125 gives 69.2% and σ = 0.2 gives 18.6%. These hypothetical settings, evaluated with 1,152 pupil samples and 4,096 source directions per quadrant, illustrate sensitivity to the measurement arrangement.

The exploratory search uses the same outer frequencies, real indices, blue proxy, slit widths and contrast scales as the earlier [aperture scan](optical-core.md#can-the-rest-of-the-curve-explain-71). The detector collects the full pupil. A pilot over ±0.4 mm placed a nominal optimum at the scan boundary. The expanded search uses 65 detector offsets from −0.8 to +0.8 mm about minimum path variance and 41 values of σ from 0 to 1. This gives 31,980 candidates, initially at 256 directions per quadrant. Per glass model, retain the best 24 distinct (offset, σ) pairs, then 8 and then 3, with all six combinations of slit and scale re-evaluated. Increase the direction count to 1,024, 4,096 and 16,384 respectively. No interior frequency enters selection.

| Glass model | σ | Offset, mm | Slit, µm | Scale | Outer RMSE | Middle RMSE | Prediction at 11.111 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Nominal | 0.650 | +0.550 | 20 | 0.95 | 0.0329 | 0.1086 | 0.5483 |
| Blue proxy | 0.700 | +0.375 | 20 | 0.95 | 0.0350 | 0.1269 | 0.5246 |

Both rows use the largest slit width and lower of the two assumed scales. The finalists change by less than 6 × 10⁻⁷ in contrast when doubling the pupil resolution at the same angular quadrature. The preferred blue candidate changes during source refinement. A coarse shortlist can exclude alternatives. These values describe a finite grid and one curve. The central 71% remains unexplained. A measured angular distribution, aperture, spectral prescription, detector response and focus would be needed to establish a physical explanation.
