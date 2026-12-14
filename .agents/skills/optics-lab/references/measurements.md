# Comparison with measurements

Use `examples/measurement_check.json` for dimensional drift and `examples/studies/silica.json` for an independent laboratory comparison. Supply a [reference assembly](mechanics.md) and a single observable.

| Observable | Target | Units |
|---|---|---|
| index_change | Monochromatic block, sphere or lens region selected by zero-based index | Change in real index from reference |
| length_change_ppm | Component with size_mm, dimension selected by zero-based index | 10⁶ × (L − L₀)/L₀ |
| tip_mm | Cantilever mount | Signed displacement along the load direction in mm |
| detector_w | Optical detector | Total incident W after tracing the deformed assembly |

Include the dataset citation, source, license or redistribution restrictions, calibration method and uncertainty description. Optional SHA-256 records the document used. Verify the source separately. The offline solver checks the digest syntax only. Preserve units, sign, reference temperature and sample identity. Separate fitted tables from raw measurements. Use the original measurement conditions.

For each labeled reading give `state`, `measured`, `split` and optional positive `standard_uncertainty` in the same units. Only rows marked `held_out` (default) enter bias, RMSE and worst absolute residual. Mark fitted points `calibration`. Fit externally before comparing and never retune against the test rows. Check dataset independence separately.

Residual is predicted minus measured. The optional ratio divides it by the supplied observation uncertainty alone. It omits calibration errors, model bias and packet noise. Leave uncertainty absent if unknown. Choose `max_abs_error` before testing when a specification exists. Otherwise `within_limit` is null. A passing numerical regression can still reproduce a large discrepancy with measurement. See [verification](verification.md).
