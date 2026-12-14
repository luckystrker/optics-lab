# Optical core validation

Run `optics-lab run examples/optical_validation.json --out runs/core` from the checkout. For an installed CLI supply `{"operation":"optical_validation","case":"slits","refine":true}` on stdin. Cases are `all`, `glass`, `slits` and `objective`. No download or private scene is required. The request selects a fixed protocol. To evaluate your own measurements see [measurement checks](measurements.md).

1. Record the version, `data_sha256`, selected case and `refined`. `source.sha256` identifies the original PDF used for transcription. The offline solver hashes only its local reference bundle.
2. Run with both values of `refine`. It quadruples packet count, doubles both slit domain and spatial resolution and doubles ray rings and phase bins for the lens. The focus sensitivity scan uses 128 bins in both runs. Inspect numerical controls separately with `uv run --locked python benchmarks/optical_core.py`.
3. Interpret observed residuals as prediction minus observation. Exclude calibration and ambiguous labels. There is no common accuracy score or acceptance limit across these instruments.
4. For glass, the first point sets a real effective index. Report absolute reflectance differences as fractions or multiply by 100 for percentage points. The one-pixel sensitivity is distinct from experimental uncertainty. The packet z-score compares with the deterministic prediction.
5. For slits, the central maximum sets the origin. Both printed +3 labels are ambiguous. The double-slit maxima use angular spectrum propagation. The far-field envelope minima use single-slit diffraction. Report separate errors in mm.
6. For the objective, `ray_reference` compares with a published calculation. `bench` assumes finite object distance and minimum RMS spot. Compare it with the measured square-wave contrast. The collimated control has a different object distance. Do not select a focus or configuration to minimize discrepancy with the measured value.

Read the [protocol and sources](https://github.com/luckystrker/optics-lab/blob/main/benchmarks/optical-core.md) before attributing an empirical error to a specific kernel or extrapolating it to a new device.
