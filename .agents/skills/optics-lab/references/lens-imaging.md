# Axial lens imaging

Use `lens_imaging` for the local incoherent image of an on-axis point or grating. Start with `examples/lens_imaging.json`. Use [wave focus](wave-focus.md) for a paraxial, zone-coated pupil or [hybrid transport](hybrid.md) for a field plane in a larger scene.

## Define the instrument

- For a clear reference use `"pupil":{"kind":"circular","na":0.2}`. Offsets are measured in mm from perfect focus. At 532 nm expect about 1.369 µm FWHM and 752 cycles/mm cutoff.
- For `kind: traced`, supply ordered, coaxial, smooth bare [lens groups](lenses.md) in air. Each group has a separate barrel. The positive `object_mm` is measured backwards from the first vertex. Omit it for collimated incidence. `radius_mm` is the illuminated radius at that vertex plane. Leave margin for the sag and the incident cone.
- Use `focus` equal to a distance in mm after the last vertex, `minimum_rms` for the smallest geometric spot or `minimum_opd` for the smallest RMS tangent-wave error. Add signed `offsets_mm` to that single plane for all bands. To compare apertures **at fixed focus**, reuse the original numeric `focus_from_last_mm`.
- By default the field is reconstructed just beyond the last surface. To compare with an explicit ray pupil set `exit_plane_mm` to the same axial location relative to the final vertex. Place it before any caustic. Moving the plane through free space using rays omits diffraction over that extra distance.
- Each band supplies `wavelength_nm` and a relative incident weight including bandwidth and detector sensitivity. Optional `indices` replace the complete index list of each named group at that wavelength. Fixed indices do not model dispersion.
- `collection_na` cuts the transmitted ray cone in air. `slit_um` is the full width of a 1D integrating slit referred to the image plane. Divide a physical slit by the intervening absolute magnification. `cycles_per_mm` counts bright-dark pairs per **image** mm. A 45 µm bar and 45 µm gap give 11.111 cycles/mm.

## Report the result

Check `direct_fraction` before collection and `collected_fraction` after collection. Both are relative to the entrance disk. A slit averages irradiance in this normalized transfer calculation. It supplies no calibrated photon budget.

A plane reports optical PSF density in mm⁻² at radii starting from zero, separated by `step_um`. A ring can peak off axis, in which case `fwhm_um` is null. The on-axis ratio uses a flat phase with matching amplitude. Compare `cutoff_per_mm` in each plane. A finite exit disk subtends different angles as focus changes.

- Use `detected_mtf` for sinusoidal modulation and `detected_otf` for its sign. Negative means inversion. Optical values precede the slit.
- Use `square_ctf` for the peak-to-trough Michelson contrast of equal-width bright and dark bars. `signed_bar_center` compares the nominal centres. Extrema can move. Combine signed harmonics and band responses before taking magnitudes.
- Repeat with twice the even `samples` and compare the same planes. The window must span one pattern period. A phase step at or above 0.4 cycles per pupil sample is rejected. For the numerical controls run `uv run --locked python benchmarks/lens_imaging.py`.

This model uses direct transmission and a local scalar approximation near the axis. It omits vector focusing, ghosts, off-axis aberrations, detector sampling and noise. A clipped or folded bundle is an error. For published comparisons read [optical validation](optical-validation.md).
