# Coupling rays and fields

## Centered lens to wave

Start with `examples/studies/exit_pupil.json`. Replace the complex field of a [wave source](wave-scene.md) with a smooth bare [lens](lenses.md), `grid_size`, incident disk `radius_mm` and `radial_samples`. Illuminate along the lens axis from air with a collimated uniform disk. Place the source center on the **exit reference plane** after the last face and before focus. The lens belongs to the source. Do not duplicate it as a thin phase mask.

Meridional rays cross each face once. Optical path relative to the axis supplies the phase. The radial area ratio d(r_in²)/d(r_out²) and mean transmitted power for s and p supply scalar intensity. The sampled field is normalized to this direct power. Check `ray_pupil.edge_opd_mm`, exit radius, largest sine and `direct_fraction`. Account for `pupil_rejected_w` separately. It includes reflections outside the direct branch. Ghost paths do not interfere here.

Test a plane plate at n=1.5 for zero relative delay and 0.9216 direct fraction. Refine both radial sampling and the transverse grid with a clear margin. The solver rejects detected folds, clipped rays, TIR and undersampled marginal phase slopes. Finite samples cannot certify absence of folds between rays. Limit use to scalar, small-angle focusing.

## Wave to packets

Start with `examples/hybrid.json`. Place a wave detector at a plane where you can discard mutual phase. Give its name as `port`. Supply a [3D stage](scene3d.md) under `rays` with the same wavelength, no operation field, no beams and no emitting elements. Use one world frame. The receiving plane keeps its local transverse axes. Packets travel along the incoming leg, even on a reversed detector. Wave components are absent from downstream geometry.

By default the angular distribution comes from the full FFT. A phase ramp of one cycle in 20 µm at 500 nm gives a direction cosine of 0.025. For spatially varying slopes set an even `window` ≥4 whose half width divides the grid. Periodic sine windows overlap by half and their squared weights sum to one. Each packet samples a window and direction from its Fourier power, then a point from that window's intensity. Position and direction are independent within one window. Narrow windows smear angles. Compare several widths and pitches before trusting a prediction.

Check `angular`, `handoff_w`, `other_wave_ports`, `wave_blocked` and the total ledger. Handoff is internal power. Never add it to the final detector sum. No phase or input polarization survives. Packets launch unpolarized. Downstream scatter cannot feed the wave network. Keep interference and diffraction upstream of the conversion.
