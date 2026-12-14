# Coherent optical paths

Use `schema wave_scene` for one monochromatic scalar field split across a centered network of optical elements. For finite volumes, physical surface intersections and polarization use [scene3d](scene3d.md). These solvers have different optical assumptions.

## First control

Run `examples/wave_scene.json`. Its two ideal 50/50 splitters form a Mach–Zehnder interferometer in the x,z plane. The two arms have equal geometric length. Sweep the phase element's `delay_nm` through 0, 125, 250 and 500 at 500 nm wavelength. Detector A should receive 0, 0.5, 1 and 0 W. B receives the complement. This delay is extra optical path, in nm.

## Layout and field

- Enter a square complex field, its pitch in µm and positive power in W. Values set relative amplitude and phase. The code normalizes the entire incident squared norm to that power. The source normal is the initial direction.
- The closest downstream **center** on each optical axis defines the next port. Center tolerance is 10⁻⁸ mm. Unconnected elements, missing outputs, cycles and incompatible axes are rejected. Only splitters can accept two input directions. Off-axis obstructions are outside this model.
- Local x is the user axis projected perpendicular to the normal. Local y is normal × x. Set x explicitly for reproducible map orientation under rotations. Reflections transport both transverse axes. Detector and recombination grids can differ by axis swaps or reversals. Even periodic grids wrap at the negative edge.
- `mirror` gives a scalar sign reversal. A lossless `splitter` with reflectance R multiplies the reflected field by i√R and the straight field by √(1−R). Both panels must cover the projected square. The fields meeting on each outgoing path are summed before propagation.
- `phase` adds a uniform delay and optionally a matching `delay_map_nm` in its local [y,x] frame. A `stop` passes a central disk. A [lens](lenses.md) uses a thin phase approximation. These three elements and detectors require normal incidence.
- Give every detector the same square grid and pitch as the source. Full width in mm is samples × pitch_um / 1000. Output complex samples use √W per sample. Divide squared magnitudes by pixel area in m² for the reported irradiance. Read `legs` for geometric distances and individual segment powers. A photon can traverse many segments.

## Limits

Free space uses the [angular spectrum](waves.md) on the same periodic grid throughout. Enter explicit zero margins. Refine both pitch and extent, especially near hard stops. A pitch at least one wavelength keeps all sampled modes propagating. This does not certify resolution. The code checks neighboring lens and delay samples for phase jumps above π. Complex source sampling remains the caller's responsibility.

Check `ledger_residual_w` against incident power, detector sums and `blocked_w`. This is a paraxial, discrete squared-amplitude convention. Do not interpret it as exact electromagnetic flux at high numerical aperture. This solver has no cavity feedback, depolarization, scattering medium or interference between different wavelengths.

For a thick lens before the wave network, or a downstream packet stage, see [hybrid transport](hybrid.md). Include rejected pupil power in the energy balance.
