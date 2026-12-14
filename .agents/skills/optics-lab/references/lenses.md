# Rotational lenses and cemented groups

Run `examples/assemblies/doublet.json` with `scene3d`. Use a single `lens` with N ordered faces and N−1 real positive indices for the regions between them. The two exterior regions are air. A shared face is one interface between its actual neighboring indices. Use index 1 for an internal air gap. Separate groups can use separate orientations.

Specify the center and normal as the local origin and +z axis. The clear radius and axial vertex positions are in mm. Each face has the following axial coordinate at radius r, with q = r².

    z(q) = z_mm + c q / (1 + sqrt(1 − (1 + K)c²q)) + A4 q² + A6 q³ + A8 q⁴

Here c is signed `curvature_per_mm`, K is `conic`, and the polynomial keys are `a4_per_mm3`, `a6_per_mm5` and `a8_per_mm7`. Positive curvature puts the center of the vertex curvature toward +z. Set c = 0 for a planar base, K = 0 for a spherical base and K = −1 for a paraboloid. Omitted coefficients default to zero.

- Use the axial vertex order even when launching from the back. Film stacks on each face are ordered from lower to higher z and reversed automatically on backward incidence. A face can instead have `rough_alpha`. There is no bulk attenuation or emission in these lens regions.
- Faces must be planar, convex or concave with no curvature reversal across the aperture. The solver bounds each curvature contribution and profile separation over 256 radial annuli. It rejects uncertain bounds, overlaps and vertical tangents. The surrounding oriented box is conservative for layout checks.
- In `scene3d` the solver tests both sides of any residual extremum and brackets crossings. The cylindrical rim absorbs intercepted paths in `barrel_absorbed`. The `refracted` route event identifies an internal face transmission. `entered` and `exited` identify outer transmissions. Check `geometry_unresolved` and `event_limit` before using spot sizes.
- In `wave_scene` smooth bare profiles specify a scalar thin phase plate at the local origin. Extra path is the sum of (index − 1) × local thickness along z. The circular aperture truncates the field. This neglects Fresnel losses, internal reflections, lateral ray displacement and propagation within the lens. Verify paraxial validity and sampling.

A small input disk and paraxial transfer matrices provide a focus check. Repeat at larger pupil sizes before estimating aberrations. Geometric concentration in a tiny detector is not a diffraction-limited prediction.
