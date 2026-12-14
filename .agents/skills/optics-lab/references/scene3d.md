# Forward power transport in 3D

Use `schema scene3d` for finite optics and detectors in air. Use [scene](scenes.md) for camera-ray RGB and shadows. Run `examples/scene3d.json` for a ball lens, emitting sample, rough reflector and sensor. All geometry is in mm, coefficients in m⁻¹, and power in W in one wavelength band. Set vacuum `wavelength_nm` and supply every index, coating, source and coefficient for that band.

## Layout

- Give every beam, element and route a unique name. The local z direction is `normal`. Specify `x_axis` when orientation matters. The solver projects it perpendicular to z, then sets y = z × x. The default projects the least aligned Cartesian axis, breaking ties in x,y,z order. A sphere only needs its center and radius.
- Sizes are full local dimensions. Panels have zero thickness and respond on both sides. A block uses three dimensions. Every element must be disjoint, including its boundary. Allow gaps comfortably above 10⁻⁸ mm. Source disks and patterns use conservative bounding rectangles for clearance. Emitters inside solids use the bulk emission parameter.
- Order is geometric. A flight ends at the closest surface, an earlier volume event or escape. Tangent contacts without entry and coplanar travel do not trigger an interface. Ambiguous block edges and unresolved grazing crossings are reported separately. Choose ordinary laboratory scales and recenter very large coordinates.
- Start with a pencil beam, one detector on axis and no other elements. The full beam power should arrive. Add one optic at a time. Repeat with the sensor moved off axis and with additional paths or seeds.

## Sources and elements

A beam launches parallel to its normal. Set `radius_mm` for uniform disk illumination or leave it zero for a pencil. The optional `polarization` supplies a complex Jones pair in local x,y. It is normalized independently of beam power. Unpolarized emission samples two orthogonal linear states with equal probability.

To project a partially coherent pattern, embed a complete [coherence](coherence.md) request in `beam.pattern`, including its operation and matching wavelength. Leave the radius at zero. The plane acts as a collimated intensity display with independently specified `power_w` **in the returned window**. Index floor(N/2) lies at the center on each axis. Pixels are point emitters with the computed pitch. The wave calculation ends here. No phase or angular distribution is reconstructed from intensity.

| Kind | Behavior |
|---|---|
| `block`, `sphere` | Smooth Snell and Fresnel interfaces or [rough transmission](rough.md#transmission-through-a-solid) using `rough_alpha`. Set real `n`, optional [film layers](films.md) from exterior to interior on all faces, [bulk coefficients](volume.md), g and isotropic `emission_w_m3`. Power emitted equals volume in m³ times that coefficient. |
| `lens` | [Aspheric faces and cemented groups](lenses.md) with one real index per region, optionally coated or rough. |
| `mirror` | Perfect conductor with a reflected Jones field. |
| `rough` | One [GGX](rough.md) reflection attempt with slope parameter α and real substrate index. The unmatched fraction is `rough_untracked`. |
| `stop` | Black rectangle with an optional circular opening. Zero radius blocks the center too. Positive openings include the rim. Rays missing the rectangle continue. |
| `polarizer`, `retarder` | Ideal [Jones](polarization.md) elements. Local x projected transverse to propagation defines the reference axis. A retarder adds `retardance_deg` on the orthogonal component. |
| `detector` | Ideal absorbing rectangular sensor. Specify `pixels_xy`. Read `irradiance_w_m2` in [y,x] order, increasing from the negative edge of each local axis. Multiply its sum by `pixel_area_m2` to recover watts. |

An individual packet carries polarization through smooth interfaces, specular and rough reflections. A volume scatter completely depolarizes it by assumption. Coherent interference is local to each film stack. Propagation between distinct encounters combines powers. Use [wave_scene](wave-scene.md) for interference between distinct paths.

## Interpret the result

Read `power_w` before using a detector image. Its mutually exclusive entries sum to launched power up to rounding. Check `geometry_unresolved`, `event_limit` and `rough_untracked` separately. More events can reduce truncation. Geometry ambiguities need a layout check. Choose a finite dielectric with `rough_alpha` to trace rough transmission. Inspect `facet_limit` and increase `max_facet_hits` for unfinished microscopic encounters. A small ledger residual only checks accounting.

Each beam and emitting solid launches `paths` equal-power packets in its own random stream. The `sources` records include outcome counts, detector counts and event totals. One packet can have several events. Wilson intervals are marginal sampling estimates for each recorded category or route, as fractions of that source. Rare pixels need additional sampling. Increase `max_events` separately to assess cutoff bias. Keep seed and source order fixed on replay.

Use `routes` to measure an ordered subsequence of events ending at a named detector. Each step has an `element` and an `event`. Volumes support entered, exited, reflected and scattered. Lens faces support entered, exited, refracted at an internal join and reflected. A mirror or rough panel supports reflected. A stop, polarizer or retarder supports passed. Other events may intervene. Every packet contributes at most once to each matching filter. **Routes can overlap.** To isolate bypass power, subtract a one-step reflected filter from its detector total. Filter images use the detector pixel area and orientation.
