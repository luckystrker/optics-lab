# Absorption, emission and volume scattering

Choose `uniform_path` for unscattered radiance along one ray. Choose `slab` for power through either face including multiple scattering. Both describe steady conditions in a single band with uniform coefficients in m⁻¹. Use the same wavelength and medium state for all inputs.

## Uniform path

Run `examples/uniform_path.json`. Supply the actual travel distance in mm. With k = absorption + scattering, distance L in m, input radiance I in W/(m² sr) and source j in W/(m³ sr), the output is I exp(−kL) + j (1 − exp(−kL))/k. At k = 0 the source contributes jL. The example gives 1 + exp(−1) W/(m² sr). This is the complete solution along a ray when there is no scattering. With scattering it excludes redirected light entering the ray.

## Slab

Run `examples/slab.json`. The plane-parallel layer is laterally infinite. Both faces are open with no index mismatch. A beam enters the front with inward direction cosine `cosine_in`. Supply irradiance per unit **face area**. Multiply irradiance specified perpendicular to the beam by the cosine once. Thickness is normal to the faces. For an isotropic emitter set `emission_w_m3` to 4πj. The two sources launch separate batches of `paths` using independent random streams derived from `seed`. A zero-power batch returns null.

- Free paths are exponentially distributed in optical depth. Absorption terminates the path. Scattering preserves its energy. The Henyey–Greenstein parameter g is the mean cosine between successive propagation directions. Positive g favors forward scattering. Zero is isotropic.
- Read `incident` and `emitted` separately. For each, the front, back, absorbed and unresolved counts sum to the batch size. Add corresponding `flux_w_m2` entries to obtain totals. The back includes the direct beam. `exact_direct_back_w_m2` is an analytic control. Adding it to the back would count it twice.
- Angular bins count paths in increasing absolute exit cosine, from grazing to normal. They include direct escape. Divide by the batch size and multiply by launched power per area to get flux per bin. Azimuth has been integrated out.
- Inspect `unresolved` first. Paths requiring more than `max_scatter` events remain unassigned. Increase the limit until that fraction is acceptably small. For a sampled batch, each final destination can gain up to the unresolved fraction. Never renormalize it away.
- `stderr_w_m2` estimates Monte Carlo noise. `fraction_wilson95` gives approximate marginal 95% Wilson intervals for the recorded categories, including zero counts. These intervals exclude truncation bias, calibration errors and uncertainty in model inputs. Repeat across seeds and increase `paths` to check stability.

Check zero thickness, symmetry of internal emission and the Beer–Lambert limit. The benchmark checks a scattering case against a discrete-ordinates solver. Thermal equilibrium, fluorescence, changes of wavelength, material boundaries and spatially varying coefficients require additional physics.
