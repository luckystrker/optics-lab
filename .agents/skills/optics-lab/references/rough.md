# Rough dielectric reflection

Use `schema rough` for steady unpolarized reflection from an isotropic GGX microfacet distribution. Run `examples/rough.json`. Supply real indices and the dimensionless slope parameter α directly, with 0 < α ≤ 1. Surface height RMS in nm alone cannot determine α. Use `interface` for an exactly smooth surface.

Both directions in this BRDF convention point **away** from the surface. The normal is +z and the source lies at azimuth 0°. Angles are polar angles from +z. Azimuth increases from +x toward +y. For incidence 45°, the nominal specular view is (45°, 180°). Negate incoming propagation vectors before passing them to Python `rough.brdf`.

- `brdf_per_sr` follows the requested view order. Multiply by collimated incident irradiance on the surface for reflected radiance. A narrow peak can exceed 1 sr⁻¹.
- `reflectance` integrates the projected BRDF over the exit hemisphere using a separate grid. The example gives about 0.04218. `samples` sets the number of polar cells and the azimuth count is twice as large. Compare successive refinements, especially near total internal reflection. `refinement_delta` is the absolute change from half the resolution. It gives no rigorous bound.
- Check zero reflection for equal indices, reciprocity by swapping directions and the Fresnel limit at small α.

The model includes Smith masking and shadowing with correlated heights and a single dielectric reflection per contributing facet. It omits refraction through the rough interface, inter-facet bounces, diffraction and polarization tracking. Leave the balance 1 − reflectance unassigned.

## Transmission through a solid

Use `scene3d` with `rough_alpha` on a block, sphere or individual lens face. Run `examples/assemblies/rough_window.json`. A block uses the same finish on all sides. For a rough entrance and a smooth exit, use a planar two-face [lens](lenses.md). Supply α in (0,1] and real positive indices. Omit α for an exactly smooth face. Coherent films and roughness on a single interface are mutually exclusive.

The Smith model samples heights and visible GGX normals. Each encounter uses the polarized Fresnel probabilities for the current medium, including total internal reflection. A packet can return through several facets before escaping into either bulk medium. No lateral shift, diffraction, absorption within the interface or measured surface correlations are modeled.

Compare `facet_hits` with `multiple_hits`, which counts macroscopic encounters requiring more than one sampled facet. Check `facet_limit` separately from the macroscopic `event_limit`. Increase `max_facet_hits` until the unfinished fraction is negligible. Equal indices transmit unchanged. The older zero-thickness `rough` panel retains its single-reflection behavior.
