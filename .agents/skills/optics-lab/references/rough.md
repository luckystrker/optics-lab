# Rough dielectric reflection

Use `schema rough` for steady unpolarized reflection from an isotropic GGX microfacet distribution. Run `examples/rough.json`. Supply real indices and the dimensionless slope parameter α directly, with 0 < α ≤ 1. Surface height RMS in nm alone cannot determine α. Use `interface` for an exactly smooth surface.

Both directions in this BRDF convention point **away** from the surface. The normal is +z and the source lies at azimuth 0°. Angles are polar angles from +z. Azimuth increases from +x toward +y. For incidence 45°, the nominal specular view is (45°, 180°). Negate incoming propagation vectors before passing them to Python `rough.brdf`.

- `brdf_per_sr` follows the requested view order. Multiply by collimated incident irradiance on the surface for reflected radiance. A narrow peak can exceed 1 sr⁻¹.
- `reflectance` integrates the projected BRDF over the exit hemisphere using a separate grid. The example gives about 0.04218. `samples` sets the number of polar cells and the azimuth count is twice as large. Compare successive refinements, especially near total internal reflection. `refinement_delta` is the absolute change from half the resolution. It gives no rigorous bound.
- Check zero reflection for equal indices, reciprocity by swapping directions and the Fresnel limit at small α.

The model includes Smith masking and shadowing with correlated heights and a single dielectric reflection per contributing facet. It omits refraction through the rough interface, inter-facet bounces, diffraction and polarization tracking. Leave the balance 1 − reflectance unassigned.
