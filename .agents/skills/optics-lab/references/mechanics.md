# Thermomechanical scenes

Start with `examples/thermomechanical.json`. Validate the unloaded optics first. Supply a `scene3d`, `wave_scene`, `hybrid` or `spectral_scene` in `assembly.scene`. The output contains `deformation`, the complete transformed `scene` for direct replay and the usual `optical` solution. Use the transformed scene with `tolerances` for a study at one fixed operating point.

## Heating

Supply the unloaded `reference_c` (default 20 °C) and `state.temperature_c`. One uniform temperature applies to the whole assembly. Coefficients are user inputs. Each law in `materials` targets a uniquely named component, including an optional ray pupil lens.

- Isotropic scale s = 1 + cte_ppm_k × 10⁻⁶ × ΔT changes dimensions about the local center. Radii, openings, sizes and lens vertices scale by s. Curvatures scale by 1/s and aspheric coefficients of order m by s^(1−m). Conic constants and coatings remain unchanged. Set a common effective expansion for a cemented group.
- Supply `dn_per_k` per bulk index or lens region. Optional `d2n_per_k2` is the second derivative. The additive correction is n′ ΔT + n″ ΔT²/2. It applies once per wavelength, including absolute dispersion tables. Use only inside the calibrated range. Thermo-optic coefficients are wavelength independent here.
- Source patterns and periodic wave grids stay fixed. For an expanding sensor use a packet detector. A wave detector still has to match its wave grid.

## Mounts

A mount's `cte_ppm_k` scales distances from its world `pivot_mm` to member centers. Component expansion is separate. Members may be sources or optics. Each member belongs to at most one group. Include all coupled elements for a global pose change. Use `state.poses` keyed by mount name. Missing poses are unloaded.

For an optional prismatic cantilever the pivot is the unloaded tip. Define the beam axis from clamp to tip and a perpendicular load direction in the reference frame. Supply length L in mm, modulus E in GPa, second moment I in mm⁴ about the bending axis and signed transverse tip force F in N. The tip displacement is FL³/(3000 EI) mm and slope FL²/(2000 EI) radians. Slopes above 0.07 rad are rejected as a small-angle guard. Check material elasticity and slenderness separately. Compliance uses reference dimensions and modulus at all temperatures.

The model tilts the group around the tip, adds tip displacement, rotates both by `angle_deg` around the mount axis using the right-hand rule and adds world `shift_mm`. The transverse frame rotates with the optic. There is no elastic surface distortion, temperature gradient, stress birefringence, heat flow, resonance or contact solver. Validate all moved clearances. Keep wave paths centered.

Check zero-load recovery, then compare the centroid and throughput at temperature and load extremes. A sampled load history is available in [transient](transient.md).
