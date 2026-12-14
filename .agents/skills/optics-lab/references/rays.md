# Interfaces and rays

## Interface

The ray travels from `n_in` to `n_out`. Angles are signed degrees from the surface normal. For a sweep put the angles in one request. Outputs retain their input order.

```sh
echo '{"operation":"interface","n_in":1.5,"n_out":1,"angles_deg":[0,35,50]}' | optics-lab run
```

At zero incidence check R against ((n_in − n_out)/(n_in + n_out))². The final ray should have branch `tir`, T = 0 and a null transmitted angle. Zero degrees is a valid angle, never a substitute for null. A critical ray is tangent to the interface. A grazing ray with equal indices uses the equal-medium limit.

The sine evaluated from a decimal angle can fall on either side of the critical value. Use `opticslab.interface.boundary(2, 1, 0.5)` for a binary-exact critical control. For polarization take T_s or T_p. Both are power fractions. T assumes unpolarized input.

## Mirror

Directions point toward the surface. The CLI normalizes the normal and directions. Check that reflecting twice recovers the original unit direction and that the normal component changes sign. In Python, `reflect` requires a unit normal and preserves the incident vector length.

## Aperture

Use a centered opening in the z = 0 plane. Each point needs 0 ≤ z < observer height. A point on the edge passes. The sight line extends from observer through point to opening, with no bends or occluders. Example control with observer [0,0,10] and full window dimensions [4,4] in mm, [1,0,5] passes and [1.01,0,5] fails. Use a scene separately to check occlusion.
