# Visibility and light

## Scene

Start with `schema scene`. The origin is a world-space point in mm. Each direction is a vector from that origin. To aim at a known point, subtract origin from point. The vector `toward_light` points from the scene to a distant source. Directions are normalized internally.

Each surface uses an axis-aligned box with low and high corners. Supplying both a center and three positive radii intersects the box with an ellipsoid. Make the box slightly larger than the ellipsoid to leave its curved surface intact. Use unique names. At coincident hits the first surface wins.

```json
{"operation":"scene","origin_mm":[0,0,0],"directions":[[0,1,0],[1,1,0]],"toward_light":[0,-1,0],"surfaces":[{"name":"tile","low_mm":[-1,4,-1],"high_mm":[1,5,1],"color":[0.5,0.5,0.5]}]}
```

The first ray hits at 4 mm. The second misses and returns null for surface and distance. Shadow means direct illumination is blocked. An unlit back face can be dark even when shadow is false. Use linear RGB before tone mapping. There is one directional light, diffuse fill, optional Phong gloss and no indirect bounce. For a shadow control, move the blocker off the light path while keeping the camera fixed.

## Mask

Use nonnegative linear RGB with a common scale for background and target. The largest feasible neutral transmission is the minimum of 1 and target/background over positive background channels. Zero background places no constraint. Check transmission × background + emission = target. The reported additive excess assumes no attenuation. Independent per-ray masks give an optimistic bound and do not imply simultaneous physical realizability.

## Spatially varying backgrounds

Use the Python API for ray-dependent backgrounds. Pass a function of origins and unit directions to `trace` or `refocus`. It must return finite nonnegative linear values broadcastable to (N, 3). With a finite pupil the origins can differ for each ray. Keep callbacks in trusted Python code, outside the JSON request.
