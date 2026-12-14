# Polarization

Start with `schema polarization` and `examples/polarization.json`. This model follows one fully polarized, monochromatic input through an ordered list. The axes are local s and p with p = k̂ × s. Use a common incidence plane throughout. Rotating that plane requires a basis transform between calls.

- Enter real and imaginary components of the Jones pair. The imaginary pair defaults to zero. Squared modulus sums give relative power.
- A polarizer passes the component at axis_deg measured from s toward p. A retarder multiplies the perpendicular component by exp(i δ) for retardance δ in degrees. The time convention is exp(−iωt).
- Supply indices and a local angle from the normal at each lossless interface. Check both branch powers and choose `follow` for the next element. Reflected p changes basis with the propagation direction. The transmitted amplitudes use flux normalization. Total internal reflection gives zero outgoing transmitted flux and can change relative phase on reflection. The near field across a gap is outside this model.
- Stokes output is [I,Q,U,V] with V = 2 Im(conj(s) p). Check I² = Q² + U² + V². For dark output all four values are zero.

The example passes unit power through a quarter-wave plate, an analyzer and a normal dielectric boundary. Expect 0.5 after the analyzer and 0.48 on the transmitted branch. For unpolarized input through deterministic optics, propagate orthogonal states separately and average the resulting Stokes vectors with equal weights. Do not average the electric fields.
