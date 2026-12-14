# Optional Lean checks

[Optics.lean](Optics.lean) contains general proofs about ideal ray geometry and transport. They cover planar projection, conditional interval tests, aperture span, additive excess, neutral attenuation, paraxial defocus, specular reflection, the discriminant of Snell's law, forward uniqueness and lossless Fresnel power.

The proofs work over ordered fields with the stated hypotheses. They do not prove the correctness of NumPy, the physical assumptions or the floating-point operations producing an interval. The root existence question in refraction is separate from uniqueness. The photometric quadrature and renderer have numerical tests only.

Run from the checkout using the Lean version in [lean-toolchain](lean-toolchain). If Lean is already on PATH or provided through elan, skip the installer. To select a specific compiler set LEAN to its absolute path.

```sh
bash formal/install-linux.sh
uv run --locked python formal/check.py
```

The optional Linux x86-64 installer requires curl, GNU tar and zstd. It checks the SHA-256 of the official Lean release and extracts a minimal local toolchain. Allow about 1.3 GiB during installation and 625 MiB afterwards. Mathlib is not required.

Each run builds the proofs in a temporary directory, treats warnings as errors, checks the axiom lists against propext, Classical.choice and Quot.sound, then compares deterministic cases with [Oracle.lean](Oracle.lean). Input binary64 values become exact fractions. Aperture labels must match exactly. Other outputs use an absolute tolerance of 1e-13 in their own units. The JSON summary reports counts and maximum errors by family.
