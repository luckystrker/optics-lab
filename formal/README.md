# Optional Lean checks

[Optics.lean](../src/opticslab/proofs/Optics.lean) contains general proofs about ideal ray geometry and transport. They cover planar projection, conditional interval tests, aperture span, additive excess, neutral attenuation, paraxial defocus, specular reflection, the discriminant of Snell's law, forward uniqueness and lossless Fresnel power.

The imaging proofs check the power recurrence and bounds for an incoherent parallel plate, the minimum of the quadratic axial focus objective, the constant path of the hyperboloid fixture and Michelson contrast for complementary bars. Two coherent grating identities check the intensity harmonics from the zero and two equal first orders and the difference between bar centres. The plate oracle checks normal incidence at 129 glass indices between 1 and 4.

The wave checks cover complex multiplication, unit phase, the unnormalized two-point DFT energy identity and the fully polarized Stokes identity. These four proofs use algebra over a field. Full FFTs, complex square root branches and discretization are covered by numerical tests only. The rational cases exercise ray, transport and plate kernels.

The film proofs check conservation of real field-dual flux for a propagating lossless layer and the matching condition for the normal-incidence quarter-wave reflection formula. They assume the corresponding transfer relation. Absorbing stacks, material data and spectral integration use numerical checks.

The geometric proofs work over ordered fields with the stated hypotheses. They do not prove the correctness of NumPy, the physical assumptions or the floating-point operations producing an interval. The root existence question in refraction is separate from uniqueness. The photometric quadrature and renderer have numerical tests only.

Run from the checkout using the Lean version in [lean-toolchain](../src/opticslab/proofs/lean-toolchain). If Lean is already on PATH or provided through elan, skip the installer. To select a specific compiler set LEAN to its absolute path.

```sh
bash formal/install-linux.sh
uv run --locked python formal/check.py
```

The optional Linux x86-64 installer requires curl, GNU tar and zstd. It checks the SHA-256 of the official Lean release and extracts a minimal local toolchain. Allow about 1.3 GiB during installation and 625 MiB afterwards. Mathlib is not required.

Each run builds the proofs in a temporary directory, treats warnings as errors, checks the axiom lists against propext, Classical.choice and Quot.sound, then compares deterministic cases with [Oracle.lean](../src/opticslab/proofs/Oracle.lean). Input binary64 values become exact fractions. Aperture labels must match exactly. Other outputs use an absolute tolerance of 1e-13 in their own units. The JSON summary reports counts and maximum errors by family.

## Downstream use

The wheel includes the Lean sources and checker. Call `opticslab.verification.check()` for the standard suite. Set `LEAN` to an absolute compiler path or pass `lean=...`. For an additional trusted module, pass `extension=Path("Probe.lean")` and `required={"my_theorem"}`. The file should import `Optics`, use a namespace matching the filename and put each `theorem name` declaration at the start of its own line. The checker verifies the core and then the extra declarations in a fresh temporary directory. Optional `records` replaces the numeric test cases only.

Lean source can execute code. The extension API is for trusted Python callers and is deliberately absent from the JSON interface.
