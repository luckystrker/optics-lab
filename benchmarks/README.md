# Numerical wave controls

Run `uv run --locked python benchmarks/wave.py` from the checkout. The command emits JSON with library versions and errors. The test suite also exercises analytic phase, grazing incidence, evanescent decay, axial flux, pupil shifts, transfer normalization and wraparound controls.

## Circular aperture

For a uniform 0.96 mm circular pupil, 40 mm focal length and 500 nm wavelength, the incoherent cutoff D/(λf) is 48 cycles/mm. The analytic MTF is the normalized area of overlap of two equal disks. With u equal to absolute spatial frequency divided by cutoff, the value is 2(acos u − u√(1−u²))/π for u ≤ 1 and zero above cutoff. See the [Fourier optics treatment of pupil overlap](https://bpb-us-w2.wpmucdn.com/blogs.iu.edu/dist/e/267/files/2021/11/Fourier-Analysis-for-Beginners.pdf#page=174).

We sample the complex pupil across a 1.2 mm square, double the array size with zeros, transform it to the focal plane, square the modulus and normalize the intensity. The Fourier magnitude of that normalized PSF gives the incoherent MTF. The test compares the positive horizontal half-axis including DC. The Parseval ratio uses the energy before PSF normalization.

| Samples across the input | Maximum absolute MTF error |
|---:|---:|
| 64 | 0.001248 |
| 128 | 0.000799 |
| 256 | 0.000331 |
| 512 | 0.000095 |

These values are a regression example from Optics Lab 0.4.0 with NumPy 2.5.5. Sampling a hard edge can give nonmonotone errors on other grids.

## Free propagation

A 500 nm Gaussian starts with amplitude exp(−r²/w₀²) at waist w₀ = 30 µm on a 600 µm square. At 10 mm the [paraxial reference](https://www.physics.umd.edu/courses/Phys375/GammonSpring08/lab0.pdf#page=2) predicts w(z) = w₀√(1 + (λz/(πw₀²))²) = 60.94651 µm. Recover the radius from twice the intensity-weighted standard deviation along x. The [angular spectrum model](https://interactivetextbooks.tudelft.nl/tn2421/content/Chap6_Diffraction/DiffractiveOptics_2022_01Clean.html) gives 60.94716 µm. The models differ slightly even after grid refinement because the reference is paraxial.

The full-grid axial flux is conserved to within 10⁻¹³ relative error for these cases. This is a numerical consistency check. It cannot detect every periodic alias. Always vary both sampling pitch and domain extent before interpreting a new field.

## Polarized light

[Lossless dielectric amplitudes](https://interactivetextbooks.tudelft.nl/tn2421/content/Chap1_Basics/Basics_2022_01Clean.html) use a common s direction and p = k̂ × s on each path. The Python tests check Brewster extinction, normal reflection signs, Malus' law, quarter-wave conversion, phase on total internal reflection and comparison with independently computed scalar power coefficients. The interface calculation uses local angles and does not trace a ray between components.

## Coherent films

Run `uv run --locked python benchmarks/films.py` with development dependencies. The independent solver [tmm](https://arxiv.org/abs/1603.02720) is pinned at 0.2.0 for this benchmark. The installed Optics Lab package requires no external thin-film solver. The seeded comparison covers 160 stacks at both polarizations, zero to six films, 410–800 nm and angles up to 77°. The exterior media are lossless. The benchmark compares complex reflection, transmitted flux amplitude for propagating outputs, reflectance, transmittance and the fraction absorbed in each layer. It fails above 10⁻¹⁰ absolute error. In the 0.5.0 reference run the largest difference across all quantities was below 7 × 10⁻¹⁵.

The implementation propagates a field and its dual backward from the exit boundary. For transverse index u = n_in sin θ the longitudinal index is q = √(n² − u²), taking the passive branch. The s channel uses electric amplitude with admittance q. The p channel uses magnetic amplitude with admittance q/n². The real part of the conjugate field times its dual is proportional to the net normal flux. Differences between successive boundary fluxes give absorption by layer. The code scales each propagation matrix by exp(iδ), δ = 2πqd/λ, then normalizes the state to avoid growing exponentials. It uses the limiting off-diagonal term at q = 0.

Additional tests cover reciprocal propagation, a split homogeneous layer, transparent and opaque limits, frustrated total internal reflection and a matched quarter wave. In the [coating example](../examples/coating.json), at 600 nm the first reflected amplitude cancels the internally reflected sum at normal incidence. The uncoated boundary reflects about 14.79% and the ideal coated boundary reflects less than 10⁻²⁸. The example uses nondispersive ideal indices. The optional silica model instead uses [Malitson's refractive-index fit](https://opg.optica.org/josa/abstract.cfm?uri=josa-55-10-1205) over 210–3710 nm at 20 °C.

## Coated pupil

Run `uv run --locked python benchmarks/coated_focus.py`. The [example](../examples/wave_focus.json) places a 200 nm ideal silica film over the inner half-radius of an otherwise clear 3 mm pupil. It treats this pattern as a thin optical mask in air. The 480, 550 and 620 nm bands have integrated incident weights 1, 2 and 1. The source is on axis at 400 mm. The matched focus is 2.5 diopters.

For each zone the solver removes the phase of the displaced air path from the transmitted wave. An axial point contributes the paraxial [quadratic defocus phase](https://opg.optica.org/ol/abstract.cfm?uri=ol-42-24-5254) π × 1000 × (1000/d − F) × r²/λ for d and pupil radius coordinate r in mm, F in diopters and λ in nm. For each band the FFT yields a normalized intensity PSF and a complex OTF. Interpolate the OTF on a common angular frequency grid, weight by transmitted power, sum and take the modulus after normalization. The on-axis intensity ratio uses the clear matched-focus reference for the same spectrum, including its 1/λ² peak scaling. This ratio can differ from throughput even when integrated power is nearly unchanged.

The independent matched-focus calculation uses an analytic internal-reflection sum and disk overlap areas. Write the pupil as a full disk plus a central disk multiplied by Δ = t − 1. Its autocorrelation is the full disk overlap plus |Δ|² times the central overlap plus 2 Re(Δ) times the mixed overlap. For angular frequency f in cycles/mrad the displacement in mm is f λ/1000. This check shares the silica fit and input data with the FFT path.

| Observable | Analytic | Sampled, 512 × 512 |
|---|---:|---:|
| Weighted throughput | 0.995356 | 0.995352 |
| Relative on-axis intensity | 0.792841 | 0.792743 |
| MTF at 0.5 cycles/mrad | 0.823324 | 0.823359 |
| MTF at 1 cycle/mrad | 0.649713 | 0.649722 |
| MTF at 3 cycles/mrad | 0.246033 | 0.245991 |

The largest absolute MTF error for the four sampled frequencies was 0.000335 at 64 samples per side and 0.000043 at 512. The 512-grid check fails if any of the three error families exceeds 0.0005. The thresholds apply to this example. Refining a hard boundary can give nonmonotone errors. These checks do not validate the optical properties of any manufactured film.

## Scattering and partial coherence

Run `uv run --locked python benchmarks/scattering.py`. The inputs below are synthetic. These comparisons check the implementations within their assumed physics. They provide no measured calibration.

### Volume

The [equation of transfer](https://www.pbr-book.org/4ed/Light_Transport_II_Volume_Rendering/The_Equation_of_Transfer) includes extinction, emission and scattering into the ray. We use a normalized [Henyey–Greenstein phase function](https://www.pbr-book.org/4ed/Volume_Scattering/Phase_Functions) with both vectors along propagation. Its denominator contains (1 + g² − 2g cos θ) to the power 3/2. Tests integrate its first three moments and check the inverse sampler separately.

The benchmark layer is 10 mm thick with absorption 30 m⁻¹, scattering 150 m⁻¹ and g = 0.6. Faces are open. The normal incident beam and the integrated isotropic source each supply 1 W/m² in separate calculations. The CLI example uses a weaker internal source at 0.1 W/m². The fractions are independent of these amplitudes.

The deterministic reference integrates the phase function over 128 azimuths. It discretizes the transfer equation on Gauss–Legendre directions, evolves a thin slice by a matrix exponential series and repeatedly doubles its thickness, matching internal forward and backward intensities. It retains separate columns for the direct beam and uniform isotropic source. The maximum change from 24 to 48 ordinates per hemisphere is below 10⁻⁸ in this case. The test allows 10⁻⁵. This check shares the transport law with the stochastic kernel.

| Source and method | Front | Back | Absorbed |
|---|---:|---:|---:|
| Beam, discrete ordinates | 0.117031 | 0.535769 | 0.347200 |
| Beam, sampled | 0.116250 | 0.536455 | 0.347295 |
| Emission, discrete ordinates | 0.342727 | 0.342727 | 0.314546 |
| Emission, sampled | 0.343030 | 0.342808 | 0.314163 |

With seed 71 and 400,000 paths per source the largest discrepancy was 1.55 estimated standard errors or less. CI allows five and requires zero unfinished histories for this case. The general CLI reports unfinished histories separately. [Wilson score intervals](https://fingertips.phe.org.uk/static-reports/public-health-technical-guidance/Basic_statistics/Proportions.html) apply to the observed categories before assigning any unfinished paths. Zero observed counts can still have a positive upper limit.

### Surface

The [GGX microfacet model](https://www.pbr-book.org/4ed/Reflection_Models/Roughness_Using_Microfacet_Theory) uses real dielectric indices and height-correlated Smith shadowing. The kernel integrates [visible normals with spherical caps](https://ggx-research.github.io/publication/2023/06/09/publication-ggx.html) on a 256 × 512 midpoint grid. The reference integrates the BRDF times exit cosine directly on 128 Gauss–Legendre nodes and 512 azimuths. Both use the same local Fresnel function. Separate smooth-limit tests compare against the interface solver.

For indices 1 and 1.5, (incidence in degrees, α) pairs (0, 1), (45, 0.33), (70, 0.55) and (85, 0.2) gave a maximum absolute reflectance discrepancy of 0.00000477. The test allows 0.00002. Resolve narrower lobes and critical-angle features with a dedicated convergence study.

### Two pinholes

The [partially coherent field calculation](https://pmc.ncbi.nlm.nih.gov/articles/PMC7467339/) uses uncorrelated combinations of basis fields. For neighboring unit pinholes with correlation γ, the discrete focal intensity at horizontal index offset k is (2 + 2 Re[γ exp(i 2π k/8)]) / 32 on the padded 4 × 8 grid. Test every pixel for γ = 0, 0.6, 0.8i and 1. The visibility equals |γ| on these grids within 10⁻¹⁴. The imaginary case checks the fringe shift. Parallel-plane tests separately compare against a direct sum over every field pair.

## Three-dimensional scene

Run `uv run --locked python benchmarks/scene3d.py`. The [forward solver](../src/opticslab/scene3d.py) launches equal-power packets independently per source. It samples a branch at each interface with probabilities given by outgoing Jones powers. Each surviving packet is renormalized. The implementation uses one random free path for each flight within a homogeneous volume. Every history receives one terminal classification. Physical measurements are still needed to validate material parameters and detector response.

### Controls

Each of the first four comparisons uses 65,536 paths and seed 60. CI allows five binomial standard deviations about each predicted fraction. The comparisons share material assumptions with the solver.

| Quantity | Reference | 3D estimate |
|---|---:|---:|
| Transmission of absorbing glass with repeated internal reflections | 0.683338 | 0.681244 |
| Forward escape from the scattering sample | 0.535769 | 0.534073 |
| Hemispherical GGX return | 0.042176 | 0.042160 |
| GGX power reaching a finite detector | 0.026795 | 0.026031 |

- The glass plate has normal-incidence power reflectance R = 0.04 per face and one-pass internal transmission a = exp(−0.3). The geometric series gives T = (1 − R)² a / (1 − R² a²), with reflected fraction R + T R a. There is no coherence between passes.
- A 10 mm thick sample of width 100,000 mm and index 1 approximates the laterally infinite [discrete-ordinates reference](#volume). The finite scene permits side escape. Two large detectors approximate hemisphere collection.
- The [rough reflector](#surface) has α = 0.33, index 1.5 and incidence 45°. Compare the number of reflected packets with visible-normal quadrature. Independently integrate the BRDF over a 12 × 12 mm detector normal to the specular direction at 10 mm. The integrand includes both the surface projection and the detector solid angle.
- A ball lens of radius 4 mm and index 1.5 is centered at z = 8 mm. Linearizing Snell at both surfaces gives exit height y/3 and slope −y/6 for entrance height y in mm. The predicted focus is z = 14 mm. For an input disk of radius 0.2 mm, a 20 µm square centered sensor at z = 13, 14 and 15 mm recorded 10.77%, 91.93% and 10.73% of input power with 8,192 packets each.

### Combined example

The [scene request](../examples/scene3d.json) launches 32,768 packets from each of a 1 W beam and a 2.56 mW isotropic volume source. The sensor collects 56.27 mW. The ordered lens exit, sample exit and rough reflection filter collects 32.35 mW. The separate filter for a sample scattering event followed by rough reflection collects 2.63 mW. These filters overlap. Subtracting the first filter from total power includes every path missing any required step.

The example reports 645.24 mW as untracked at rough encounters. This is the energy outside the modeled single reflection. The run has no geometrically unresolved or event-limited histories. A closed packet ledger alone gives no bound on how much untracked light could reach the detector in a real assembly.

## Assemblies

Run `uv run --locked python benchmarks/assemblies.py`. These controls compare models at synthetic inputs. They do not measure an optical assembly.

### Coherent network

The [interferometer](../examples/wave_scene.json) has equal geometric paths. A lossless 50/50 splitter gives equal amplitudes in quadrature. Applying the same splitter rule at recombination gives output fractions sin²(πδ/λ) and cos²(πδ/λ) for added optical path δ. Across 33 delays spanning a wavelength, the maximum absolute power error at A was below 10⁻¹⁴ W for 1 W input.

A second control adds a linear phase ramp with two periods across a 64 × 64 square of width 0.64 mm. The affected arm travels another 20 mm. Relative to the constant arm, that mode accumulates an extra phase of 20 × (√(k² − (4π/0.64)²) − k), where k = 2π/0.0005 in inverse mm. Adding this drift to the local ramp predicts the fringes at A. The maximum absolute error in pixel power divided by mean incident pixel power was below 4 × 10⁻¹². CI allows 10⁻⁹. Tests also rotate the network and check reflection parity for asymmetric complex input.

### Compound lens

The independent paraxial check tracks height y and reduced angle u = nθ. An axial translation d adds du/n to y. At a face of curvature c the angle coordinate changes by −(n₂ − n₁)cy. The [two-material lens](../examples/assemblies/doublet.json) predicts a focus at z = 21.21333 mm. The ray solver uses the complete sag and normal. For a 0.2 mm input radius, 4,096 packets and a centered 2 µm square sensor the throughputs at offsets −0.5, 0 and +0.5 mm were 5.25%, 89.62% and 5.25%. This checks geometric focus only. Diffraction and physical sensor response are omitted.

### Rough refraction

For a finite solid the model follows the [Smith multiple-scattering construction](https://jo.dreggn.org/2016_microfacets.pdf) with [visible GGX normals](https://ggx-research.github.io/publication/2023/06/09/publication-ggx.html). Store the logarithm of the cumulative height C. Flight sampling adds an exponential variate divided by the signed Smith Λ. Crossing a facet exchanges C and 1 − C. Polarized Fresnel branching is applied at each hit. Unfinished walks at the interaction cap stay separate.

- At normal incidence with α = 0.65 and indices 1 and 1.5, integrate over slope quantile u with slope α√(u/(1 − u)). For one transmitted interaction, average escape over uniform height to obtain 1/(1 + Λ) in the outgoing medium. Direct quadrature predicted 92.606% and 65,536 packets gave 92.685%. Including further encounters yielded 97.481% transmission.
- With cosine-weighted directions from both sides at α = 0.45, compare n₁²T₁₂ and n₂²T₂₁. The difference was 1.88 combined sampling standard errors. CI allows five for this and the first-order check.
- The [finite window](../examples/assemblies/rough_window.json) collected 14.00% at the front and 82.61% at the back. The remaining 3.39% escaped the two finite detectors. No sample reached either event cap. This control uses the new finite solid. The legacy reflection-only panel in the earlier combined scene retains its explicit untracked category.

## Coupled studies

Run `uv run --locked python benchmarks/studies.py` from the checkout. The controls compare predictions with analytic limits, without measurements or external data files.

| Case | Independent reference | Typical result | Acceptance |
|---|---|---|---|
| Uniform disk through a symmetric 1 mm thick lens, R = ±4 mm, n = 1.5 | Paraxial back focal length 3.826087 mm, Airy encircled fraction 0.8378 at 11.666 µm | 0.8380 on a 3 µm grid | Absolute error below 0.025 and direct fraction within 0.00001 of 0.9216 |
| 20 µm ramp, plate tilted by 30°, pixel pitch 10 µm | Grating equation followed by lateral displacement through parallel faces at 450 and 650 nm | Centroid offsets about −2.09 and −0.11 µm | Absolute error below half a pixel at both ends |
| 32 interferometers with correlated delay and splitter errors | Output power 0.5 − √(R(1−R)) cos(2π delay/λ) in W | Maximum discrepancy below 10⁻¹⁴ W | Below 10⁻¹¹ W in every trial |

The focal comparison is a small-angle check. The plate reference uses rounded silica indices and the incident grid's actual centroid. The interferometer checks each sampled configuration. The tests separately check input covariance, invalid builds and detector units. These checks do not establish calibration or a manufacturing yield.

## Operating conditions

Run `uv run --locked python benchmarks/environment.py` offline. The requests record source URLs and the SHA-256 digests of the PDFs used for transcription. The numerical controls run in CI. The measured residuals are published for inspection without fitted acceptance thresholds.

### Independent index changes

[Waxler and Cleek, NBS (1971), Tables 1–2](https://nvlpubs.nist.gov/nistpubs/jres/75A/jresv75An4p279_A1b.pdf#page=2) report fused silica indices relative to air at 20 °C. Table 1 contains smoothed values. At 587.6 nm the [example](../examples/studies/silica.json) interpolates three of these at +20, −80 and −180 °C with a quadratic. From +18 to −160 °C it predicts Δn = −0.001201856. Table 2 gives −0.00118 from Austin and Pierce and −0.0011 from Rinne. The respective residuals are −0.000021856 and −0.000101856. The RMSE of 0.00007366 compares with 0.00050701 for the same model linearized at +18 °C. These are two laboratories at one wavelength and one interval. The specimens and techniques may differ. The comparison uses changes alone.

### Expansion reference

The [NIST SRM 736 certificate](https://tsapps.nist.gov/srmext/certificates/archives/736.pdf#page=1) gives a fitted expansion curve for copper. Use 293 K as the reference and the local derivative 16.64 ppm/K. On seven other temperatures from 240 to 400 K, constant expansivity yields RMSE 20.74 ppm and a worst error of 50.52 ppm at 400 K. These points share the same fitted certificate. The 6 ppm scatter cited for the original fit is distinct from individual reading uncertainties. Only the length of the coupon is evaluated. No optical properties of copper are inferred.

### Cantilever under a tip load

[Carter and Siahpush, JUASAL (2018), pp. 89–94](https://www.utahacademy.org/wp-content/uploads/2019/03/JUASAL-2018-full-text-final.pdf#page=92) report mean deflections. Inputs use Tables 1–3 as printed, including width b, thickness h, free length L and modulus E. With I = bh³/12 and force = mass × 9.81 m/s², the model uses FL³/(3EI) and slope FL²/(2EI) in consistent units.

| Specimen | Predicted mm | Measured mm | Difference mm |
|---|---:|---:|---:|
| Aluminum | 10.87 | 12.70 | −1.83 |
| Copper | 10.96 | 12.70 | −1.74 |
| Brass | 4.21 | 12.70 | −8.49 |
| Steel | Outside slope guard | 13.46 | — |

The printed inputs do not reproduce the paper's Table 4. For example, brass has a listed width of 47 mm. Steel has a listed width of 2.6 mm and would exceed the 0.07 rad small-angle guard. This guard is a modeling choice. Confirm dimensions and fixture conditions before interpreting residuals or calibrating stiffness. No dimensions were adjusted to force agreement.

### Time integration control

The [scan](../examples/transient.json) has a pulse of duration 8 ms followed by 4 ms of darkness at τ = 2 ms. The exact final response to the unit input is (1 − exp(−4)) exp(−2) W. The response integral plus the remaining tail equals 8 mJ. For the unit linear ramp with τ = 1 s the exact final response is exp(−1) W. Each doubling from 4 to 32 midpoint samples reduces the absolute error approximately fourfold, to 0.00005144 W. This control is analytic. It does not validate any particular sensor.

## Optical core

[Axial imaging](lens-imaging.md) checks signed OTF against a direct integral over overlapping pupils, compares defocused images with angular spectrum propagation and tests square-wave contrast by spatial convolution.

[Finite-source controls](through-focus.md) compare image harmonics with a direct field calculation, test a matched-pupil identity and evaluate six measured contrast profiles.

[Published comparisons](optical-core.md) cover angular reflection, slit positions, point widths and contrast. The page also includes an optional transmission and color benchmark for six silica panes. The historical objective contrast discrepancy remains open.
