"""Portable requests. The same models drive validation, JSON Schema and execution."""

from typing import Annotated, Literal

import numpy as np
from pydantic import (
    BaseModel,
    ConfigDict,
    Field,
    StrictBool,
    StrictFloat,
    TypeAdapter,
    model_validator,
)

from . import (
    coherence,
    eye,
    films,
    hybrid,
    imaging,
    lens_imaging,
    measurements,
    mechanics,
    medium,
    observer,
    photometry,
    polarization,
    pupil,
    rough,
    scene3d,
    spectral,
    tolerances,
    transient,
    transport,
    validation,
    volume,
    wave,
    wave_scene,
)
from .interface import boundary, reflect
from .scene import Solid, unit

Positive = Annotated[StrictFloat, Field(gt=0)]
Nonnegative = Annotated[StrictFloat, Field(ge=0)]
Fraction = Annotated[StrictFloat, Field(ge=0, le=1)]
Vector = Annotated[list[StrictFloat], Field(min_length=3, max_length=3)]
RGB = Annotated[list[Nonnegative], Field(min_length=3, max_length=3)]
Batch = Annotated[list[Vector], Field(min_length=1)]
Angles = Annotated[
    list[Annotated[StrictFloat, Field(ge=-90, le=90)]], Field(min_length=1)
]


class Model(BaseModel):
    model_config = ConfigDict(
        extra="forbid", allow_inf_nan=False, validate_default=True
    )


class Interface(Model):
    """Refraction and Fresnel power at one smooth, lossless boundary."""

    operation: Literal["interface"]
    n_in: Positive
    n_out: Positive
    angles_deg: Angles = Field(description="Signed incidence angles from the normal")

    def solve(self):
        rows = []
        for angle in self.angles_deg:
            hit = boundary(self.n_in, self.n_out, np.sin(np.deg2rad(angle)))
            theta = (
                None
                if hit.sine is None
                else float(np.rad2deg(np.arctan2(hit.sine, hit.cosine)))
            )
            t = (hit.ts + hit.tp) / 2
            rows.append(
                dict(
                    angle_deg=angle,
                    branch=hit.branch,
                    transmitted_deg=theta,
                    T_s=hit.ts,
                    T_p=hit.tp,
                    T=t,
                    R=1 - t,
                )
            )
        return {"rays": rows}


class Mirror(Model):
    """Reflect incident directions about one surface normal."""

    operation: Literal["mirror"]
    normal: Vector
    directions: Batch

    @model_validator(mode="after")
    def check(self):
        unit(self.normal)
        unit(self.directions)
        return self

    def solve(self):
        return {
            "directions": reflect(unit(self.directions), unit(self.normal)).tolist()
        }


class Aperture(Model):
    """Extend sight lines past points to a centered rectangular window at z=0."""

    operation: Literal["aperture"]
    observer_mm: Vector
    points_mm: Batch
    size_mm: Annotated[list[Positive], Field(min_length=2, max_length=2)]

    def solve(self):
        hits = transport.aperture(self.observer_mm, self.points_mm, self.size_mm)
        return {"passes": hits.tolist(), "count": int(hits.sum())}


class Mask(Model):
    """Minimum neutral attenuation to reach one linear RGB target with added light."""

    operation: Literal["mask"]
    background: RGB
    target: RGB

    def solve(self):
        t, absorbed, emission = transport.ideal_mask(self.background, self.target)
        return {
            "transmission": float(t[0]),
            "absorbed": absorbed.tolist(),
            "emission": emission.tolist(),
            "additive_excess": np.maximum(
                0, np.subtract(self.background, self.target)
            ).tolist(),
        }


class Focus(Model):
    """Point spread radius and horizontal MTF of a paraxial eye at sampled focus settings."""

    operation: Literal["focus"]
    distance_mm: Positive
    pupil_mm: Positive
    focus_dpt: Annotated[list[Nonnegative], Field(min_length=1, max_length=512)]
    cycles_per_mrad: Annotated[list[Nonnegative], Field(min_length=1, max_length=128)]
    rings: Annotated[int, Field(strict=True, ge=1, le=64)] = 8
    sectors: Annotated[int, Field(strict=True, ge=4, le=256, multiple_of=4)] = 32

    def solve(self):
        xy, w = eye.pupil(self.pupil_mm, self.rings, self.sectors)
        rows = []
        for f in self.focus_dpt:
            _, rms, mtf = eye.point(xy, w, self.distance_mm, f, self.cycles_per_mrad)
            rows.append(dict(focus_dpt=f, rms_mrad=rms, mtf=mtf.tolist()))
        return {
            "samples": rows,
            "best_sample_dpt": min(rows, key=lambda a: a["rms_mrad"])["focus_dpt"],
            "cycles_per_mrad": self.cycles_per_mrad,
        }


class Surface(Model):
    """Opaque box, optionally intersected with an ellipsoid."""

    name: Annotated[str, Field(min_length=1)]
    low_mm: Vector
    high_mm: Vector
    color: Annotated[list[Fraction], Field(min_length=3, max_length=3)]
    gloss: Fraction = 0.0
    center_mm: Vector | None = None
    radii_mm: Vector | None = None

    def solid(self):
        return Solid(
            self.name,
            self.low_mm,
            self.high_mm,
            self.color,
            self.gloss,
            self.center_mm,
            self.radii_mm,
        )

    @model_validator(mode="after")
    def check(self):
        self.solid()
        return self


class SurfacePattern(Model):
    """Fixed local-space modulation of the prescribed exit radiance."""

    sine_rad_mm: Vector = [0, 0, 0]
    cosine_rad_mm: Vector = [0, 0, 0]
    contrast: Fraction = 0
    inset_rgb: RGB | None = None
    inset_radius_fraction: Fraction = 1
    inset_base_mm: Nonnegative = 0


class Reference(Surface):
    """Opaque digital surface, prescribed exit radiance or shaded albedo."""

    pattern: SurfacePattern | None = None

    @model_validator(mode="after")
    def check_pattern(self):
        if self.pattern and self.pattern.inset_rgb is not None and not self.radii_mm:
            raise ValueError("The negative-y face inset requires a clipped ellipsoid")
        return self


Index = Annotated[int, Field(strict=True, ge=0)]


class GridEmitter(Model):
    """Incoherent cubic cells, x-major flat indices with z fastest."""

    kind: Literal["grid"]
    name: Annotated[str, Field(min_length=1)]
    cells: Annotated[int, Field(strict=True, ge=1, le=96)]
    indices: Annotated[list[Index], Field(min_length=1, max_length=96**3)]
    rgb_per_mm: list[RGB]

    @model_validator(mode="after")
    def check(self):
        if (
            max(self.indices) >= self.cells**3
            or len(self.rgb_per_mm) != len(self.indices)
            or len(set(self.indices)) != len(self.indices)
        ):
            raise ValueError("Invalid sparse source entries")
        return self


class ShellEmitter(Model):
    """Constant isotropic emission between successive spherical radii."""

    kind: Literal["shells"]
    name: Annotated[str, Field(min_length=1)]
    radii_mm: Annotated[list[Positive], Field(min_length=1, max_length=128)]
    rgb_per_mm: list[RGB]

    @model_validator(mode="after")
    def check(self):
        if (
            len(self.rgb_per_mm) != len(self.radii_mm)
            or (np.diff(self.radii_mm) <= 0).any()
        ):
            raise ValueError("Expected increasing shell radii and one value per shell")
        return self


Emitter = Annotated[GridEmitter | ShellEmitter, Field(discriminator="kind")]


class Specimen(Model):
    name: Annotated[str, Field(min_length=1)]
    lighting: Literal["prescribed", "directional"] = "prescribed"
    reference: Annotated[list[Reference], Field(min_length=1, max_length=64)]
    emitters: Annotated[list[Emitter], Field(min_length=1, max_length=16)]

    @model_validator(mode="after")
    def check(self):
        for items in (self.reference, self.emitters):
            if len({s.name for s in items}) != len(items):
                raise ValueError("Use distinct names per reference and per emitter")
        if self.lighting == "prescribed" and any(s.gloss for s in self.reference):
            raise ValueError("Gloss requires directional lighting")
        return self


class SampledPanel(Model):
    """Centered panel at a tiled thin lens array's back focal plane."""

    pixel_pitch_mm: Positive
    active_pixels: Annotated[
        list[Annotated[int, Field(strict=True, ge=1, le=65536)]],
        Field(min_length=2, max_length=2),
    ]
    blocks: Annotated[
        list[Annotated[int, Field(strict=True, ge=2)]],
        Field(min_length=1, max_length=32),
    ]
    transmission: Fraction = 1

    @model_validator(mode="after")
    def check(self):
        if any(n % k for n in self.active_pixels for k in self.blocks) or len(
            set(self.blocks)
        ) != len(self.blocks):
            raise ValueError("Each distinct lens block must tile both pixel dimensions")
        return self


class ObserverPose(Model):
    specimen: Index = 0
    emitter: Index = 0
    model: Literal["volume", "window", "ideal", "off", "panel", "lenslet"] = "volume"
    scale: Annotated[StrictFloat, Field(ge=0.05, le=1)] = 1
    block_index: Index = 0
    f_number: Annotated[StrictFloat, Field(ge=2, le=8)] = 2
    azimuth_deg: Annotated[StrictFloat, Field(ge=-360, le=360)] = 25
    elevation_deg: Annotated[StrictFloat, Field(ge=-90, le=90)] = 18
    rotation_deg: Annotated[StrictFloat, Field(ge=-360, le=360)] = 0
    distance_mm: Positive
    field_mm: Positive
    eye_offset_mm: StrictFloat = 0
    pupil_mm: Annotated[StrictFloat, Field(ge=0, le=10)] = 4
    focus_dpt: Annotated[StrictFloat, Field(ge=0, le=12)] | None = None
    samples: Literal[1, 4, 16, 64] = 16
    window_fraction: Fraction = 1
    backdrop: Fraction = 0
    stripes: StrictBool = False
    support: StrictBool = False
    blocker: Literal["off", "front", "back"] = "off"
    slide_mm: StrictFloat = 0


UV = Annotated[
    list[Annotated[StrictFloat, Field(ge=-0.5, le=0.5)]],
    Field(min_length=2, max_length=2),
]


class Observer(Model):
    """Compare reference, additive volume and direct-window rays at a finite pupil."""

    operation: Literal["observer"]
    title: Annotated[str, Field(min_length=1, max_length=120)] = "Observer"
    center_height_mm: Positive
    side_mm: Positive
    window_mm: Annotated[list[Positive], Field(min_length=2, max_length=2)]
    panel: SampledPanel | None = None
    objects: Annotated[list[Surface], Field(max_length=32)] = []
    support: Surface | None = None
    blocker_front: Surface | None = None
    blocker_back: Surface | None = None
    toward_light: Vector = [-0.5, -0.75, 1]
    fill: Nonnegative = 0.15
    specimens: Annotated[list[Specimen], Field(min_length=1, max_length=32)]
    pose: ObserverPose
    probes_uv: Annotated[list[UV], Field(min_length=1, max_length=4096)] = [[0, 0]]
    ipd_mm: Positive = 64
    head_separation_mm: Positive = 500

    @model_validator(mode="after")
    def check(self):
        unit(self.toward_light)
        p = self.pose
        half = self.side_mm / 2
        if self.panel is not None:
            active = np.array(self.panel.active_pixels) * self.panel.pixel_pitch_mm
            if (active > self.window_mm).any() or p.block_index >= len(
                self.panel.blocks
            ):
                raise ValueError("Panel outside window or unavailable block")
        elif p.model in ("panel", "lenslet") or p.block_index:
            raise ValueError("Panel parameters are required for this model")
        if self.center_height_mm < half or self.head_separation_mm <= self.ipd_mm:
            raise ValueError("Invalid height or head separation")
        if p.specimen >= len(self.specimens) or p.emitter >= len(
            self.specimens[p.specimen].emitters
        ):
            raise ValueError("Unknown specimen or emitter")
        if (p.support and not self.support) or (
            p.blocker != "off" and not getattr(self, "blocker_" + p.blocker)
        ):
            raise ValueError("Missing selected obstacle")
        if p.distance_mm <= np.sqrt(3) * half + p.pupil_mm / 2:
            raise ValueError("Place the observer outside the test volume")
        props = [
            s
            for s in [
                *self.objects,
                self.support,
                self.blocker_front,
                self.blocker_back,
            ]
            if s
        ]
        if len({s.name for s in props}) != len(props):
            raise ValueError("Use unique object names")
        if len({(s.name, s.lighting) for s in self.specimens}) != len(self.specimens):
            raise ValueError("Use unique specimen and lighting pairs")
        center = np.array([0, 0, self.center_height_mm])
        for item in self.specimens:
            if any(
                isinstance(em, ShellEmitter) and em.radii_mm[-1] > half
                for em in item.emitters
            ):
                raise ValueError("Shell outside the test volume")
            for s in item.reference:
                if np.any(s.low_mm < center - half) or np.any(
                    s.high_mm > center + half
                ):
                    raise ValueError("Reference bounds outside the test volume")
        return self

    def solve(self):
        return observer.solve(self)


class Scene(Model):
    """Trace first hits, linear colors and hard shadows for a directional light."""

    operation: Literal["scene"]
    surfaces: Annotated[list[Surface], Field(min_length=1)]
    origin_mm: Vector
    directions: Batch
    toward_light: Vector
    background: RGB = Field(default_factory=lambda: [0.0, 0.0, 0.0])
    fill: Nonnegative = 0.15

    @model_validator(mode="after")
    def check(self):
        unit(self.directions)
        unit(self.toward_light)
        if len({s.name for s in self.surfaces}) != len(self.surfaces):
            raise ValueError("Surface names must be unique")
        return self

    def solve(self):
        surfaces = [s.solid() for s in self.surfaces]
        image = transport.trace(
            surfaces,
            self.origin_mm,
            self.directions,
            self.toward_light,
            self.background,
            self.fill,
        )
        return {
            "rays": [
                {
                    "surface": surfaces[i].name if i >= 0 else None,
                    "distance_mm": float(d) if i >= 0 else None,
                    "shadow": bool(shade),
                    "linear_rgb": rgb.tolist(),
                }
                for i, d, shade, rgb in zip(
                    image.surface, image.depth, image.shadow, image.rgb, strict=True
                )
            ]
        }


class Spectrum(Model):
    """Integrate spectral radiance using supplied color matching functions."""

    operation: Literal["spectrum"]
    wavelength_nm: Annotated[list[Positive], Field(min_length=2)]
    radiance_w_m2_sr_nm: list[Nonnegative]
    cmf_xyz: list[RGB] = Field(
        description="One x-bar, y-bar, z-bar triple per wavelength"
    )

    @model_validator(mode="after")
    def check(self):
        if (
            not len(self.wavelength_nm)
            == len(self.radiance_w_m2_sr_nm)
            == len(self.cmf_xyz)
        ):
            raise ValueError("Spectral columns must have equal length")
        if np.any(np.diff(self.wavelength_nm) <= 0):
            raise ValueError("Wavelengths must strictly increase")
        return self

    def solve(self):
        values = photometry.xyz(
            self.wavelength_nm, self.cmf_xyz, self.radiance_w_m2_sr_nm
        )
        return {
            "XYZ": values.tolist(),
            "Y_cd_m2": float(values[1]),
            "xy": (values[:2] / values.sum()).tolist() if values.sum() > 0 else None,
        }


class Extinction(Model):
    """Fraction scattered out of or absorbed from a direct beam."""

    operation: Literal["extinction"]
    coefficient_per_m: Nonnegative
    lengths_mm: Annotated[list[Nonnegative], Field(min_length=1)]

    def solve(self):
        lost = medium.extinction(self.coefficient_per_m, self.lengths_mm)
        return {"removed_fraction": lost.tolist()}


class Exposure(Model):
    """Integrate passive probe transmission and bound the unsampled time."""

    operation: Literal["exposure"]
    time_s: Annotated[list[Nonnegative], Field(min_length=2)]
    transmission: list[Fraction]
    exposure_s: Positive

    @model_validator(mode="after")
    def check(self):
        medium.exposure(self.time_s, self.transmission, self.exposure_s)
        return self

    def solve(self):
        return medium.exposure(self.time_s, self.transmission, self.exposure_s)


Row = Annotated[list[StrictFloat], Field(min_length=2)]
Grid = Annotated[list[Row], Field(min_length=2)]


class FieldGrid(Model):
    field_real: Grid
    field_imag: Grid | None = None

    def shape(self):
        return len(self.field_real), len(self.field_real[0])

    @model_validator(mode="after")
    def rectangular(self):
        ny, nx = len(self.field_real), len(self.field_real[0])
        for grid in (self.field_real, self.field_imag):
            if grid is not None and (
                len(grid) != ny or any(len(row) != nx for row in grid)
            ):
                raise ValueError(
                    "Both field components must have the same rectangular shape"
                )
        return self

    def samples(self):
        samples = np.asarray(self.field_real, dtype=complex)
        if self.field_imag is not None:
            samples.imag = self.field_imag
        return samples


class ComplexGrid(FieldGrid):
    pitch_um: Positive
    wavelength_nm: Positive = Field(description="Wavelength in the propagation medium")
    padding: Annotated[int, Field(strict=True, ge=1)] = 1

    @model_validator(mode="after")
    def check_grid(self):
        ny, nx = self.shape()
        if ny * nx * self.padding**2 > 1024**2:
            raise ValueError(
                "JSON grid exceeds 2^20 padded samples. Use the wave Python API."
            )
        return self


class Propagate(ComplexGrid):
    """Propagate a complex field using the forward angular spectrum."""

    operation: Literal["propagate"]
    distance_mm: Nonnegative

    def solve(self):
        result = wave.propagate(
            self.samples(),
            self.pitch_um,
            self.wavelength_nm,
            self.distance_mm,
            padding=self.padding,
        )
        return {
            "field_real": result.field.real.tolist(),
            "field_imag": result.field.imag.tolist(),
            "input_norm2": result.input_norm2,
            "output_norm2": result.output_norm2,
            "cropped_norm2": result.cropped_norm2,
            "evanescent_norm2": result.evanescent_norm2,
            "input_axial_flux": result.input_axial_flux,
            "output_axial_flux": result.output_axial_flux,
        }


class Diffraction(ComplexGrid):
    """Focal-plane PSF and incoherent MTF of a sampled complex pupil."""

    operation: Literal["diffraction"]
    focal_mm: Positive
    padding: Annotated[int, Field(strict=True, ge=2)] = 2

    @model_validator(mode="after")
    def check_pupil(self):
        if not self.samples().any():
            raise ValueError("A dark pupil has no normalized PSF")
        return self

    def solve(self):
        result = wave.diffraction(
            self.samples(),
            self.pitch_um,
            self.wavelength_nm,
            self.focal_mm,
            padding=self.padding,
        )
        return {
            "psf": result.psf.tolist(),
            "mtf": result.mtf.tolist(),
            "image_pitch_yx_um": list(result.image_pitch_um),
            "frequency_step_per_mm": result.frequency_step_per_mm,
            "parseval_ratio": result.parseval_ratio,
        }


class Polarizer(Model):
    kind: Literal["polarizer"]
    axis_deg: StrictFloat


class Retarder(Model):
    kind: Literal["retarder"]
    axis_deg: StrictFloat
    retardance_deg: StrictFloat


class Dielectric(Model):
    kind: Literal["interface"]
    n_in: Positive
    n_out: Positive
    angle_deg: Annotated[StrictFloat, Field(gt=-90, lt=90)]
    follow: Literal["reflected", "transmitted"]

    @model_validator(mode="after")
    def check(self):
        if abs(np.sin(np.deg2rad(self.angle_deg))) >= 1:
            raise ValueError("Incidence rounds to grazing")
        return self


Optic = Annotated[Polarizer | Retarder | Dielectric, Field(discriminator="kind")]
Pair = Annotated[list[StrictFloat], Field(min_length=2, max_length=2)]


def _state(field):
    return {
        "field_real": field.real.tolist(),
        "field_imag": field.imag.tolist(),
        "stokes": polarization.stokes(field).tolist(),
    }


class Polarization(Model):
    """Follow a Jones vector through polarizers, retarders and dielectric splits."""

    operation: Literal["polarization"]
    field_real: Pair
    field_imag: Pair = Field(default_factory=lambda: [0.0, 0.0])
    elements: Annotated[list[Optic], Field(min_length=1)]

    def solve(self):
        field = np.asarray(self.field_real) + 1j * np.asarray(self.field_imag)
        initial = _state(field)
        steps = []
        for item in self.elements:
            if isinstance(item, Dielectric):
                split = polarization.split(
                    field, item.n_in, item.n_out, np.sin(np.deg2rad(item.angle_deg))
                )
                field = getattr(split, item.follow)
                steps.append(
                    {
                        "branch": split.branch,
                        "reflected": _state(split.reflected),
                        "transmitted": _state(split.transmitted),
                        "follow": item.follow,
                    }
                )
            else:
                retardance = item.retardance_deg if isinstance(item, Retarder) else None
                field = polarization.element(field, item.axis_deg, retardance)
                steps.append(_state(field))
        return {"input": initial, "steps": steps, "output": _state(field)}


class FixedIndex(Model):
    kind: Literal["constant"]
    n: Positive
    k: Nonnegative = 0.0


class OpticalTable(Model):
    kind: Literal["table"]
    wavelength_nm: Annotated[list[Positive], Field(min_length=2)]
    n: list[Positive]
    k: list[Nonnegative]


class Silica(Model):
    kind: Literal["silica"]


class Film(Model):
    thickness_nm: Nonnegative
    material: Annotated[FixedIndex | OpticalTable | Silica, Field(discriminator="kind")]

    def layer(self):
        m = self.material
        if isinstance(m, FixedIndex):
            index = complex(m.n, m.k)
        elif isinstance(m, Silica):
            index = films.silica
        else:
            index = films.Dispersion(
                tuple(m.wavelength_nm),
                tuple(complex(n, k) for n, k in zip(m.n, m.k, strict=True)),
            )
        return films.Layer(index, self.thickness_nm)


def _coefficients(r):
    return {
        "r": [r.r.real, r.r.imag],
        "t": [r.t.real, r.t.imag],
        "R": r.R,
        "T": r.T,
        "A": r.A,
        "absorption_by_layer": list(r.absorption_by_layer),
    }


class Coating(Model):
    """Spectral reflectance, transmission, absorption and phase of coherent films."""

    operation: Literal["coating"]
    n_in: Positive
    n_out: Positive
    wavelength_nm: Annotated[list[Positive], Field(min_length=1)]
    angles_deg: Annotated[
        list[Annotated[StrictFloat, Field(gt=-90, lt=90)]], Field(min_length=1)
    ]
    layers: list[Film]

    @model_validator(mode="after")
    def check_stack(self):
        for film in self.layers:
            layer = film.layer()
            for w in self.wavelength_nm:
                layer.at(w)
        if any(abs(np.sin(np.deg2rad(a))) == 1 for a in self.angles_deg):
            raise ValueError("Incidence rounds to grazing")
        return self

    def solve(self):
        layers = [f.layer() for f in self.layers]
        rows = []
        for w in self.wavelength_nm:
            for a in self.angles_deg:
                s, p = films.stack(layers, w, a, n_in=self.n_in, n_out=self.n_out)
                rows.append(
                    {
                        "wavelength_nm": w,
                        "angle_deg": a,
                        "s": _coefficients(s),
                        "p": _coefficients(p),
                        "unpolarized": {
                            "R": (s.R + p.R) / 2,
                            "T": (s.T + p.T) / 2,
                            "A": (s.A + p.A) / 2,
                        },
                    }
                )
        return {"samples": rows}


class Band(Model):
    wavelength_nm: Positive
    weight: Positive


class PupilZone(Model):
    outer_radius: Annotated[StrictFloat, Field(gt=0, le=1)]
    layers: list[Film]

    def zone(self):
        return imaging.Zone(self.outer_radius, tuple(f.layer() for f in self.layers))


class WaveFocus(Model):
    """Contrast through focus for a spectrally weighted, optionally coated pupil."""

    operation: Literal["wave_focus"]
    pupil_mm: Positive
    distance_mm: Positive
    samples: Annotated[int, Field(strict=True, ge=8, le=512)] = 128
    focus_dpt: Annotated[list[Nonnegative], Field(min_length=1, max_length=512)]
    cycles_per_mrad: Annotated[list[Nonnegative], Field(min_length=1, max_length=128)]
    bands: Annotated[list[Band], Field(min_length=1)]
    zones: Annotated[list[PupilZone], Field(min_length=1)] = Field(
        default_factory=lambda: [PupilZone(outer_radius=1, layers=[])]
    )

    @model_validator(mode="after")
    def check_grid(self):
        if self.samples**2 * len(self.bands) * len(self.focus_dpt) > 2**25:
            raise ValueError("Split the focus sweep into smaller batches")
        zones = tuple(z.zone() for z in self.zones)
        worst = max(self.focus_dpt, key=lambda d: abs(d - 1000 / self.distance_mm))
        for band in self.bands:
            imaging.pupil_field(
                self.pupil_mm,
                self.samples,
                band.wavelength_nm,
                self.distance_mm,
                worst,
                zones=zones,
            )
        return self

    def solve(self):
        return imaging.through_focus(
            self.pupil_mm,
            self.samples,
            self.distance_mm,
            self.focus_dpt,
            self.cycles_per_mrad,
            [(b.wavelength_nm, b.weight) for b in self.bands],
            zones=tuple(z.zone() for z in self.zones),
        )


class UniformPath(Model):
    """Unscattered radiance along one homogeneous absorbing and emitting path."""

    operation: Literal["uniform_path"]
    length_mm: Nonnegative
    absorption_per_m: Nonnegative
    scattering_per_m: Nonnegative = 0
    incident_w_m2_sr: Nonnegative
    emission_w_m3_sr: Nonnegative

    def solve(self):
        return volume.uniform_path(**self.model_dump(exclude={"operation"}))


class Slab(Model):
    """Multiple scattering, absorption and emission through two open parallel faces."""

    operation: Literal["slab"]
    thickness_mm: Nonnegative
    absorption_per_m: Nonnegative
    scattering_per_m: Nonnegative
    g: Annotated[StrictFloat, Field(gt=-1, lt=1)] = Field(
        0.0, description="Mean deflection cosine, positive for forward scattering"
    )
    incident_w_m2: Nonnegative = Field(1.0, description="Beam power per unit face area")
    cosine_in: Annotated[StrictFloat, Field(gt=0, le=1)] = 1.0
    emission_w_m3: Nonnegative = Field(
        0.0, description="Uniform isotropic emission integrated over 4π sr"
    )
    paths: Annotated[int, Field(strict=True, ge=2, le=2**20)] = 65536
    max_scatter: Annotated[int, Field(strict=True, ge=0, le=4096)] = 256
    bins: Annotated[int, Field(strict=True, ge=1, le=256)] = 10
    seed: Annotated[int, Field(strict=True, ge=0)] = 0

    @model_validator(mode="after")
    def check_work(self):
        if self.paths * (self.max_scatter + 1) > 2**27:
            raise ValueError("Split the slab run across independent seeds")
        return self

    def solve(self):
        return volume.slab(**self.model_dump(exclude={"operation"}))


PolarAngle = Annotated[StrictFloat, Field(ge=0, lt=90)]


class View(Model):
    theta_deg: PolarAngle
    phi_deg: StrictFloat


class Rough(Model):
    """Single-bounce GGX dielectric BRDF and hemispherical reflectance."""

    operation: Literal["rough"]
    n_in: Positive
    n_out: Positive
    alpha: Annotated[StrictFloat, Field(gt=0, le=1)]
    incidence_deg: PolarAngle
    views: Annotated[list[View], Field(min_length=1)]
    samples: Annotated[int, Field(strict=True, ge=8, le=512)] = 128

    def solve(self):
        wi = rough.direction(self.incidence_deg)
        wo = [rough.direction(v.theta_deg, v.phi_deg) for v in self.views]
        params = self.alpha, self.n_in, self.n_out

        def integral(n):
            return rough.reflectance(self.incidence_deg, *params, samples=n)

        r = integral(self.samples)
        return dict(
            brdf_per_sr=rough.brdf(wi, wo, *params).tolist(),
            reflectance=r,
            refinement_delta=abs(r - integral(self.samples // 2)),
        )


class Coherence(Model):
    """Mean intensity of partially coherent scalar fields on one common grid."""

    operation: Literal["coherence"]
    fields: Annotated[list[FieldGrid], Field(min_length=2, max_length=64)]
    covariance_real: Grid
    covariance_imag: Grid | None = None
    pitch_um: Positive
    wavelength_nm: Positive
    padding: Annotated[int, Field(strict=True, ge=1)] = 2
    distance_mm: Nonnegative | None = None
    focal_mm: Positive | None = None

    def covariance(self):
        c = np.array(self.covariance_real, dtype=complex)
        if self.covariance_imag is not None:
            c.imag = self.covariance_imag
        return c

    @model_validator(mode="after")
    def check_fields(self):
        if (self.distance_mm is None) == (self.focal_mm is None):
            raise ValueError("Supply exactly one of distance_mm and focal_mm")
        if self.focal_mm is not None and self.padding < 2:
            raise ValueError("Focal planes need padding >= 2")
        n = len(self.fields)
        ny, nx = self.fields[0].shape()
        if any(f.shape() != (ny, nx) for f in self.fields):
            raise ValueError("Field shapes must agree")
        area = ny * nx * self.padding**2
        if area > 2**20 or area * n > 2**23:
            raise ValueError("Grid budget exceeded. Use the coherence Python API.")
        for matrix in (self.covariance_real, self.covariance_imag):
            if matrix is not None and (
                len(matrix) != n or any(len(row) != n for row in matrix)
            ):
                raise ValueError("Expected square covariance matching the field count")
        coherence.factor(self.covariance(), n)
        return self

    def propagate(self):
        return coherence.propagate(
            [f.samples() for f in self.fields],
            self.covariance(),
            self.pitch_um,
            self.wavelength_nm,
            distance_mm=self.distance_mm,
            focal_mm=self.focal_mm,
            padding=self.padding,
        )

    def solve(self):
        out = self.propagate()
        return dict(
            intensity=out.intensity.tolist(),
            pitch_yx_um=list(out.pitch_yx_um),
            input_norm2=out.input_norm2,
            output_norm2=out.output_norm2,
            window_norm2=out.window_norm2,
        )


class Located(Model):
    name: Annotated[str, Field(min_length=1)]
    center_mm: Vector


class Oriented(Located):
    normal: Vector
    x_axis: Vector | None = None


class Finish(Model):
    rough_alpha: Annotated[StrictFloat, Field(gt=0, le=1)] | None = None
    layers: list[Film] = Field(default_factory=list)

    @model_validator(mode="after")
    def check_finish(self):
        if self.rough_alpha is not None and self.layers:
            raise ValueError("A rough boundary cannot also carry coherent films")
        return self


class LensFace(Finish):
    z_mm: StrictFloat
    curvature_per_mm: StrictFloat = 0.0
    conic: StrictFloat = 0.0
    a4_per_mm3: StrictFloat = 0.0
    a6_per_mm5: StrictFloat = 0.0
    a8_per_mm7: StrictFloat = 0.0


class Lens(Oriented):
    kind: Literal["lens"]
    radius_mm: Positive
    faces: Annotated[list[LensFace], Field(min_length=2, max_length=16)]
    indices: Annotated[list[Positive], Field(min_length=1, max_length=15)]


class CircularPupil(Model):
    kind: Literal["circular"]
    na: Annotated[StrictFloat, Field(gt=0, lt=1)]


class TracedPupil(Model):
    exit_plane_mm: Nonnegative | None = Field(
        default=None,
        description="Distance from the final vertex to the field reconstruction plane. Null places it at the rearmost surface extent.",
    )
    kind: Literal["traced"]
    lenses: Annotated[list[Lens], Field(min_length=1, max_length=8)]
    radius_mm: Positive = Field(
        description="Illuminated radius at the first vertex plane"
    )
    object_mm: Positive | None = Field(
        default=None,
        description="Distance before the first vertex. Null for collimated incidence.",
    )
    focus: Literal["minimum_rms", "minimum_opd"] | Positive = Field(
        default="minimum_rms",
        description="Automatic criterion or distance in mm after the last vertex",
    )


class ImagingBand(Band):
    indices: dict[
        str, Annotated[list[Positive], Field(min_length=1, max_length=15)]
    ] = Field(
        default_factory=dict,
        description="Optional replacement indices keyed by lens name",
    )


class BarSource(Model):
    """Uniform angular illumination of a binary amplitude grating."""

    sigma: Fraction = Field(
        description="Source radius divided by the projected pupil radius. Zero means one axial plane wave."
    )
    samples: Annotated[int, Field(strict=True, ge=64, le=65536)] = Field(
        default=2048,
        description="Equal-area directions per quadrant, ignored for a point source",
    )


class LensImaging(Model):
    """Axial scalar PSF, signed OTF, MTF and square-wave contrast through focus."""

    operation: Literal["lens_imaging"]
    bar_source: BarSource | None = Field(
        default=None,
        description="Add a finite-source binary grating result alongside the incoherent response.",
    )
    pupil: Annotated[CircularPupil | TracedPupil, Field(discriminator="kind")]
    bands: Annotated[list[ImagingBand], Field(min_length=1, max_length=32)]
    cycles_per_mm: Annotated[list[Positive], Field(min_length=1, max_length=128)]
    offsets_mm: Annotated[list[StrictFloat], Field(min_length=1, max_length=128)] = (
        Field(default_factory=lambda: [0.0])
    )
    collection_na: Annotated[StrictFloat, Field(gt=0, le=1)] = 1.0
    slit_um: Nonnegative = Field(
        default=0.0,
        description="Width of an integrating slit referred to the image plane",
    )
    samples: Annotated[int, Field(strict=True, ge=64, le=4096)] = 512

    @model_validator(mode="after")
    def check_pupil(self):
        if self.samples % 2:
            raise ValueError("Use an even number of pupil samples")
        if self.samples**2 * len(self.bands) * len(self.offsets_mm) > 2**26:
            raise ValueError("Split the imaging sweep into smaller batches")
        lens_imaging.prepare(self)
        return self

    def solve(self):
        return lens_imaging.solve(self)


class Bulk(Finish):
    n: Positive = 1.0
    absorption_per_m: Nonnegative = 0.0
    scattering_per_m: Nonnegative = 0.0
    g: Annotated[StrictFloat, Field(gt=-1, lt=1)] = 0.0
    emission_w_m3: Nonnegative = 0.0
    layers: list[Film] = Field(
        default_factory=list, description="Exterior to interior on every face"
    )


class Sphere(Located, Bulk):
    kind: Literal["sphere"]
    radius_mm: Positive


class Block(Oriented, Bulk):
    kind: Literal["block"]
    size_mm: Annotated[list[Positive], Field(min_length=3, max_length=3)]


class Panel(Oriented):
    size_mm: Annotated[list[Positive], Field(min_length=2, max_length=2)]


class Screen(Panel):
    kind: Literal["detector"]
    pixels_xy: Annotated[
        list[Annotated[int, Field(strict=True, ge=1, le=1024)]],
        Field(min_length=2, max_length=2),
    ]


class Specular(Panel):
    kind: Literal["mirror"]


class Stop(Panel):
    kind: Literal["stop"]
    opening_radius_mm: Nonnegative = 0.0


class Analyzer(Panel):
    kind: Literal["polarizer"]


class WavePlate(Panel):
    kind: Literal["retarder"]
    retardance_deg: StrictFloat


class Texture(Panel):
    kind: Literal["rough"]
    alpha: Annotated[StrictFloat, Field(gt=0, le=1)]
    n_out: Positive


Element3D = Annotated[
    Lens | Block | Sphere | Screen | Specular | Stop | Texture | Analyzer | WavePlate,
    Field(discriminator="kind"),
]


class JonesInput(Model):
    field_real: Pair
    field_imag: Pair = Field(default_factory=lambda: [0.0, 0.0])

    def normalized(self):
        field = np.array(self.field_real) + 1j * np.array(self.field_imag)
        norm = np.linalg.norm(field)
        if not 0 < norm < np.inf:
            raise ValueError("Beam polarization must have finite nonzero norm")
        return field / norm


class Beam(Oriented):
    power_w: Positive
    radius_mm: Nonnegative = 0.0
    pattern: Coherence | None = Field(
        None, description="Radiometric screen at the beam origin, replacing the disk"
    )
    polarization: JonesInput | None = None


class RouteStep(Model):
    element: str
    event: Literal["entered", "exited", "refracted", "scattered", "reflected", "passed"]


class Route(Model):
    name: Annotated[str, Field(min_length=1)]
    via: Annotated[list[RouteStep], Field(min_length=1, max_length=64)]
    detector: str


class RayStage(Model):
    max_facet_hits: Annotated[int, Field(strict=True, ge=1, le=512)] = 64
    routes: Annotated[list[Route], Field(max_length=16)] = Field(default_factory=list)
    wavelength_nm: Positive = Field(description="Vacuum wavelength for this band")
    beams: Annotated[list[Beam], Field(max_length=32)] = Field(default_factory=list)
    elements: Annotated[list[Element3D], Field(min_length=1, max_length=128)]
    paths: Annotated[int, Field(strict=True, ge=2, le=262144)] = 16384
    max_events: Annotated[int, Field(strict=True, ge=1, le=1024)] = 64
    seed: Annotated[int, Field(strict=True, ge=0)] = 0


class Scene3D(RayStage):
    """Trace power from beams and finite emitting media through 3D optics to pixel detectors."""

    operation: Literal["scene3d"]

    @model_validator(mode="after")
    def check_layout(self):
        scene3d.prepare(self)
        return self

    def solve(self):
        return scene3d.trace(self)


class WaveSource(Oriented):
    power_w: Positive
    field: FieldGrid


class RayPupil(Oriented):
    power_w: Positive
    lens: Lens
    radius_mm: Positive
    grid_size: Annotated[int, Field(strict=True, ge=8, le=512)]
    radial_samples: Annotated[int, Field(strict=True, ge=16, le=4096)] = 256


class Splitter(Panel):
    kind: Literal["splitter"]
    reflectance: Annotated[StrictFloat, Field(gt=0, lt=1)] = 0.5


class PhaseDelay(Oriented):
    kind: Literal["phase"]
    delay_nm: StrictFloat = 0.0
    delay_map_nm: Grid | None = None


WaveElement = Annotated[
    Lens | Screen | Stop | Specular | Splitter | PhaseDelay, Field(discriminator="kind")
]


class WaveScene(Model):
    """Coherent scalar field transport through a centered 3D network of optical ports."""

    operation: Literal["wave_scene"]
    wavelength_nm: Positive
    pitch_um: Positive
    source: WaveSource | RayPupil
    elements: Annotated[list[WaveElement], Field(min_length=1, max_length=64)]

    @property
    def samples(self):
        return (
            self.source.field.shape()[0]
            if isinstance(self.source, WaveSource)
            else self.source.grid_size
        )

    @property
    def width_mm(self):
        return self.samples * self.pitch_um / 1000

    @model_validator(mode="after")
    def check_layout(self):
        n, m = (
            self.source.field.shape()
            if isinstance(self.source, WaveSource)
            else (self.samples,) * 2
        )
        if n != m or n > 512:
            raise ValueError(
                "Wave source needs a square field up to 512 samples across"
            )
        if isinstance(self.source, RayPupil):
            pupil.trace(self)
        wave_scene.layout(self)
        return self

    def solve(self):
        return wave_scene.solve(self)


class Hybrid(Model):
    """Transfer local angular spectra from a coherent port to a 3D packet scene."""

    operation: Literal["hybrid"]
    wave: WaveScene
    port: str
    rays: RayStage
    window: Annotated[int, Field(strict=True, ge=4, le=512)] | None = None

    @model_validator(mode="after")
    def check_layout(self):
        hybrid.prepare(self)
        return self

    def solve(self):
        return hybrid.solve(self)


ParamPath = Annotated[
    list[str | Annotated[int, Field(strict=True, ge=0)]],
    Field(min_length=1, max_length=20),
]
OpticalScene = Annotated[Scene3D | WaveScene | Hybrid, Field(discriminator="operation")]


class VaryByBand(Model):
    kind: Literal["values", "offset"]
    path: ParamPath
    values: list[StrictFloat]


class SilicaByBand(Model):
    kind: Literal["silica"]
    path: ParamPath


class SpectralScene(Model):
    """Integrate incoherent bands through a wave, packet or hybrid optical scene."""

    operation: Literal["spectral_scene"]
    scene: OpticalScene
    mode: Literal["density", "lines"]
    wavelength_nm: Annotated[list[Positive], Field(min_length=1, max_length=1024)]
    weights: list[Nonnegative]
    source_weights: dict[str, list[Nonnegative]] = Field(default_factory=dict)
    dispersion: list[
        Annotated[VaryByBand | SilicaByBand, Field(discriminator="kind")]
    ] = Field(default_factory=list)
    quantum_efficiency: dict[str, list[Fraction]] = Field(default_factory=dict)
    cmf_xyz: list[RGB] | None = None
    save_cube: StrictBool = False

    @model_validator(mode="after")
    def check_bands(self):
        for _ in spectral.bands(self):
            pass
        return self

    def solve(self):
        return spectral.solve(self)


class Variation(Model):
    name: Annotated[str, Field(min_length=1)]
    path: ParamPath
    sigma: Positive
    distribution: Literal["normal", "uniform"] = "normal"


Label = Annotated[str, Field(min_length=1)]
Temperature = Annotated[StrictFloat, Field(ge=-273.15)]
SceneModel = Annotated[
    Scene3D | WaveScene | Hybrid | SpectralScene, Field(discriminator="operation")
]


class Tolerances(Model):
    """Estimate manufacturing variation with paired sensitivities and replicated packet noise."""

    operation: Literal["tolerances"]
    scene: SceneModel
    variables: Annotated[list[Variation], Field(min_length=1, max_length=32)]
    correlation: list[list[StrictFloat]] | None = None
    samples: Annotated[int, Field(strict=True, ge=2, le=4096)] = 32
    repeats: Annotated[int, Field(strict=True, ge=2, le=32)] = 3
    step_sigma: Annotated[StrictFloat, Field(gt=0, le=10)] = 1.0
    seed: Annotated[int, Field(strict=True, ge=0)] = 0
    detector: str
    metric: Literal[
        "power_w",
        "centroid_x_mm",
        "centroid_y_mm",
        "rms_radius_mm",
        "roi_power_w",
        "current_a",
        "luminous_flux_lm",
    ]
    channel: str | None = None
    roi_xywh: (
        Annotated[
            list[Annotated[int, Field(strict=True, ge=0)]],
            Field(min_length=4, max_length=4),
        ]
        | None
    ) = None
    minimum: StrictFloat | None = None
    maximum: StrictFloat | None = None

    @model_validator(mode="after")
    def check_study(self):
        tolerances.validate(self)
        return self

    def solve(self):
        return tolerances.solve(self)


class MaterialDrift(Model):
    component: Label
    cte_ppm_k: StrictFloat = 0
    dn_per_k: list[StrictFloat] = Field(default_factory=list)
    d2n_per_k2: list[StrictFloat] = Field(default_factory=list)


class Cantilever(Model):
    length_mm: Positive
    axis: Vector
    load_direction: Vector
    young_gpa: Positive
    inertia_mm4: Positive


class Mount(Model):
    name: Label
    members: Annotated[list[Label], Field(min_length=1)]
    pivot_mm: Vector
    axis: Vector = [0, 0, 1]
    cte_ppm_k: StrictFloat = 0
    cantilever: Cantilever | None = None


class Assembly(Model):
    scene: SceneModel
    reference_c: Temperature = 20
    materials: list[MaterialDrift] = Field(default_factory=list)
    mounts: list[Mount] = Field(default_factory=list)


class Pose(Model):
    shift_mm: Vector = [0, 0, 0]
    angle_deg: StrictFloat = 0
    force_n: StrictFloat = 0


class State(Model):
    temperature_c: Temperature
    poses: dict[Label, Pose] = Field(default_factory=dict)


class Thermomechanical(Model):
    """Apply thermal expansion, index drift and mechanical loading to an optical assembly."""

    operation: Literal["thermomechanical"]
    assembly: Assembly
    state: State

    @model_validator(mode="after")
    def check(self):
        mechanics.deform(self.assembly, self.state)
        return self

    def solve(self):
        scene, report = mechanics.deform(self.assembly, self.state)
        return dict(deformation=report, scene=scene.model_dump(), optical=scene.solve())


class Interval(Model):
    duration_s: Positive
    start: State
    end: State | None = None
    gain_start: Nonnegative = 1
    gain_end: Nonnegative | None = None
    steps: Annotated[int, Field(strict=True, ge=1, le=4096)] = 1


class Transient(Model):
    """Integrate a moving, thermally loaded assembly and a causal pixel response."""

    operation: Literal["transient"]
    assembly: Assembly
    intervals: Annotated[list[Interval], Field(min_length=1, max_length=512)]
    response_s: Nonnegative = 0
    save_frames: StrictBool = False

    @model_validator(mode="after")
    def check(self):
        transient.validate(self)
        return self

    def solve(self):
        return transient.solve(self)


class Dataset(Model):
    citation: Label
    source: Label
    license: Label
    calibration: Label
    uncertainty: Label
    sha256: Annotated[str, Field(pattern=r"^[a-f0-9]{64}$")] | None = None


class Reading(Model):
    label: Label
    state: State
    measured: StrictFloat
    standard_uncertainty: Positive | None = None
    split: Literal["calibration", "held_out"] = "held_out"


class MeasurementCheck(Model):
    """Compare model predictions with labeled measurements and report held-out residuals."""

    operation: Literal["measurement_check"]
    assembly: Assembly
    dataset: Dataset
    observable: Literal["index_change", "length_change_ppm", "tip_mm", "detector_w"]
    target: Label
    index: Annotated[int, Field(strict=True, ge=0)] = 0
    readings: Annotated[list[Reading], Field(min_length=1, max_length=1024)]
    max_abs_error: Nonnegative | None = None

    @model_validator(mode="after")
    def check(self):
        measurements.validate(self)
        return self

    def solve(self):
        return measurements.solve(self)


class OpticalValidation(Model):
    """Compare optics with published glass, slit, lens, PSF and contrast observations offline."""

    operation: Literal["optical_validation"]
    case: Literal["all", "glass", "slits", "objective", "point_spread", "star"] = "all"
    refine: StrictBool = False

    def solve(self):
        return validation.run(self)


Request = Annotated[
    Interface
    | Mirror
    | Aperture
    | Mask
    | Focus
    | Scene
    | Observer
    | Spectrum
    | Extinction
    | Exposure
    | Propagate
    | Diffraction
    | Polarization
    | Coating
    | WaveFocus
    | LensImaging
    | UniformPath
    | Slab
    | Rough
    | Coherence
    | Scene3D
    | WaveScene
    | Hybrid
    | SpectralScene
    | Tolerances
    | Thermomechanical
    | Transient
    | MeasurementCheck
    | OpticalValidation,
    Field(discriminator="operation"),
]
ADAPTER = TypeAdapter(Request)
OPERATIONS = {
    cls.model_fields["operation"].annotation.__args__[0]: cls
    for cls in (
        Interface,
        Mirror,
        Aperture,
        Mask,
        Focus,
        Scene,
        Observer,
        Spectrum,
        Extinction,
        Exposure,
        Propagate,
        Diffraction,
        Polarization,
        Coating,
        WaveFocus,
        LensImaging,
        UniformPath,
        Slab,
        Rough,
        Coherence,
        Scene3D,
        WaveScene,
        Hybrid,
        SpectralScene,
        Tolerances,
        Thermomechanical,
        Transient,
        MeasurementCheck,
        OpticalValidation,
    )
}


def simulate(request):
    """Solve a JSON-compatible dictionary with the same contract as the CLI."""
    with np.errstate(over="raise", invalid="raise", divide="raise"):
        return ADAPTER.validate_python(request).solve()
